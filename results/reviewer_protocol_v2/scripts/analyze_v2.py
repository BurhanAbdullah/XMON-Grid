#!/usr/bin/env python3
"""Summarise the v2 runs (npz/*.npz) into tables used by the revised manuscript.

Outputs (in out/):
  v2_benign.csv      benign NIS diagnostics and sequence-level false alarm rates
  v2_detection.csv   detection probability, delay, per class/tier/detector (mean, sd over seeds)
  v2_control.csv     alarm probability under the benign operating-point control
  v2_matched.csv     recall at benign per-cycle FPR 0.05 for continuous statistics
  v2_onset.csv       detection probability by onset time (40, 60, 80)
"""
import glob, os, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)

CLS_NAME = {0: "benign", 1: "outage", 2: "stealth_fdia", 3: "ramp_bias",
            4: "voltage_scale", 5: "timing", 6: "benign_load"}
DETS = ["NIS", "CUSUM", "JIT", "K2", "K1", "LEAKY", "EWMA", "WINDOW"]
ALPHA_EWMA = 0.2
WIN = 10


def seq_matrix(x, seq, MON):
    """Reshape flat per-cycle array into (n_seq, MON) using sequence ids."""
    ids = np.unique(seq)
    return np.stack([x[seq == i] for i in ids]), ids


def stats_from_nis(nis_mat):
    ewma = np.zeros_like(nis_mat)
    ewma[:, 0] = nis_mat[:, 0]
    for k in range(1, nis_mat.shape[1]):
        ewma[:, k] = ALPHA_EWMA * nis_mat[:, k] + (1 - ALPHA_EWMA) * ewma[:, k - 1]
    win = np.zeros_like(nis_mat)
    c = np.cumsum(np.pad(nis_mat, ((0, 0), (1, 0))), axis=1)
    for k in range(nis_mat.shape[1]):
        lo = max(0, k - WIN + 1)
        win[:, k] = c[:, k + 1] - c[:, lo]
    return ewma, win


def load(path):
    d = np.load(path, allow_pickle=True)
    return {k: d[k] for k in d.files}


rows_det, rows_ben, rows_ctl, rows_match, rows_onset = [], [], [], [], []
files = sorted(glob.glob(os.path.join(HERE, "npz", "case*_*.npz")))
for f in files:
    D = load(f)
    case, seed, m = str(D["case"]), int(D["seed"]), int(D["m"])
    MON = int(D["MON"])
    seq, cls, tier, lab, mon, onset = D["seq"], D["cls"], D["tier"], D["label"], D["mon"], D["onset"]

    # Thresholds per detector come from the converged benign calibration (already applied in the run).
    # EWMA and WINDOW thresholds: 99th percentile of the statistic on the calibration sequences.
    cal = D["cal_nis"].reshape(-1, MON)
    cal_ewma, cal_win = stats_from_nis(cal)
    thr_ewma = np.percentile(cal_ewma, 99)
    thr_win = np.percentile(cal_win, 99)

    ids = np.unique(seq)
    nis_m, _ = seq_matrix(D["nis"], seq, MON)
    ewma_m, win_m = stats_from_nis(nis_m)
    flat = {"EWMA": ewma_m.ravel() > thr_ewma, "WINDOW": win_m.ravel() > thr_win}
    # ravel order matches seq order because ids are sorted and rows are contiguous
    alarms = {
        "NIS": D["a_nis"].astype(bool),
        "CUSUM": D["a_cusum"].astype(bool),
        "JIT": D["a_jit"].astype(bool),
        "K2": D["d_k2"].astype(bool),
        "K1": D["d_k1"].astype(bool),
        "LEAKY": D["a_seq"].astype(bool),
        "EWMA": flat["EWMA"],
        "WINDOW": flat["WINDOW"],
    }
    post = (mon >= onset) & (cls > 0) & (cls != 6)
    # benign NIS diagnostic
    ben = cls == 0
    rows_ben.append(dict(case=case, seed=seed, nis_over_m=float(D["nis"][ben].mean() / m),
                         cycle_fpr_NIS=float(alarms["NIS"][ben].mean()),
                         cycle_fpr_K2=float(alarms["K2"][ben].mean()),
                         cycle_fpr_LEAKY=float(alarms["LEAKY"][ben].mean()),
                         cycle_fpr_CUSUM=float(alarms["CUSUM"][ben].mean()),
                         seq_fa_K2=float(np.mean([alarms["K2"][seq == i].any() for i in np.unique(seq[ben])]))))

    # detection by class/tier
    for c in np.unique(cls):
        if c in (0, 6):
            continue
        for t in np.unique(tier[cls == c]):
            sel = (cls == c) & (tier == t)
            for det in DETS:
                per_seq = []
                delays = []
                for i in np.unique(seq[sel]):
                    s = seq == i
                    on = int(onset[s][0])
                    a = alarms[det][s]
                    mm = mon[s]
                    hit = np.where(a & (mm >= on))[0]
                    per_seq.append(len(hit) > 0)
                    if len(hit):
                        delays.append(int(mm[hit[0]] - on))
                rows_det.append(dict(case=case, seed=seed, cls=CLS_NAME[int(c)], tier=int(t),
                                     detector=det, n_seq=len(per_seq),
                                     detect_prob=float(np.mean(per_seq)),
                                     median_delay=float(np.median(delays)) if delays else np.nan,
                                     cycle_recall=float(alarms[det][post & sel].mean())))

    # onset breakdown (K2 and LEAKY only, all attack classes pooled per tier 0..3)
    for o in np.unique(onset):
        for det in ["K2", "LEAKY"]:
            sel = post & (onset == o)
            rows_onset.append(dict(case=case, seed=seed, onset=int(o), detector=det,
                                   cycle_recall=float(alarms[det][sel].mean())))

    # control: benign operating-point change (label 0), sequence alarm probability
    for t in np.unique(tier[cls == 6]):
        sel = (cls == 6) & (tier == t)
        for det in ["NIS", "CUSUM", "K2", "LEAKY"]:
            per_seq = [alarms[det][seq == i][mon[seq == i] >= onset[seq == i][0]].any()
                       for i in np.unique(seq[sel])]
            rows_ctl.append(dict(case=case, seed=seed, tier=int(t), detector=det,
                                 seq_alarm_prob=float(np.mean(per_seq))))

    # matched-FPR recall for continuous statistics: threshold at benign 95th percentile
    for stat, name in [("nis", "NIS"), ("g", "CUSUM"), ("s_comp", "S_comp"), ("theta", "LEAKY_theta")]:
        x = D[stat]
        thr = np.percentile(x[ben], 95)
        for c in np.unique(cls):
            if c in (0, 6):
                continue
            for t in np.unique(tier[cls == c]):
                sel = (cls == c) & (tier == t) & post
                rows_match.append(dict(case=case, seed=seed, stat=name, cls=CLS_NAME[int(c)],
                                       tier=int(t), fpr_target=0.05,
                                       recall=float((x[sel] > thr).mean())))

pd.DataFrame(rows_ben).to_csv(os.path.join(OUT, "v2_benign.csv"), index=False)
pd.DataFrame(rows_det).to_csv(os.path.join(OUT, "v2_detection.csv"), index=False)
pd.DataFrame(rows_ctl).to_csv(os.path.join(OUT, "v2_control.csv"), index=False)
pd.DataFrame(rows_match).to_csv(os.path.join(OUT, "v2_matched.csv"), index=False)
pd.DataFrame(rows_onset).to_csv(os.path.join(OUT, "v2_onset.csv"), index=False)

# seed-level mean and sd summaries
det = pd.DataFrame(rows_det)
summ = (det.groupby(["case", "cls", "tier", "detector"])
        .agg(detect_mean=("detect_prob", "mean"), detect_sd=("detect_prob", "std"),
             delay_median=("median_delay", "median"),
             recall_mean=("cycle_recall", "mean"), n_seeds=("seed", "nunique"))
        .reset_index())
summ.to_csv(os.path.join(OUT, "v2_detection_summary.csv"), index=False)
ben = pd.DataFrame(rows_ben)
print("seeds analysed:", sorted(set(zip(ben.case, ben.seed))))
print(ben.groupby("case")[["nis_over_m", "cycle_fpr_K2", "seq_fa_K2", "cycle_fpr_LEAKY"]].agg(["mean", "std"]).round(4).to_string())
