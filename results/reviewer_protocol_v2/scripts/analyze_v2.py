#!/usr/bin/env python3
"""Summarise the reviewer-protocol v2 raw outputs into the tables used by the manuscript.

Reads  : ../raw_npz/case<N>_<seed>.npz   (written by run_v2.py)
Writes : ../tables/*.csv

Definitions (all per sequence unless stated)
  Sequence: 50-cycle warm-up (not scored) + 200 monitored cycles.
            Attack and control sequences have onset o in {40, 60, 80}; cycles >= o are "post-onset".
  Alarm    : detector flag for a cycle (NIS, CUSUM, JIT, K2 quorum, K1 quorum, LEAKY,
             EWMA(0.2) and 10-cycle WINDOW baselines on the NIS).
  detect_prob        P(any alarm at a post-onset cycle | attack sequence)            [raw]
  benign_ref         P(any alarm at cycles >= o | benign sequence), o = {40,60,80}
                     assigned to benign sequence index i as o = (40, 60, 80)[i mod 3]
  adj_detect_prob    max(0, (detect_prob - benign_ref) / (1 - benign_ref))          [false-alarm adjusted]
  median_delay       median (first post-onset alarm - onset) over detected attack sequences
  cycle_recall       fraction of post-onset cycles with an alarm (attack sequences)
  fa_per_1000        alarms per 1000 benign cycles (benign sequences, all monitored cycles)
  matched recall     recall at a threshold set to the 95th percentile of the statistic over the
                     seed's benign cycles (in-sample, per seed); benign per-cycle FPR target 0.05
  EWMA/WINDOW thresholds: 99th percentile of the statistic on the seed's calibration sequences.
"""
import glob
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.abspath(os.path.join(HERE, "..", "raw_npz"))
OUT = os.path.abspath(os.path.join(HERE, "..", "tables"))
os.makedirs(OUT, exist_ok=True)

CLS_NAME = {0: "benign", 1: "outage", 2: "stealth_fdia", 3: "ramp_bias",
            4: "voltage_scale", 5: "timing", 6: "benign_load"}
DETS = ["NIS", "CUSUM", "JIT", "K2", "K1", "LEAKY", "EWMA", "WINDOW"]
ONSETS = (40, 60, 80)
ALPHA_EWMA = 0.2
WIN = 10


def stats_from_nis(nis_mat):
    """EWMA(0.2) and 10-cycle sliding-window sum applied row-wise to (n_seq, MON) NIS."""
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


def main():
    rows_det, rows_ben, rows_ctl, rows_match, rows_onset, rows_adj = [], [], [], [], [], []
    files = sorted(glob.glob(os.path.join(RAW, "case*_*.npz")))
    if not files:
        raise SystemExit("no raw files found in " + RAW)
    for f in files:
        D = load(f)
        case, seed, m = str(D["case"]), int(D["seed"]), int(D["m"])
        MON = int(D["MON"])
        seq, cls, tier = D["seq"], D["cls"], D["tier"]
        mon, onset, lab = D["mon"], D["onset"].copy(), D["label"]

        # pseudo-onset for benign sequences (seq ids 0..23 are benign in run_v2.py)
        ben_ids = np.unique(seq[cls == 0])
        for i in ben_ids:
            onset[seq == i] = ONSETS[int(i) % 3]

        cal = D["cal_nis"].reshape(-1, MON)
        cal_ewma, cal_win = stats_from_nis(cal)
        thr_ewma = np.percentile(cal_ewma, 99)
        thr_win = np.percentile(cal_win, 99)

        ids = np.unique(seq)
        nis_m = np.stack([D["nis"][seq == i] for i in ids])
        ewma_m, win_m = stats_from_nis(nis_m)
        alarms = {
            "NIS": D["a_nis"].astype(bool),
            "CUSUM": D["a_cusum"].astype(bool),
            "JIT": D["a_jit"].astype(bool),
            "K2": D["d_k2"].astype(bool),
            "K1": D["d_k1"].astype(bool),
            "LEAKY": D["a_seq"].astype(bool),
            "EWMA": (ewma_m > thr_ewma).ravel(),
            "WINDOW": (win_m > thr_win).ravel(),
        }
        ben = cls == 0
        n_ben_cyc = int(ben.sum())

        # benign diagnostics
        rows_ben.append(dict(
            case=case, seed=seed, n_benign_cycles=n_ben_cyc,
            nis_over_m=float(D["nis"][ben].mean() / m),
            fa_per_1000_NIS=1000 * float(alarms["NIS"][ben].mean()),
            fa_per_1000_K2=1000 * float(alarms["K2"][ben].mean()),
            fa_per_1000_LEAKY=1000 * float(alarms["LEAKY"][ben].mean()),
            seq_fa_K2=float(np.mean([alarms["K2"][seq == i].any()
                                     for i in ben_ids]))))

        def benign_ref(det):
            """P(any alarm at cycles >= pseudo onset | benign sequence) per detector."""
            vals = []
            for i in ben_ids:
                s = seq == i
                vals.append(alarms[det][s][mon[s] >= onset[s][0]].any())
            return float(np.mean(vals))

        # attack detection by class, tier, detector
        for c in np.unique(cls):
            if c == 0:
                continue
            for t in np.unique(tier[cls == c]):
                sel = (cls == c) & (tier == t)
                for det in DETS:
                    per_seq, delays = [], []
                    for i in np.unique(seq[sel]):
                        s = seq == i
                        on = int(onset[s][0])
                        hit = np.where(alarms[det][s] & (mon[s] >= on))[0]
                        per_seq.append(len(hit) > 0)
                        if len(hit):
                            delays.append(int(mon[s][hit[0]] - on))
                    post = sel & (mon >= onset)
                    rows_det.append(dict(case=case, seed=seed, cls=CLS_NAME[int(c)], tier=int(t),
                                         detector=det, n_seq=len(per_seq),
                                         detect_prob=float(np.mean(per_seq)),
                                         median_delay=float(np.median(delays)) if delays else np.nan,
                                         cycle_recall=float(alarms[det][post].mean())))

        # false-alarm adjusted detection (attack vs matched benign reference)
        for det in DETS:
            ref = benign_ref(det)
            for row in [r for r in rows_det if r["case"] == case and r["seed"] == seed and r["detector"] == det]:
                p = row["detect_prob"]
                adj = max(0.0, (p - ref) / (1 - ref)) if ref < 1 else np.nan
                rows_adj.append(dict(case=case, seed=seed, cls=row["cls"], tier=row["tier"],
                                     detector=det, detect_prob=p, benign_ref=ref,
                                     adj_detect_prob=adj))

        # onset breakdown
        for o in ONSETS:
            for det in ["K2", "LEAKY"]:
                sel = (cls > 0) & (cls != 6) & (onset == o) & (mon >= onset)
                rows_onset.append(dict(case=case, seed=seed, onset=o, detector=det,
                                       cycle_recall=float(alarms[det][sel].mean())))

        # benign operating-point control, sequence alarm probability with benign reference
        for t in np.unique(tier[cls == 6]):
            sel = (cls == 6) & (tier == t)
            for det in ["NIS", "CUSUM", "K2", "LEAKY"]:
                per_seq = [alarms[det][seq == i][mon[seq == i] >= onset[seq == i][0]].any()
                           for i in np.unique(seq[sel])]
                rows_ctl.append(dict(case=case, seed=seed, tier=int(t), detector=det,
                                     seq_alarm_prob=float(np.mean(per_seq)),
                                     benign_ref=benign_ref(det)))

        # matched-FPR recall for continuous statistics (threshold = benign 95th percentile)
        for stat, name in [("nis", "NIS"), ("g", "CUSUM"), ("s_comp", "S_comp"), ("theta", "LEAKY_theta")]:
            x = D[stat]
            thr = np.percentile(x[ben], 95)
            for c in np.unique(cls):
                if c in (0, 6):
                    continue
                for t in np.unique(tier[cls == c]):
                    sel = (cls == c) & (tier == t) & (mon >= onset)
                    rows_match.append(dict(case=case, seed=seed, stat=name, cls=CLS_NAME[int(c)],
                                           tier=int(t), benign_threshold=float(thr),
                                           recall=float((x[sel] > thr).mean())))

    pd.DataFrame(rows_ben).to_csv(os.path.join(OUT, "v2_benign.csv"), index=False)
    pd.DataFrame(rows_det).to_csv(os.path.join(OUT, "v2_detection.csv"), index=False)
    pd.DataFrame(rows_adj).to_csv(os.path.join(OUT, "v2_adjusted_detection.csv"), index=False)
    pd.DataFrame(rows_ctl).to_csv(os.path.join(OUT, "v2_control.csv"), index=False)
    pd.DataFrame(rows_match).to_csv(os.path.join(OUT, "v2_matched.csv"), index=False)
    pd.DataFrame(rows_onset).to_csv(os.path.join(OUT, "v2_onset.csv"), index=False)
    adj = pd.DataFrame(rows_adj)
    summ = (adj.groupby(["case", "cls", "tier", "detector"])
            .agg(detect_mean=("detect_prob", "mean"), detect_sd=("detect_prob", "std"),
                 benign_ref_mean=("benign_ref", "mean"),
                 adj_mean=("adj_detect_prob", "mean"), adj_sd=("adj_detect_prob", "std"),
                 n_seeds=("seed", "nunique"))
            .reset_index())
    summ.to_csv(os.path.join(OUT, "v2_summary_over_seeds.csv"), index=False)
    print("wrote tables for", len(files), "runs to", OUT)


if __name__ == "__main__":
    main()
