#!/usr/bin/env python3
"""Independent matched-false-alarm evaluation (R2-7, R3-5).

Stages (run in this order; each stage only reads what the previous one wrote):
  simulate-cal CASE SEED    benign calibration (200 sequences) and validation (100) streams
  freeze                    thresholds from CALIBRATION only -> matched_fpr_thresholds.csv + SHA-256
  simulate-eval CASE SEED   benign evaluation (200), attack (5x4x10) and control (4x10) streams;
                            refuses to run unless the threshold file matches its SHA-256
  evaluate                  metrics on the evaluation streams with the frozen thresholds
Streams 0..4 of experiment id 41 are separate SeedSequence children, so calibration, validation,
benign evaluation, attack evaluation and control never share random numbers.
The v2 default thresholds are evaluated on the same streams as target_type=default_rule (K2/K1: vote of the
default NIS, CUSUM and JIT flags, no single threshold).
Targets: per-cycle FPR 1, 5, 10 %; per-sequence false-alarm probability 5, 10 % (200 calibration
sequences give 10 and 20 expected exceedances; 1 % per sequence is not supported and not reported).
"""
import os, sys, json, glob, time
import numpy as np, pandas as pd
import xmon_ext as X, sequences as S
from xmon_ext import Detectors, CASES, SEEDS, MON

OUT = os.path.join(X.REPO, "results", "reviewer_response", "matched_fpr")
RAW = os.path.join(OUT, "raw_npz")
THR = os.path.join(OUT, "matched_fpr_thresholds.csv"); SHA = THR + ".sha256"
EXP = 41
N_CAL, N_VAL, N_BEN, N_ATT = 200, 100, 200, 10
CLASSES = ["outage", "stealth_fdia", "ramp_bias", "voltage_scale", "timing", "benign_load"]
CYC, SEQ = [0.01, 0.05, 0.10], [0.05, 0.10]
os.makedirs(RAW, exist_ok=True)
f32 = np.float32


def config():
    return dict(experiment_id=EXP, cases=CASES, seeds=SEEDS, warmup=X.W, monitored=MON, onsets=X.ONSETS,
                n_cal=N_CAL, n_val=N_VAL, n_benign_eval=N_BEN, n_attack_per_cell=N_ATT,
                streams=dict(calibration=0, validation=1, benign_eval=2, attack_eval=3, control=4),
                stealth_amp=S.STEALTH_AMP, ramp_slope=S.RAMP_SLOPE, voltage_scale=S.VSCALE,
                timing_delta=S.TIMING_DELTA, outage_fraction=X.OUT_FRAC,
                cycle_targets=CYC, sequence_targets=SEQ, storage="NIS and inter-arrival times, float32")


def sim_benign(net, rng, x0, n):
    nis, iat = [], []
    step = 50
    for i in range(0, n, step):
        Z, T = S.generate(net, rng, "benign", 0, X.pseudo_onset(min(step, n - i)), x0)
        nis.append(S.run_batches(net, Z)); iat.append(T)
    return np.concatenate(nis).astype(f32), np.concatenate(iat).astype(f32)


def simulate_cal(case, seed):
    net, x0 = X.Net(case), X.nominal_state(case); t = time.time()
    a = sim_benign(net, X.rng_for(EXP, case, seed, 0), x0, N_CAL)
    v = sim_benign(net, X.rng_for(EXP, case, seed, 1), x0, N_VAL)
    np.savez_compressed(os.path.join(RAW, f"{case}_{seed}_cal.npz"), cal_nis=a[0], cal_iat=a[1],
                        val_nis=v[0], val_iat=v[1], m=net.m)
    print("cal", case, seed, "%.0f s" % (time.time() - t), flush=True)


def load(case, seed, part):
    return dict(np.load(os.path.join(RAW, f"{case}_{seed}_{part}.npz")))


def detectors(case, seed):
    d = load(case, seed, "cal")
    return Detectors(d["cal_nis"].astype(float), d["cal_iat"].astype(float), int(d["m"])), d


def freeze():
    if os.path.exists(SHA):
        sys.exit("thresholds already frozen; refusing to overwrite " + SHA)
    if glob.glob(os.path.join(RAW, "*_eval.npz")):
        sys.exit("evaluation data exist before the freeze; protocol violation")
    rows = []
    for case in CASES:
        for seed in SEEDS:
            D, d = detectors(case, seed)
            s = D.stats(d["cal_nis"].astype(float), d["cal_iat"].astype(float))
            on = X.pseudo_onset(N_CAL)
            for det in Detectors.STATS:        # v2 default rule, thresholds as in run_v2.py / analyze_v2.py
                rows.append((case, seed, det, "default_rule", 0.01, D.fixed.get(det, np.nan), N_CAL, N_CAL * MON))
            for det in Detectors.STATS:
                for f in CYC:
                    rows.append((case, seed, det, "per_cycle", f, X.cycle_threshold(s[det], f), N_CAL, N_CAL * MON))
                for f in SEQ:
                    rows.append((case, seed, det, "per_sequence", f, X.seq_threshold(s[det], on, f), N_CAL, N_CAL * MON))
    df = pd.DataFrame(rows, columns=["case", "seed", "detector", "target_type", "nominal_target", "threshold",
                                     "n_calibration_sequences", "n_calibration_cycles"])
    df.to_csv(THR, index=False, float_format="%.17g")
    open(SHA, "w").write(X.sha256(THR) + "  matched_fpr_thresholds.csv\n")
    json.dump(config(), open(os.path.join(OUT, "config.json"), "w"), indent=1)
    print("frozen", len(df), X.sha256(THR))


def check_frozen():
    want = open(SHA).read().split()[0]
    if X.sha256(THR) != want:
        raise SystemExit("threshold file does not match its frozen SHA-256")


def simulate_eval(case, seed):
    check_frozen()
    net, x0 = X.Net(case), X.nominal_state(case); t = time.time()
    ben = sim_benign(net, X.rng_for(EXP, case, seed, 2), x0, N_BEN)
    outs, br = X.outage_variants(net.cd)
    ra, rc = X.rng_for(EXP, case, seed, 3), X.rng_for(EXP, case, seed, 4)
    nis, iat, cl, ti, on = [], [], [], [], []
    for ci, cls in enumerate(CLASSES):
        for tier in range(4):
            o = X.pseudo_onset(N_ATT)
            Z, T = S.generate(net, rc if cls == "benign_load" else ra, cls, tier, o, x0, outs)
            if Z is None:
                print("skipped infeasible", case, cls, tier); continue
            nis.append(S.run_batches(net, Z)); iat.append(T)
            cl += [ci] * N_ATT; ti += [tier] * N_ATT; on += list(o)
    np.savez_compressed(os.path.join(RAW, f"{case}_{seed}_eval.npz"), ben_nis=ben[0], ben_iat=ben[1],
                        att_nis=np.concatenate(nis).astype(f32), att_iat=np.concatenate(iat).astype(f32),
                        att_cls=np.array(cl, np.int8), att_tier=np.array(ti, np.int8),
                        att_onset=np.array(on, np.int16), classes=np.array(CLASSES), outage_branch=np.array(br))
    print("eval", case, seed, "%.0f s" % (time.time() - t), flush=True)


def evaluate():
    check_frozen()
    thr = pd.read_csv(THR, float_precision="round_trip")
    calrows, evrows, seqrows = [], [], []
    for (case, seed), T in thr.groupby(["case", "seed"], sort=False):
        D, d = detectors(case, seed)
        e = load(case, seed, "eval")
        parts = {"calibration": D.stats(d["cal_nis"].astype(float), d["cal_iat"].astype(float)),
                 "validation": D.stats(d["val_nis"].astype(float), d["val_iat"].astype(float)),
                 "benign_eval": D.stats(e["ben_nis"].astype(float), e["ben_iat"].astype(float))}
        fx = {p: D.fixed_alarms(s) for p, s in parts.items()}
        att = D.stats(e["att_nis"].astype(float), e["att_iat"].astype(float))
        fx["attack"] = D.fixed_alarms(att)
        cls, tier, onset = e["att_cls"], e["att_tier"], e["att_onset"].astype(int)
        for r in T.itertuples():
            ach = {}
            for p in ("calibration", "validation", "benign_eval"):
                a = fx[p][r.detector] if r.target_type == "default_rule" else parts[p][r.detector] > r.threshold
                det, _, _, _ = X.eval_alarm(a, X.pseudo_onset(len(a)))
                ach[p] = (a.mean(), det.mean(), int(a.sum()), int(det.sum()), a.shape[0])
                if p != "benign_eval":
                    calrows.append((case, seed, r.detector, r.target_type, r.nominal_target, p, a.shape[0], a.size,
                                    a.mean(), det.mean()))
            fa_c, fa_s, kc, ks, nb = ach["benign_eval"]
            a = fx["attack"][r.detector] if r.target_type == "default_rule" else att[r.detector] > r.threshold
            det, delay, npost, tot = X.eval_alarm(a, onset)
            for ci, cn in enumerate(CLASSES):
                for t in range(4):
                    q = (cls == ci) & (tier == t)
                    if not q.any():
                        continue
                    p = det[q].mean()
                    adj = max(0.0, (p - fa_s) / (1 - fa_s)) if fa_s < 1 else np.nan
                    dl = delay[q & det]
                    evrows.append((case, seed, cn, t, r.detector, r.target_type, r.nominal_target, int(q.sum()),
                                   int(det[q].sum()), p, 1 - p, adj, np.median(dl) if len(dl) else np.nan,
                                   npost[q].sum() / tot[q].sum(), fa_c, 1000 * fa_c, fa_s, nb, nb * MON))
            if r.target_type == "per_sequence":
                for i in range(len(det)):
                    seqrows.append((case, seed, i, CLASSES[cls[i]], tier[i], onset[i], r.nominal_target, r.detector, int(det[i]),
                                    delay[i], npost[i]))
    keys = ["case", "seed", "class", "tier", "detector", "target_type", "nominal_target"]
    pd.DataFrame(calrows, columns=["case", "seed", "detector", "target_type", "nominal_target", "split", "n_sequences",
                                   "n_cycles", "achieved_cycle_fpr", "achieved_sequence_fa"]
                 ).to_csv(os.path.join(OUT, "matched_fpr_calibration.csv"), index=False, float_format="%.10g")
    ev = pd.DataFrame(evrows, columns=keys + ["n_sequences", "n_detected", "detection_probability", "missed_detection_probability",
                                              "adjusted_detection_probability", "median_delay_cycles", "post_onset_recall",
                                              "achieved_cycle_fpr", "false_alarms_per_1000_cycles", "achieved_sequence_fa",
                                              "n_benign_sequences", "n_benign_cycles"])
    ev.to_csv(os.path.join(OUT, "matched_fpr_evaluation.csv"), index=False, float_format="%.10g")
    pd.DataFrame(seqrows, columns=["case", "seed", "sequence", "class", "tier", "onset", "nominal_target", "detector", "detected",
                                   "delay_cycles", "post_onset_alarm_cycles"]
                 ).to_csv(os.path.join(OUT, "matched_fpr_sequence_metrics.csv"), index=False)
    summarise(ev).to_csv(os.path.join(OUT, "matched_fpr_summary.csv"), index=False, float_format="%.10g")
    print("evaluated", len(ev), "cells")


def summarise(ev):
    rows = []
    k = ["case", "class", "tier", "detector", "target_type", "nominal_target"]
    pooled = pd.concat([ev, ev.assign(case="all")])
    for key, g in pooled.groupby(k, sort=False):
        n, d = int(g.n_sequences.sum()), int(g.n_detected.sum())
        lo, hi = X.wilson(d, n)
        by = g.groupby("seed")
        ps, ad = by.detection_probability.mean(), by.adjusted_detection_probability.mean()
        rows.append(key + (n, d, d / n, lo, hi, ps.std(ddof=1), ad.mean(), ad.std(ddof=1),
                           2.776 * ad.std(ddof=1) / np.sqrt(len(ad)), 1 - d / n, g.median_delay_cycles.mean(),
                           g.post_onset_recall.mean(), g.achieved_cycle_fpr.mean(), by.achieved_cycle_fpr.mean().std(ddof=1),
                           g.achieved_sequence_fa.mean(), by.achieved_sequence_fa.mean().std(ddof=1)))
    return pd.DataFrame(rows, columns=k + ["n_sequences", "n_detected", "detection_probability", "wilson95_low", "wilson95_high",
                                           "detection_sd_over_seeds", "adjusted_detection_mean", "adjusted_detection_sd",
                                           "adjusted_t95_halfwidth", "missed_detection_probability", "mean_of_median_delay",
                                           "post_onset_recall", "achieved_cycle_fpr", "achieved_cycle_fpr_sd",
                                           "achieved_sequence_fa", "achieved_sequence_fa_sd"])


if __name__ == "__main__":
    c = sys.argv[1]
    {"simulate-cal": lambda: simulate_cal(sys.argv[2], int(sys.argv[3])), "freeze": freeze,
     "simulate-eval": lambda: simulate_eval(sys.argv[2], int(sys.argv[3])), "evaluate": evaluate}[c]()
