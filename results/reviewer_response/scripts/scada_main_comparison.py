#!/usr/bin/env python3
"""Main matched comparison repeated with seconds-scale timing (R2-5).

The electrical streams do not depend on the length of a cycle, because the state moves by one step of Q per cycle. The NIS streams of
matched_fpr/raw_npz are therefore reused unchanged and only the inter-arrival times are replaced by simulated SCADA polling (scada_timing.py:
scan interval T, start-time jitter 0.02 T, lognormal latency; no data loss, because loss would also change the electrical data).
Polling slowdown keeps its definition: interval x (1 + delta), delta of Table IV. Thresholds come from the 200 calibration sequences per case and
seed, are written to thresholds.csv first and are not changed afterwards. Random streams: experiment 47. Usage: scada_main_comparison.py"""
import os
import numpy as np, pandas as pd
import matched_fpr as M, scada_timing as T, sequences as S, xmon_ext as X
OUT = os.path.join(X.REPO, "results", "reviewer_response", "scada_main_comparison"); os.makedirs(OUT, exist_ok=True)
DET = ["NIS", "CUSUM", "LEAKY", "JIT", "K2", "K1"]; EXP = 47


def main():
    keep, thr = {}, []
    for c in X.CASES:
        for s in X.SEEDS:
            d = M.load(c, s, "cal"); n = len(d["cal_nis"]); r = X.rng_for(EXP, c, s, 0); on = X.pseudo_onset(n)
            for t in T.T_SCAN:
                iat = T.arrival_intervals(r, t, np.zeros((n, S.L)))
                D = X.Detectors(d["cal_nis"].astype(float), iat, int(d["m"])); q = D.stats(d["cal_nis"].astype(float), iat); keep[c, s, t] = D
                thr += [(c, s, t, k, X.seq_threshold(q[k], on, 0.05)) for k in DET]
    F = pd.DataFrame(thr, columns=["case", "seed", "scan_interval_s", "detector", "threshold"]); F.to_csv(os.path.join(OUT, "thresholds.csv"), index=False, float_format="%.17g")
    F = F.set_index(["case", "seed", "scan_interval_s", "detector"]).threshold; rows = []
    for c in X.CASES:
        for s in X.SEEDS:
            e = M.load(c, s, "eval"); b = e["ben_nis"].astype(float); a = e["att_nis"].astype(float); r = X.rng_for(EXP, c, s, 1); names = [str(x) for x in e["classes"]]
            slow = np.where(e["att_cls"] == names.index("timing"), np.array(S.TIMING_DELTA)[e["att_tier"]], 0.0)
            for t in T.T_SCAN:
                qb = keep[c, s, t].stats(b, T.arrival_intervals(r, t, np.zeros((len(b), S.L))))
                ia = np.concatenate([T.arrival_intervals(r, t, np.zeros((1, S.L)), [o], v) for o, v in zip(e["att_onset"], slow)]); qa = keep[c, s, t].stats(a, ia)
                for k in DET:
                    fa = X.eval_alarm(qb[k] > F[c, s, t, k], X.pseudo_onset(len(b)))[0]; det = X.eval_alarm(qa[k] > F[c, s, t, k], e["att_onset"])[0]
                    for ci, cn in enumerate(names):
                        for tier in range(4):
                            m = (e["att_cls"] == ci) & (e["att_tier"] == tier); rows.append((c, s, t, cn, tier, k, int(m.sum()), int(det[m].sum()), len(b), int(fa.sum())))
    E = pd.DataFrame(rows, columns=["case", "seed", "scan_interval_s", "class", "tier", "detector", "n_sequences", "n_detected", "n_benign_sequences", "n_false_alarms"])
    E.to_csv(os.path.join(OUT, "detection_per_seed.csv"), index=False)
    G = E.groupby(["scan_interval_s", "class", "tier", "detector"], sort=False)[["n_sequences", "n_detected", "n_benign_sequences", "n_false_alarms"]].sum().reset_index()
    G["detection_probability"] = G.n_detected / G.n_sequences; G["realized_sequence_fa"] = G.n_false_alarms / G.n_benign_sequences
    G.to_csv(os.path.join(OUT, "summary.csv"), index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
