#!/usr/bin/env python3
"""Realized false-alarm probability of the frozen per-sequence 5 % thresholds (R3-5).

realized_false_alarms.csv      per network and detector: 1,000 benign evaluation sequences (5 seeds x 200), pooled Wilson interval, range over seeds
threshold_sampling_check_case9.csv   post hoc diagnostic: exceedance of the SAME frozen thresholds on 6,000 further benign 9-bus sequences
                               (experiment id 99). It separates the sampling error of the thresholds from that of the evaluation sample.
No threshold is changed and no detection result uses these additional sequences. Usage: false_alarm_audit.py [check]"""
import os, sys
import numpy as np, pandas as pd
import matched_fpr as M, xmon_ext as X
DET = ["NIS", "CUSUM", "EWMA", "WINDOW", "LEAKY", "JIT", "K2", "K1"]


def table():
    e = pd.read_csv(os.path.join(M.OUT, "matched_fpr_evaluation.csv")); e = e[(e.target_type == "per_sequence") & (e.nominal_target == 0.05)].drop_duplicates(["case", "seed", "detector"]); r = []
    for (c, d), g in e.groupby(["case", "detector"], sort=False):
        if d in DET:
            n = int(g.n_benign_sequences.sum()); k = int(round((g.achieved_sequence_fa * g.n_benign_sequences).sum())); lo, hi = X.wilson(k, n)
            r.append((c, d, 0.05, n, k, k / n, lo, hi, g.achieved_sequence_fa.min(), g.achieved_sequence_fa.max()))
    pd.DataFrame(r, columns=["case", "detector", "nominal_target", "n_benign_sequences", "n_false_alarms", "realized_probability", "wilson95_low", "wilson95_high", "min_over_seeds", "max_over_seeds"]).to_csv(
        os.path.join(M.OUT, "realized_false_alarms.csv"), index=False, float_format="%.6g")


def check(n=6000):
    t = pd.read_csv(M.THR, float_precision="round_trip"); t = t[(t.target_type == "per_sequence") & (t.nominal_target == 0.05)].set_index(["case", "seed", "detector"]).threshold; c = "case9"
    a, b = M.sim_benign(X.Net(c), X.rng_for(99, c, 1, 0), X.nominal_state(c), n); on = X.pseudo_onset(n); r = []
    for s in X.SEEDS:
        D, _ = M.detectors(c, s); q = D.stats(a.astype(float), b.astype(float))
        r += [(c, s, d, n, float(X.eval_alarm(q[d] > t[c, s, d], on)[0].mean())) for d in DET]
    pd.DataFrame(r, columns=["case", "threshold_seed", "detector", "n_benign_sequences", "exceedance_probability"]).to_csv(os.path.join(M.OUT, "threshold_sampling_check_case9.csv"), index=False, float_format="%.6g")


if __name__ == "__main__":
    M.check_frozen(); table()
    if sys.argv[1:] == ["check"]:
        check()
