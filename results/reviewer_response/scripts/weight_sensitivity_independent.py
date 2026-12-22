#!/usr/bin/env python3
"""Composite-weight, forgetting-factor and threshold-rule sensitivity on the independent matched-FPR streams (R2-7e).

Replaces the case118 rows of weight_sensitivity/ (computed from the superseded v2 state) and uses separate calibration and
evaluation data for all four networks. For each of 66 weight vectors x 4 forgetting factors:
  rule mean+k sd (k = 2, 3, 4): threshold = mean + k sd of the calibration Theta
  rule matched:                 threshold = 5 % sequence false-alarm probability on calibration
"""
import itertools, os
import numpy as np, pandas as pd
import xmon_ext as X, matched_fpr as M

OUT = os.path.join(X.REPO, "results", "reviewer_response", "weight_sensitivity_independent"); os.makedirs(OUT, exist_ok=True)
SIM = [(a / 10, b / 10, round((10 - a - b) / 10, 10)) for a in range(11) for b in range(11 - a)]; AL = [0.80, 0.85, 0.90, 0.95]


def comps(D, nis, iat):
    g = X.cusum(nis, D.mu0, D.sd0); _, jb = X.jitter(iat, D.muT, D.sdT)
    return np.stack([np.minimum(1, nis / (2 * D.nis_thr)), np.minimum(1, g / 10), np.minimum(1, jb / 4)]).astype(np.float32)


def leak(c, a):
    t = np.empty_like(c); s = np.zeros(c.shape[:2], np.float32)
    for k in range(c.shape[2]):
        s = a * s + c[:, :, k]; t[:, :, k] = s
    return t                                       # linear in the weights, so the three parts can be combined later


def main():
    rows = []
    for case in X.CASES:
        for seed in X.SEEDS:
            D, d = M.detectors(case, seed); e = M.load(case, seed, "eval"); f = lambda a: a.astype(float)
            C, B, A = comps(D, f(d["cal_nis"]), f(d["cal_iat"])), comps(D, f(e["ben_nis"]), f(e["ben_iat"])), comps(D, f(e["att_nis"]), f(e["att_iat"]))
            on, onc, cl = e["att_onset"].astype(int), X.pseudo_onset(200), e["att_cls"]; pa, pb = X.post_mask(on), X.post_mask(onc)
            for al in AL:
                Lc, Lb, La = leak(C, al), leak(B, al), leak(A, al)
                for w in SIM:
                    c, b, a = (np.tensordot(np.float32(w), z, 1) for z in (Lc, Lb, La))
                    bm, am = np.where(pb, b, -1).max(1), np.where(pa, a, -1).max(1); mu, sd = float(c.mean(dtype=float)), float(c.std(dtype=float))
                    th = {f"mean+{k}sd": mu + k * sd for k in (2, 3, 4)}; th["matched_seq_5pct"] = X.seq_threshold(c, onc, 0.05)
                    for r, h in th.items():
                        fa = (bm > h).mean(); det = am > h; p = [det[cl == i].mean() for i in range(5)]
                        rows.append((case, seed, *w, al, r, fa, (b > h).mean(), *p, np.mean(p)))
        print(case, flush=True)
    k = ["w_nis", "w_cusum", "w_timing", "forgetting", "threshold_rule"]; cn = M.CLASSES[:5]
    E = pd.DataFrame(rows, columns=["case", "seed"] + k + ["sequence_fa", "cycle_fpr"] + cn + ["mean_detection"])
    E.groupby(["case"] + k, sort=False).mean(numeric_only=True).drop(columns="seed").reset_index().to_csv(os.path.join(OUT, "weight_grid_by_case.csv"), index=False, float_format="%.6g")
    S = E.groupby(k + ["seed"]).mean(numeric_only=True).groupby(k); T = S.mean().reset_index(); T["mean_detection_sd_over_seeds"] = S.mean_detection.std().values
    T.to_csv(os.path.join(OUT, "weight_grid_summary.csv"), index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
