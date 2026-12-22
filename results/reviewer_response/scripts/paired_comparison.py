#!/usr/bin/env python3
"""Sequence-level paired comparison at the frozen 5 % sequence false-alarm thresholds (replaces the cycle-level McNemar tests).
The resampling unit is the sequence, resampled within each network x seed x tier cell (4000 bootstrap draws); every detector sees the same sequence."""
import os
import numpy as np, pandas as pd
import xmon_ext as X

D = os.path.join(X.REPO, "results", "reviewer_response", "matched_fpr")
PAIRS = [("CUSUM", "NIS"), ("LEAKY", "NIS"), ("K2", "NIS"), ("K2", "CUSUM"), ("K2", "LEAKY"), ("LEAKY", "CUSUM"), ("EWMA", "CUSUM"), ("WINDOW", "CUSUM"), ("K1", "K2")]
E = pd.read_csv(os.path.join(D, "matched_fpr_sequence_metrics.csv")); E = E[(E.nominal_target == 0.05) & (E["class"] != "benign_load")]
P = E.pivot_table(index=["class", "case", "seed", "tier", "sequence"], columns="detector", values="detected"); rng = np.random.default_rng(47); rows = []
for c in list(dict.fromkeys(E["class"])):
    Q = P.loc[c]; n = len(Q); a = Q.to_numpy(float); col = list(Q.columns); cells = Q.groupby(level=["case", "seed", "tier"]).ngroup().to_numpy(); o = np.argsort(cells, kind="stable"); a = a[o].reshape(-1, 10, len(col))
    ix = rng.integers(0, 10, (4000, a.shape[0], 10)); boot = np.stack([a[np.arange(a.shape[0])[:, None], ix[b]].mean((0, 1)) for b in range(4000)])
    for x, y in PAIRS:
        i, j = col.index(x), col.index(y); d = boot[:, i] - boot[:, j]; lo, hi = np.percentile(d, [2.5, 97.5])
        rows.append((c, x, y, n, a[..., i].mean(), a[..., j].mean(), (a[..., i] - a[..., j]).mean(), lo, hi, bool(lo > 0 or hi < 0)))
pd.DataFrame(rows, columns=["class", "detector_a", "detector_b", "n_sequences", "detection_a", "detection_b", "difference", "ci95_low", "ci95_high", "ci_excludes_zero"]).to_csv(
    os.path.join(D, "matched_fpr_paired_differences.csv"), index=False, float_format="%.6g")
