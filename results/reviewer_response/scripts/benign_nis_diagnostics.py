#!/usr/bin/env python3
"""Benign NIS statistics on the matched-FPR benign evaluation streams (200 sequences x 200 cycles per network and seed)."""
import os
import numpy as np, pandas as pd
from scipy.stats import chi2
import xmon_ext as X, matched_fpr as M
rows = []
for c in X.CASES:
    for s in X.SEEDS:
        x = M.load(c, s, "eval")["ben_nis"].astype(float); m = int(M.load(c, s, "cal")["m"])
        rows.append(dict(case=c, seed=s, m=m, mean_over_m=x.mean() / m, var_over_2m=x.var() / (2 * m), lag1_autocorrelation=np.corrcoef(x[:, :-1].ravel(), x[:, 1:].ravel())[0, 1], chi2_99_exceedance=(x > chi2.ppf(0.99, m)).mean()))
E = pd.DataFrame(rows); E.to_csv(os.path.join(M.OUT, "benign_nis_diagnostics.csv"), index=False, float_format="%.8g")
g = E.groupby("case", sort=False).agg(["mean", "std"]).drop(columns="seed", level=0); print(g.round(4).to_string())
