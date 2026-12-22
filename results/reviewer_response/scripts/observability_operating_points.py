#!/usr/bin/env python3
"""Rank, singular values and conditioning of every measurement set at every valid operating point (R2-6, R2-7d)."""
import os
import numpy as np, pandas as pd
import xmon_ext as X, measurement_sets as M, operating_points as O
A = pd.read_csv(os.path.join(O.OUT, "operating_points.csv")); rows = []
for case in X.CASES:
    cd = X.get_ieee_case_data(case)
    for op in A[(A.case == case) & A.valid].operating_point:
        x = O.solve(cd, op)[2]
        for cfg in M.CFG:
            net = M.make(case, cfg); H = net.hH(x[None])[1][0]; s = np.linalg.svd(H, compute_uv=False); w = np.linalg.svd(H / net.sd[:, None], compute_uv=False)
            rk = int((s > max(H.shape) * np.finfo(float).eps * s[0]).sum()); full = rk == net.n
            rows.append(dict(case=case, operating_point=op, configuration=cfg, n_measurements=net.m, n_states=net.n, numerical_rank=rk, observable=full, sigma_min=s[-1] if full else 0.0,
                             condition_number=s[0] / s[-1] if full else np.inf, weighted_condition_number=w[0] / w[-1] if full else np.inf))
E = pd.DataFrame(rows); E.to_csv(os.path.join(M.OUT, "observability_by_operating_point.csv"), index=False, float_format="%.6g")
print(E.groupby(["case", "configuration"], sort=False).agg(obs=("observable", "mean"), smin=("sigma_min", "min"), cmin=("weighted_condition_number", "min"), cmax=("weighted_condition_number", "max")).to_string())
