#!/usr/bin/env python3
"""Corrected starting and post-outage states against the PYPOWER solution: angles relative to bus 1, voltages, P and Q injections, complex power balance."""
import os
import numpy as np, pandas as pd
import xmon_ext as X
from core.data_pipeline import _nominal_state
from core.grid_topology import build_ybus, compute_h_x
rows = []
for case in X.CASES:
    cd = X.get_ieee_case_data(case); N = cd["num_buses"]; outs, _ = X.outage_variants(cd)
    for tag, x, c in [("nominal (core)", _nominal_state(case), cd)] + [(f"outage f={f}", o[0], o[1]) for f, o in zip(X.OUT_FRAC, outs)]:
        _, ok, res, _ = X.solve_pf(cd, branch=c["branch"]); b, g = res["bus"], res["gen"]; Y, G, B = build_ybus(c); p, q = -b[:, 2] / cd["baseMVA"], -b[:, 3] / cd["baseMVA"]
        for r in g[g[:, 7] > 0]:
            p[int(r[0]) - 1] += r[1] / cd["baseMVA"]; q[int(r[0]) - 1] += r[2] / cd["baseMVA"]
        V = b[:, 7] * np.exp(1j * np.deg2rad(b[:, 8])); Sx = V * np.conj(Y @ V); h = compute_h_x(x, G, B); th = np.concatenate([[0], x[:N - 1]])
        rows.append(dict(case=case, state=tag, converged=ok, bus1_angle_deg=b[0, 8], max_angle_error_rad=abs(th - np.deg2rad(b[:, 8] - b[0, 8])).max(), max_voltage_error=abs(x[N - 1:] - b[:, 7]).max(),
                         max_p_injection_error=abs(h[N:2 * N] - p).max(), max_q_injection_error=abs(h[2 * N:] - q).max(), max_complex_balance_error=abs(h[N:2 * N] + 1j * h[2 * N:] - Sx).max()))
E = pd.DataFrame(rows); E["valid"] = (E.max_angle_error_rad < 1e-10) & (E.max_p_injection_error < 1e-6) & (E.max_q_injection_error < 1e-6) & (E.max_complex_balance_error < 1e-10)
E.to_csv(os.path.join(X.REPO, "results", "reviewer_response", "reference_angle_repair", "state_validation.csv"), index=False, float_format="%.6g"); print(E.to_string())
