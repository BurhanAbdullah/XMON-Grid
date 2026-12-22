#!/usr/bin/env python3
"""Measurement coverage, Jacobian and observability (R2-6).

Stages: diagnose | simulate CASE SEED | evaluate
Rows of every configuration are chosen once with a fixed seed and stored in measurement_configurations.csv.
A configuration is used for detection only if the measurement Jacobian has full column rank and the
noise-weighted Jacobian R^-1/2 H has condition number below 1e6; both limits were set before detection.
"""
import os, sys, time, json
import numpy as np, pandas as pd
import xmon_ext as X, sequences as S, common_eval as C
from xmon_ext import CASES, SEEDS

OUT = os.path.join(X.REPO, "results", "reviewer_response", "measurement_sets")
RAW = os.path.join(OUT, "raw_npz"); os.makedirs(RAW, exist_ok=True)
EXP, N_CAL, N_BEN, N_ATT, COND_MAX = 42, 40, 40, 3, 1e6
CELLS = [("outage", t) for t in range(4)] + [("stealth_fdia", t) for t in range(4)] + [("ramp_bias", t) for t in range(4)]
# id: (share of buses with V, share with P/Q injection, share of branches with from-end P/Q flow, text)
CFG = {
    "M1_full_injection": (1.0, 1.0, 0.0, "V, P and Q at every bus (submitted configuration)"),
    "M2_injection_plus_flows": (1.0, 1.0, 1.0, "M1 plus from-end P/Q flow on every branch"),
    "M3_voltage_plus_flows": (1.0, 0.0, 1.0, "V at every bus and from-end P/Q flow on every branch, no injections"),
    "M4_partial_injection": (1.0, 0.7, 0.0, "V at every bus, P/Q injections at 70 % of buses"),
    "M5_partial_inj_flows": (0.5, 0.5, 0.5, "V and injections at 50 % of buses, flows on 50 % of branches"),
    "M6_reduced": (0.3, 0.3, 0.7, "V and injections at 30 % of buses, flows on 70 % of branches"),
    "M7_sparse": (0.3, 0.4, 0.2, "V at 30 %, injections at 40 %, flows on 20 % of branches"),
}


def rows_for(case, cfg):
    pv, pi, pf, _ = CFG[cfg]
    net = X.Net(case, with_flows=True); N, L = net.N, net.L
    rng = np.random.default_rng([EXP, X.CASE_ID[case], list(CFG).index(cfg)])
    pick = lambda n, p: np.sort(rng.permutation(n)[:int(np.ceil(p * n - 1e-9))])
    v, i, f = pick(N, pv), pick(N, pi), pick(L, pf)
    return np.concatenate([v, N + i, 2 * N + i, 3 * N + f, 3 * N + L + f]).astype(int), v, i, f


def make(case, cfg, cd=None):
    if cfg == "M1_full_injection":
        return X.Net(case, cd)
    r = rows_for(case, cfg)[0]
    return X.Net(case, cd, r, True)


def fd_jacobian(net, x, eps=1e-6):
    E = np.eye(net.n) * eps
    return ((net.h(x + E) - net.h(x - E)) / (2 * eps)).T


def diagnose():
    a, b, c = [], [], []
    for case in CASES:
        x0 = X.nominal_state(case)
        pts = {"solved_nominal": x0, "flat_start": np.concatenate([np.zeros(X.Net(case).N - 1), np.ones(X.Net(case).N)])}
        rng = np.random.default_rng([EXP, X.CASE_ID[case], 99])
        for j in range(3):
            pts[f"random_{j}"] = x0 + np.concatenate([rng.normal(0, 0.05, X.Net(case).N - 1), rng.normal(0, 0.02, X.Net(case).N)])
        for cfg, (pv, pi, pf, text) in CFG.items():
            net = make(case, cfg); _, v, i, f = rows_for(case, cfg)
            valid = True
            for name, x in pts.items():
                h, H = net.hH(x[None]); H = H[0]
                F = fd_jacobian(net, x)
                c.append(dict(case=case, configuration=cfg, state=name, step=1e-6, max_abs_difference=abs(H - F).max(),
                              relative_frobenius=np.linalg.norm(H - F) / np.linalg.norm(H)))
                sv = np.linalg.svd(H, compute_uv=False); sw = np.linalg.svd(H / net.sd[:, None], compute_uv=False)
                if len(sv) < net.n:
                    sv = np.pad(sv, (0, net.n - len(sv))); sw = np.pad(sw, (0, net.n - len(sw)))
                tol = max(net.m, net.n) * np.finfo(float).eps * sv[0]
                rank = int((sv > tol).sum())
                cw = sw[0] / sw[-1] if sw[-1] > 0 and rank == net.n else np.inf
                ok = rank == net.n and cw < COND_MAX
                b.append(dict(case=case, configuration=cfg, state=name, n_measurements=net.m, n_states=net.n, redundancy=net.m / net.n,
                              numerical_rank=rank, rank_tolerance=tol, unobservable_directions=net.n - rank, sigma_max=sv[0], sigma_min=sv[-1],
                              condition_number=sv[0] / sv[-1] if rank == net.n else np.inf, weighted_condition_number=cw, usable=ok))
                valid &= ok
            a.append(dict(case=case, configuration=cfg, description=text, n_voltage=len(v), n_injection_buses=len(i), n_flow_branches=len(f),
                          n_measurements=net.m, n_states=net.n, redundancy=net.m / net.n, used_for_detection=valid,
                          reason="" if valid else "rank deficient or weighted condition number >= 1e6 at one or more test states",
                          voltage_buses=" ".join(map(str, v + 1)), injection_buses=" ".join(map(str, i + 1)), flow_branches=" ".join(map(str, f + 1))))
    pd.DataFrame(a).to_csv(os.path.join(OUT, "measurement_configurations.csv"), index=False, float_format="%.10g")
    pd.DataFrame(b).to_csv(os.path.join(OUT, "observability_diagnostics.csv"), index=False, float_format="%.6g")
    pd.DataFrame(c).to_csv(os.path.join(OUT, "jacobian_validation.csv"), index=False, float_format="%.6g")


def usable(case):
    A = pd.read_csv(os.path.join(OUT, "measurement_configurations.csv"))
    return list(A[(A.case == case) & A.used_for_detection].configuration)


def simulate(case, seed):
    t0, x0, d = time.time(), X.nominal_state(case), {}
    for cfg in usable(case):
        k = list(CFG).index(cfg); net = make(case, cfg)
        outs, _ = X.outage_variants(net.cd)
        d[f"{cfg}|m"] = net.m
        for part, st, n in (("cal", 0, N_CAL), ("ben", 1, N_BEN)):
            Z, T = S.generate(net, X.rng_for(EXP, case, seed, 100 * k + st), "benign", 0, X.pseudo_onset(n), x0)
            d[f"{cfg}|{part}_nis"], d[f"{cfg}|{part}_iat"] = S.run_batches(net, Z).astype(np.float32), T.astype(np.float32)
        rng = X.rng_for(EXP, case, seed, 100 * k + 2); nis, iat, idx = [], [], []
        for ci, (cls, tier) in enumerate(CELLS):
            Z, T = S.generate(net, rng, cls, tier, X.pseudo_onset(N_ATT), x0, outs)
            nis.append(S.run_batches(net, Z)); iat.append(T); idx += [ci] * N_ATT
        d[f"{cfg}|att_nis"], d[f"{cfg}|att_iat"] = np.concatenate(nis).astype(np.float32), np.concatenate(iat).astype(np.float32)
        d[f"{cfg}|att_cell"] = np.array(idx, np.int8)
    np.savez_compressed(os.path.join(RAW, f"{case}_{seed}.npz"), **d)
    print("meas", case, seed, "%.0f s" % (time.time() - t0), flush=True)


def evaluate():
    rows, diag = [], []
    for case in CASES:
        raw = {s: dict(np.load(os.path.join(RAW, f"{case}_{s}.npz"))) for s in SEEDS}
        for cfg in usable(case):
            m = int(raw[SEEDS[0]][f"{cfg}|m"])
            F = C.Frozen(np.concatenate([raw[s][f"{cfg}|cal_nis"] for s in SEEDS]), np.concatenate([raw[s][f"{cfg}|cal_iat"] for s in SEEDS]), m)
            ben = {s: (raw[s][f"{cfg}|ben_nis"], raw[s][f"{cfg}|ben_iat"]) for s in SEEDS}
            x = np.concatenate([b[0] for b in ben.values()]).astype(float)
            diag.append(dict(case=case, configuration=cfg, m=m, benign_nis_over_m=x.mean() / m, chi2_exceedance=(x > F.D.nis_thr).mean()))
            cells = [dict(meta={"class": cls, "tier": t}, data={s: (raw[s][f"{cfg}|att_nis"][raw[s][f"{cfg}|att_cell"] == ci],
                     raw[s][f"{cfg}|att_iat"][raw[s][f"{cfg}|att_cell"] == ci], X.pseudo_onset(N_ATT)) for s in SEEDS})
                     for ci, (cls, t) in enumerate(CELLS)]
            rows += C.score(F, ben, cells, dict(case=case, configuration=cfg))
    E = pd.DataFrame(rows)
    E.to_csv(os.path.join(OUT, "detection_by_measurement_set.csv"), index=False, float_format="%.10g")
    C.summary(E, ["case", "configuration", "class", "tier", "detector", "threshold_rule"]).to_csv(
        os.path.join(OUT, "detection_by_measurement_set_summary.csv"), index=False, float_format="%.10g")
    pd.DataFrame(diag).to_csv(os.path.join(OUT, "benign_nis_by_measurement_set.csv"), index=False, float_format="%.10g")
    print(len(E), "rows")


if __name__ == "__main__":
    {"diagnose": diagnose, "simulate": lambda: simulate(sys.argv[2], int(sys.argv[3])), "evaluate": evaluate}[sys.argv[1]]()
