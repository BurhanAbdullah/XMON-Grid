#!/usr/bin/env python3
"""Coordinated, sparse and adaptive attacks (R3-3).

Stages: simulate CASE SEED | evaluate
Attacker models (threat_model.csv is written by evaluate):
  sparse_random      3 meters chosen at random, constant offset of tier x meter sd. No network knowledge.
  coordinated_region state-consistent a = h(x+c) - h(x) with the TRUE state and network; one connected region of
                     max(2, 7 % of N) buses, common shift of angle and voltage. All meters that change are written.
  coordinated_VP     same a, but the attacker has no access to the Q meters (V and P only) -> not state-consistent.
  temporal_ramp      coordinated_region grown linearly from 0 to the tier amplitude over 100 cycles, then held.
  model_informed     same region and amplitude, a = h_a(xh+c) - h_a(xh): series impedances known with 5 % random error,
                     state taken from the operator's last estimate (one cycle old).
  adaptive           reads all meters and runs an exact replica of the EKF. Each cycle it adds the largest step s <= s_max
                     along the region direction for which the replica NIS stays below its limit; otherwise it holds.
                     tiers 0,1: limit mu0 + kappa*sd0 (the CUSUM increment is then never positive); s_max 0.0005, 0.002
                     tiers 2,3: limit = chi-square threshold (NIS-aware only);                     s_max 0.0005, 0.002
No class is claimed to be formally stealthy. static_wls_* columns report the classical chi-square test on a static
WLS residual (m - n degrees of freedom), computed every 10th cycle.
"""
import os, sys, time
import numpy as np, pandas as pd
from scipy.stats import chi2
import xmon_ext as X, sequences as S, common_eval as C
from xmon_ext import CASES, SEEDS, W, MON

OUT = os.path.join(X.REPO, "results", "reviewer_response", "coordinated_attacks")
RAW = os.path.join(OUT, "raw_npz"); os.makedirs(RAW, exist_ok=True)
EXP, N_CAL, N_BEN, N_ATT, WLS_EVERY = 45, 40, 40, 6, 10
SPARSE, AMP, RAMP_END, SMAX = [3.0, 6.0, 12.0, 24.0], [0.001, 0.002, 0.004, 0.008], [0.005, 0.01, 0.02, 0.04], [0.0005, 0.002, 0.0005, 0.002]
CLASSES = ["sparse_random", "coordinated_region", "coordinated_VP", "temporal_ramp", "model_informed", "adaptive"]
CELLS = [(c, t) for c in CLASSES for t in range(4)]
L = S.L


def region(net, rng):
    """Connected bus set grown from a random seed bus; unit direction over its angles and voltages."""
    size = max(2, int(round(0.07 * net.N)))
    adj = [[] for _ in range(net.N)]
    for a, b in zip(net.f, net.t):
        adj[a].append(b); adj[b].append(a)
    R = [int(rng.integers(net.N))]
    while len(R) < size:
        fr = sorted({j for i in R for j in adj[i]} - set(R)); R.append(int(rng.choice(fr)))
    u = np.zeros(net.n)
    for i in R:
        if i > 0:
            u[i - 1] = 1.0
        u[net.N - 1 + i] = 1.0
    return u


def attack_batch(net, rng, x0, cls, tier, onset, nis_limit):
    b = len(onset); onset = np.asarray(onset)
    Xs = S.benign_states(net, rng, x0, b)
    noise = rng.normal(size=(b, L, net.m)) * net.sd
    Z = np.stack([net.h(Xs[i]) for i in range(b)]) + noise
    U = np.stack([region(net, rng) for _ in range(b)])
    act = np.arange(L)[None] - W >= onset[:, None]
    c_hist = np.zeros((b, L))
    hook = None
    if cls == "sparse_random":
        for i in range(b):
            j = rng.choice(net.m, 3, replace=False)
            Z[i][:, j] += act[i][:, None] * SPARSE[tier] * net.sd[j] * rng.choice([-1, 1], 3)
        U[:] = 0
    elif cls in ("coordinated_region", "coordinated_VP", "temporal_ramp"):
        a = act * AMP[tier]
        if cls == "temporal_ramp":
            a = np.clip((np.arange(L)[None] - W - onset[:, None] + 1) / 100.0, 0, 1) * RAMP_END[tier]
        c_hist = a
        for i in range(b):
            A = net.h(Xs[i] + a[i][:, None] * U[i]) - net.h(Xs[i])
            if cls == "coordinated_VP":
                A[:, 2 * net.N:] = 0
            Z[i] += A
    elif cls == "model_informed":
        nets = []
        for i in range(b):
            br = np.asarray(net.cd["branch"], float).copy(); br[:, 2:4] *= 1 + 0.05 * rng.normal(size=(len(br), 1))
            nets.append(X.Net(net.case, {**net.cd, "branch": br}))
        c_hist = act * AMP[tier]

        def hook(k, ekf, z):
            z = z.copy()
            for i in np.where(act[:, k])[0]:
                xh = ekf.x[i:i + 1]                       # prediction = operator's previous estimate
                z[i] += (nets[i].h(xh + AMP[tier] * U[i]) - nets[i].h(xh))[0]
            return z
    elif cls == "adaptive":
        amp = np.zeros(b); lim = nis_limit[0] if tier < 2 else nis_limit[1]

        def hook(k, ekf, z):
            on = act[:, k]
            if not on.any():
                return z
            def forged(a):
                xt = Xs[:, k]
                return z + on[:, None] * (net.h(xt + a[:, None] * U) - net.h(xt))
            lo, hi = np.zeros(b), np.full(b, SMAX[tier])
            ok = ekf.nis_of(forged(amp + hi))[0] <= lim
            for _ in range(7):
                mid = 0.5 * (lo + hi); g = ekf.nis_of(forged(amp + mid))[0] <= lim
                lo, hi = np.where(g, mid, lo), np.where(g, hi, mid)
            step = np.where(ok, SMAX[tier], lo) * on
            amp[:] = amp + step; c_hist[:, k] = amp
            return forged(amp)
    ekf_out = {}
    nis, wls = run_track(net, Z, hook, ekf_out)
    err = np.array([(ekf_out["x"][i] - Xs[i, -1]) @ U[i] / max(1, U[i].sum()) for i in range(b)])
    return nis, wls, c_hist[:, -1], err


def run_track(net, Z, hook, out):
    ekf = X.BatchEKF(net); b = Z.shape[0]; ekf.start(b)
    nis, wls = np.empty((b, L)), np.full((b, L), np.nan)
    for k in range(L):
        ekf.predict(); z = hook(k, ekf, Z[:, k]) if hook else Z[:, k]
        nis[:, k] = ekf.update(z)
        if k >= W and (k - W) % WLS_EVERY == 0:
            wls[:, k] = X.wls_J(net, ekf.x, z, ekf.rinv)
    out["x"] = ekf.x
    return nis[:, W:].astype(np.float32), wls[:, W:].astype(np.float32)


def simulate(case, seed):
    net, x0, t0 = X.Net(case), X.nominal_state(case), time.time(); d = {"m": net.m, "n": net.n}
    for part, st, n in (("cal", 0, N_CAL), ("ben", 1, N_BEN)):
        r = X.rng_for(EXP, case, seed, st); nis, wls, iat = [], [], []
        for i in range(0, n, 10):
            Z, T = S.generate(net, r, "benign", 0, X.pseudo_onset(10), x0)
            a, w = run_track(net, Z, None, {}); nis.append(a); wls.append(w); iat.append(T)
        d[f"{part}|nis"], d[f"{part}|wls"], d[f"{part}|iat"] = np.concatenate(nis), np.concatenate(wls), np.concatenate(iat).astype(np.float32)
    mu, sd = d["cal|nis"].astype(float).mean(), d["cal|nis"].astype(float).std()
    limits = (mu + X.KAPPA * sd, float(chi2.ppf(0.99, net.m))); d["nis_limits"] = np.array(limits)
    r = X.rng_for(EXP, case, seed, 2)
    for cls, t in CELLS:
        o = X.pseudo_onset(N_ATT); nis, wls, c, err = attack_batch(net, r, x0, cls, t, o, limits)
        k = f"{cls}{t}|"; d[k + "nis"], d[k + "wls"], d[k + "final_shift"], d[k + "estimate_error"] = nis, wls, c, err
        d[k + "iat"] = S.timing(r, N_ATT)[:, W:].astype(np.float32)
    np.savez_compressed(os.path.join(RAW, f"{case}_{seed}.npz"), **d)
    print("attack", case, seed, "%.0f s" % (time.time() - t0), flush=True)


def evaluate():
    rows, imp = [], []
    for case in CASES:
        raw = {s: dict(np.load(os.path.join(RAW, f"{case}_{s}.npz"))) for s in SEEDS}
        m, n = int(raw[SEEDS[0]]["m"]), int(raw[SEEDS[0]]["n"]); wthr = chi2.ppf(0.99, m - n)
        F = C.Frozen(np.concatenate([raw[s]["cal|nis"] for s in SEEDS]), np.concatenate([raw[s]["cal|iat"] for s in SEEDS]), m)
        ben = {s: (raw[s]["ben|nis"], raw[s]["ben|iat"]) for s in SEEDS}
        cells = [dict(meta={"class": c, "tier": t}, data={s: (raw[s][f"{c}{t}|nis"], raw[s][f"{c}{t}|iat"], X.pseudo_onset(N_ATT)) for s in SEEDS}) for c, t in CELLS]
        rows += C.score(F, ben, cells, dict(case=case))
        w = np.concatenate([raw[s]["ben|wls"] for s in SEEDS]); w = w[np.isfinite(w)]
        imp.append(dict(case=case, **{"class": "benign", "tier": -1}, n_sequences=200, static_wls_exceedance=(w > wthr).mean()))
        for c, t in CELLS:
            o = X.pseudo_onset(N_ATT); ex, tot = 0, 0
            for s in SEEDS:
                w = raw[s][f"{c}{t}|wls"]; q = np.isfinite(w) & X.post_mask(o); ex += (w[q] > wthr).sum(); tot += q.sum()
            fs = np.concatenate([raw[s][f"{c}{t}|final_shift"] for s in SEEDS]); er = np.concatenate([raw[s][f"{c}{t}|estimate_error"] for s in SEEDS])
            imp.append(dict(case=case, **{"class": c, "tier": t}, n_sequences=len(fs), static_wls_exceedance=ex / tot, mean_final_injected_shift=fs.mean() if c != "sparse_random" else np.nan,
                            mean_final_estimate_shift=er.mean() if c != "sparse_random" else np.nan, sd_final_estimate_shift=er.std(ddof=1) if c != "sparse_random" else np.nan))
    E = pd.DataFrame(rows)
    E.to_csv(os.path.join(OUT, "attack_detection.csv"), index=False, float_format="%.10g")
    C.summary(E, ["case", "class", "tier", "detector", "threshold_rule"]).to_csv(os.path.join(OUT, "attack_detection_summary.csv"), index=False, float_format="%.10g")
    pd.DataFrame(imp).to_csv(os.path.join(OUT, "attack_impact.csv"), index=False, float_format="%.8g")
    tm = [("sparse_random", "none", "write access to 3 meters", "corrupt measurements", "constant offset", "3, 6, 12, 24 meter sd"),
          ("coordinated_region", "true state, exact network", "all V, P, Q meters whose value changes", "shift the estimate of a connected region", "state-consistent", "0.001, 0.002, 0.004, 0.008 rad / p.u."),
          ("coordinated_VP", "true state, exact network", "V and P meters only", "shift the estimate of a connected region", "Q left unchanged, so not state-consistent", "as coordinated_region"),
          ("temporal_ramp", "true state, exact network", "all V, P, Q meters whose value changes", "slow persistent shift", "state-consistent, linear growth over 100 cycles", "final 0.005, 0.01, 0.02, 0.04 rad / p.u."),
          ("model_informed", "one-cycle-old operator estimate, impedances with 5 % sd error", "all V, P, Q meters whose value changes", "shift the estimate of a connected region", "consistent with the attacker's own model only", "as coordinated_region"),
          ("adaptive", "all meter values, exact replica of the EKF and its limits", "all V, P, Q meters", "largest shift that keeps the replica NIS below its limit", "state-consistent, step-limited", "CUSUM-aware (0,1) or NIS-aware (2,3); step cap 0.0005 or 0.002 per cycle")]
    pd.DataFrame(tm, columns=["class", "attacker_knowledge", "attacker_access", "objective", "constraint", "tiers"]).to_csv(os.path.join(OUT, "threat_model.csv"), index=False)
    print(len(E), "rows")


if __name__ == "__main__":
    {"simulate": lambda: simulate(sys.argv[2], int(sys.argv[3])), "evaluate": evaluate}[sys.argv[1]]()
