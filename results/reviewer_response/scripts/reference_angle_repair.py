#!/usr/bin/env python3
"""Effect of the reference-angle repair on the 118-bus results.

v2 STATE SEED   the reviewer-protocol-v2 run for case118 with the SAME random streams, sequence order and detector
                settings as run_v2.py, started from STATE = historical (va[1:]) or corrected (va[1:] - va[0]).
                `historical 2026` must reproduce the committed v2 NIS; that validates this driver.
v1              the submitted flat-start protocol for all cases (case118 with both states), seeds 2026-2030, core code.
compare         historical_vs_corrected_v2.csv, driver_validation.csv
"""
import os, sys, time
import numpy as np, pandas as pd
import xmon_ext as X
from xmon_ext import W, MON, ONSETS
from core.data_pipeline import get_ieee_case_data
import core.data_pipeline as DP

OUT = os.path.join(X.REPO, "results", "reviewer_response", "reference_angle_repair"); RAW = os.path.join(OUT, "raw_npz"); os.makedirs(RAW, exist_ok=True)
V2 = os.path.join(X.REPO, "results", "reviewer_protocol_v2", "raw_npz")
AMP, SLOPE, VS, TD, FR = [.0005, .001, .002, .004], [2e-5, 5e-5, 1e-4, 2e-4], [.005, .01, .02, .04], [.1, .2, .4, .8], X.OUT_FRAC
CLS = ["outage", "stealth_fdia", "ramp_bias", "voltage_scale", "timing"]; CID = {"benign": 0, **{c: i + 1 for i, c in enumerate(CLS)}, "benign_load": 6}


def raw_state(cd, state, branch=None):
    x, ok, res, _ = X.solve_pf(cd, branch=branch); b = res["bus"]; va = np.deg2rad(b[:, 8])
    return np.concatenate([va[1:] - (va[0] if state == "corrected" else 0.0), b[:, 7]])


def v2(state, seed):
    t0 = time.time(); net = X.Net("case118"); N, n, m = net.N, net.n, net.m; x0 = raw_state(net.cd, state)
    lq = np.concatenate([np.full(N - 1, .001), np.full(N, .002)])
    outs = []
    for (x, ocd, ok, _) in X.outage_variants(net.cd)[0]:
        outs.append((raw_state(net.cd, state, ocd["branch"]), X.Net("case118", ocd)))
    ss = np.random.SeedSequence([seed, 3]); R = [np.random.RandomState(int(q.generate_state(1)[0])) for q in ss.spawn(4)]

    def gen(rng, cls, tier, onset):                # draw order identical to run_v2.gen_sequence
        c = np.concatenate([rng.normal(0, 1, N - 1) * AMP[tier], rng.normal(0, 1, N) * AMP[tier]]) if cls == "stealth_fdia" else None
        xs, ez, dt = np.empty((W + MON, n)), np.empty((W + MON, m)), np.empty(W + MON); x = x0.copy()
        for k in range(W + MON):
            x = x + rng.normal(0, 1, n) * lq; act = cls != "benign" and k - W >= onset; xs[k] = x
            ez[k] = rng.normal(0, 1, m) * net.sd; s = 1 + TD[tier] if act and cls == "timing" else 1.0
            dt[k] = max(1e-4, rng.normal(X.MU_T * s, X.SD_T * s))
        a = np.arange(W + MON) - W >= onset if cls != "benign" else np.zeros(W + MON, bool); Z = np.empty((W + MON, m)); xx = xs.copy()
        if cls == "outage": xx[a] += outs[tier][0] - x0
        if cls == "stealth_fdia": xx[a] += c
        if cls in ("voltage_scale", "benign_load"): xx[a, N - 1:] *= 1 - VS[tier]
        Z[~a] = net.h(xx[~a])
        if a.any(): Z[a] = (outs[tier][1] if cls == "outage" else net).h(xx[a])
        if cls == "ramp_bias": Z[a, :N] += SLOPE[tier] * (np.arange(W + MON)[a] - W - onset + 1)[:, None]
        return Z + ez, dt

    jobs = [(R[0], "benign", 0, 40, -1)] * 24 + [(R[1], "benign", 0, 40, -1)] * 24
    jobs += [(R[2], c, t, ONSETS[j % 3], t) for c in CLS for t in range(4) for j in range(10)] + [(R[3], "benign_load", t, ONSETS[j % 3], t) for t in range(4) for j in range(10)]
    nis, iat = [], []
    for i in range(0, len(jobs), 12):
        z = [gen(*j[:4]) for j in jobs[i:i + 12]]; nis.append(X.run_nis(net, np.stack([q[0] for q in z]))); iat.append(np.stack([q[1][W:] for q in z]))
    nis, iat = np.concatenate(nis), np.concatenate(iat); jt = jobs[24:]
    np.savez_compressed(os.path.join(RAW, f"v2_{state}_{seed}.npz"), cal_nis=nis[:24], cal_iat=iat[:24], nis=nis[24:].astype(np.float32), iat=iat[24:].astype(np.float32), m=m,
                        cls=np.array([CID[j[1]] for j in jt], np.int8), tier=np.array([j[4] for j in jt], np.int8), onset=np.array([j[3] if j[1] != "benign" else -1 for j in jt], np.int16))
    print("repair v2", state, seed, "%.0f s" % (time.time() - t0), flush=True)


def v1():
    """Submitted flat-start protocol with the unchanged core detectors, all four cases (start-up analysis)."""
    from core.xmon_model import XMONGridModel
    fixed, rows = DP._nominal_state, []
    for case in X.CASES:
        for state in (("historical", "corrected") if case == "case118" else ("corrected",)):
            DP._nominal_state = lambda c, s=state: raw_state(get_ieee_case_data(c), s)
            for seed in X.SEEDS:
                d = DP.generate_physical_dataset(case, num_calibration=200, num_validation=100, num_test_per_scenario=60, seed=seed)
                M = XMONGridModel(case); M.calibrate_benign(d["calibration"]["z"], d["calibration"]["iat"])
                Z, T, y = d["test"]["z"], d["test"]["iat"], d["test"]["labels"]; a = []
                for i in range(len(y)):
                    if i % 60 == 0:
                        M.reset()
                    a.append(M.step(Z[i], T[i])["d_k2"])
                a = np.array(a); late = np.arange(len(y)) % 60 >= 20
                rows.append(dict(case=case, state=state, seed=seed, recall=a[y == 1].mean(), fpr=a[y == 0].mean(), recall_k20=a[(y == 1) & late].mean(), fpr_k20=a[(y == 0) & late].mean()))
            print(rows[-1], flush=True)
    DP._nominal_state = fixed
    E = pd.DataFrame(rows); E.to_csv(os.path.join(OUT, "flat_start_protocol_k2.csv"), index=False, float_format="%.8g")
    print(E.groupby(["case", "state"], sort=False)[["recall", "fpr", "recall_k20", "fpr_k20"]].agg(["mean", "std"]).round(4).to_string())


def rates(nis, iat, cal_nis, cal_iat, m, cls, tier, onset):
    D = X.Detectors(cal_nis, cal_iat, m); al = D.fixed_alarms(D.stats(nis.astype(float), iat.astype(float))); on = np.where(onset < 0, X.pseudo_onset(len(onset)), onset); out = {}
    for det in ("NIS", "CUSUM", "JIT", "K2", "K1", "LEAKY", "EWMA", "WINDOW"):
        h = X.eval_alarm(al[det], on)[0]
        for c, i in CID.items():
            for t in ([-1] if c == "benign" else range(4)):
                out[c, t, det] = h[(cls == i) & (tier == t)].mean()
    return out, nis[cls == 0].mean() / m


def compare():
    old = np.load(os.path.join(V2, "case118_2026.npz")); new = np.load(os.path.join(RAW, "v2_historical_2026.npz")); a, b = old["nis"].reshape(264, 200), new["nis"].astype(float)
    val = dict(check="historical state, seed 2026, driver vs committed v2 raw file", max_relative_nis_difference=float((abs(a - b) / a).max()),
               calibration_max_relative_difference=float((abs(old["cal_nis"].reshape(24, 200) - new["cal_nis"]) / new["cal_nis"]).max()), calibration_iat_identical=bool(np.array_equal(old["cal_iat"].reshape(24, 200), new["cal_iat"])))
    pd.DataFrame([val]).to_csv(os.path.join(OUT, "driver_validation.csv"), index=False); print(val)
    H, C = [], []; ms = []
    tab = pd.read_csv(os.path.join(V2, "..", "tables", "v2_detection.csv")); tab = tab[tab.case == "case118"]; bt = pd.read_csv(os.path.join(V2, "..", "tables", "v2_adjusted_detection.csv")); bt = bt[bt.case == "case118"]
    for s in [q for q in X.SEEDS if os.path.exists(os.path.join(RAW, f"v2_corrected_{q}.npz"))]:
        d = np.load(os.path.join(RAW, f"v2_corrected_{s}.npz")); r, q = rates(d["nis"], d["iat"], d["cal_nis"], d["cal_iat"], int(d["m"]), d["cls"], d["tier"], d["onset"].astype(int)); ms.append(q)
        for (c, t, det), v in r.items():
            if c == "benign":
                h = bt[(bt.seed == s) & (bt.detector == det)].benign_ref.iloc[0]
            else:
                h = tab[(tab.seed == s) & (tab.cls == c) & (tab.tier == t) & (tab.detector == det)].detect_prob.iloc[0]
            C.append((s, c, t, det, h, v))
    E = pd.DataFrame(C, columns=["seed", "class", "tier", "detector", "historical", "corrected"]); E["difference"] = E.corrected - E.historical
    E.to_csv(os.path.join(OUT, "historical_vs_corrected_v2_per_seed.csv"), index=False, float_format="%.8g")
    G = E.groupby(["class", "tier", "detector"], sort=False).agg(historical=("historical", "mean"), corrected=("corrected", "mean"), difference=("difference", "mean"), difference_sd=("difference", "std")).reset_index()
    G.to_csv(os.path.join(OUT, "historical_vs_corrected_v2.csv"), index=False, float_format="%.8g"); print("corrected benign NIS/m", np.mean(ms)); print(G.reindex(G.difference.abs().sort_values(ascending=False).index).head(12).to_string())


if __name__ == "__main__":
    if sys.argv[1] == "v1": v1()
    elif sys.argv[1] == "v2": v2(sys.argv[2], int(sys.argv[3]))
    elif sys.argv[1] == "compare": compare()
