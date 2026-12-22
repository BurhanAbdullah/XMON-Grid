#!/usr/bin/env python3
"""Independent recomputation of the reviewer-response tables from raw_npz.

Imports nothing from the analysis scripts (xmon_ext, matched_fpr, common_eval, ...). All detector
recursions are written again here as plain per-sequence loops. Exit status 0 only if every check passes.
The pooled CSV files store 8 significant digits, so their tolerance is 1e-7; the matched-FPR file is compared to 1e-9.
"""
import glob, hashlib, math, os, sys
import numpy as np, pandas as pd
from scipy.stats import chi2

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
fail = []


def report(name, ok, info=""):
    print(("PASS " if ok else "FAIL ") + name, info)
    if not ok:
        fail.append(name)


def loop_stats(nis, iat, mu, sd, mt, st, m):
    """Plain loops: NIS, CUSUM, EWMA, WINDOW, SCOMP, LEAKY, JIT for every sequence."""
    c99 = chi2.ppf(0.99, m); n, T = nis.shape
    o = {k: np.zeros((n, T)) for k in ("NIS", "CUSUM", "EWMA", "WINDOW", "SCOMP", "LEAKY", "JIT")}
    for i in range(n):
        g = th = 0.0; e = None; js = []
        x, t = nis[i].tolist(), iat[i].tolist()
        for k in range(T):
            g = max(0.0, g + (x[k] - mu) / sd - 0.5)
            e = x[k] if e is None else 0.2 * x[k] + 0.8 * e
            js.append(abs(t[k] - mt) / st); w = js[-20:]; jb = sum(w) / len(w)
            s = 0.5 * min(1, x[k] / (2 * c99)) + 0.3 * min(1, g / 10) + 0.2 * min(1, jb / 4)
            th = 0.9 * th + s
            o["NIS"][i, k], o["CUSUM"][i, k], o["EWMA"][i, k] = x[k], g, e
            o["WINDOW"][i, k] = sum(x[max(0, k - 9):k + 1])
            o["SCOMP"][i, k], o["LEAKY"][i, k], o["JIT"][i, k] = s, th, min(js[-1] / 3.5, jb / 2)
    return o


def add_votes(o, ref):
    lv = [np.array([[np.count_nonzero(ref[k] < v) for v in row] for row in o[k]]) / ref[k].size if o[k].size < 4000 else
          np.searchsorted(np.sort(ref[k].ravel()), o[k], side="left") / ref[k].size for k in ("NIS", "CUSUM", "JIT")]
    a = np.sort(np.array(lv), axis=0); o["K2"], o["K1"] = a[1], a[2]
    return o


def first_alarm(a, onset):
    out = []
    for i in range(len(a)):
        h = [k for k in range(onset[i], a.shape[1]) if a[i, k]]
        out.append(h[0] - onset[i] if h else -1)
    return np.array(out)


ONS = [40, 60, 80]


def matched():
    d = os.path.join(ROOT, "matched_fpr"); t = pd.read_csv(os.path.join(d, "matched_fpr_thresholds.csv"), float_precision="round_trip")
    sha = hashlib.sha256(open(os.path.join(d, "matched_fpr_thresholds.csv"), "rb").read()).hexdigest()
    report("matched-FPR thresholds match the frozen SHA-256", sha == open(os.path.join(d, "matched_fpr_thresholds.csv.sha256")).read().split()[0])
    ev = pd.read_csv(os.path.join(d, "matched_fpr_evaluation.csv")); key = ["class", "tier", "detector", "target_type", "nominal_target"]
    worst_t = worst_p = worst_f = 0.0; n = 0; dup = 0
    for (case, seed), T in t.groupby(["case", "seed"]):
        c = np.load(os.path.join(d, "raw_npz", f"{case}_{seed}_cal.npz")); e = np.load(os.path.join(d, "raw_npz", f"{case}_{seed}_eval.npz"))
        cn, ct = c["cal_nis"].astype(float), c["cal_iat"].astype(float); m = int(c["m"])
        streams = [cn[:, 0], c["val_nis"][:, 0].astype(float), e["ben_nis"][:, 0].astype(float), e["att_nis"][:, 0].astype(float)]
        for a in range(4):
            for b in range(a):
                dup += len(set(streams[a]) & set(streams[b]))
        P = (cn.mean(), cn.std() + 1e-9, ct.mean(), ct.std() + 1e-9, m)
        cal = loop_stats(cn, ct, *P); ref = {k: cal[k] for k in ("NIS", "CUSUM", "JIT")}; add_votes(cal, ref)
        ben = add_votes(loop_stats(e["ben_nis"].astype(float), e["ben_iat"].astype(float), *P), ref)
        att = add_votes(loop_stats(e["att_nis"].astype(float), e["att_iat"].astype(float), *P), ref)
        bon = [ONS[i % 3] for i in range(200)]; con = [ONS[i % 3] for i in range(len(cn))]; aon = e["att_onset"].astype(int)
        fixed = {"NIS": chi2.ppf(0.99, m), "CUSUM": 5.0, "JIT": 1.0, "LEAKY": cal["LEAKY"].mean() + 3 * cal["LEAKY"].std(),
                 "SCOMP": np.percentile(cal["SCOMP"], 99), "EWMA": np.percentile(cal["EWMA"], 99), "WINDOW": np.percentile(cal["WINDOW"], 99)}
        E = ev[(ev.case == case) & (ev.seed == seed)].set_index(key)
        names = [str(x) for x in e["classes"]]
        for r in T.itertuples():
            def flag(s):
                if r.target_type != "default_rule":
                    return s[r.detector] > r.threshold
                if r.detector in ("K1", "K2"):
                    v = sum((s[k] > fixed[k]).astype(int) for k in ("NIS", "CUSUM", "JIT")); return v >= int(r.detector[1])
                return s[r.detector] > fixed[r.detector]
            if r.target_type == "per_cycle":
                x = np.sort(cal[r.detector].ravel()); q = x[math.ceil(x.size * (1 - r.nominal_target)) - 1]
            elif r.target_type == "per_sequence":
                x = np.sort([cal[r.detector][i, con[i]:].max() for i in range(len(cn))]); q = x[math.ceil(len(x) * (1 - r.nominal_target)) - 1]
            else:
                q = fixed.get(r.detector, r.threshold)
            if q == q:
                worst_t = max(worst_t, abs(q - r.threshold) / max(1e-12, abs(q)))
            fb = flag(ben); fs = np.mean(first_alarm(fb, bon) >= 0); dl = first_alarm(flag(att), aon)
            for ci, cn_ in enumerate(names):
                for ti in range(4):
                    sel = (e["att_cls"] == ci) & (e["att_tier"] == ti); row = E.loc[(cn_, ti, r.detector, r.target_type, r.nominal_target)]
                    worst_p = max(worst_p, abs(np.mean(dl[sel] >= 0) - row.detection_probability)); n += 1
            worst_f = max(worst_f, abs(fs - row.achieved_sequence_fa), abs(fb.mean() - row.achieved_cycle_fpr))
    report("matched-FPR thresholds recomputed from calibration", worst_t < 1e-9, f"max rel diff {worst_t:.1e}")
    report("matched-FPR detection probabilities", worst_p < 1e-9, f"{n} cells, max diff {worst_p:.1e}")
    report("matched-FPR achieved false-alarm rates", worst_f < 1e-9, f"max diff {worst_f:.1e}")
    report("calibration / validation / evaluation streams share no values", dup == 0, f"{dup} shared first-cycle values")


def pooled(folder, csv, cal_key, ben_key, cell_key, m_key, meta, n_check=6):
    """Pooled-calibration experiments: recompute default-rule and 1 % per-cycle results for NIS, CUSUM, K2, LEAKY."""
    d = os.path.join(ROOT, folder); E = pd.read_csv(os.path.join(d, csv)); seeds = [2026, 2027, 2028, 2029, 2030]; worst = 0.0; n = 0
    rng = np.random.default_rng(0)
    groups = list(E.groupby(meta, sort=False)); pick = sorted(rng.choice(len(groups), min(n_check, len(groups)), replace=False))
    for gi in pick:
        k, G = groups[gi]; k = k if isinstance(k, tuple) else (k,); info = dict(zip(meta, k)); case = info["case"]
        raw = {s: np.load(os.path.join(d, "raw_npz", f"{case}_{s}.npz")) for s in seeds if os.path.exists(os.path.join(d, "raw_npz", f"{case}_{s}.npz"))}
        cn, ct = (np.concatenate([raw[s][cal_key(info, w)] for s in raw]).astype(float) for w in ("nis", "iat")); m = int(raw[2026][m_key(info)])
        P = (cn.mean(), cn.std() + 1e-9, ct.mean(), ct.std() + 1e-9, m); cal = loop_stats(cn, ct, *P)
        thr = {("NIS", "default_rule"): chi2.ppf(0.99, m), ("CUSUM", "default_rule"): 5.0, ("LEAKY", "default_rule"): cal["LEAKY"].mean() + 3 * cal["LEAKY"].std()}
        for q in ("NIS", "CUSUM", "LEAKY"):
            x = np.sort(cal[q].ravel()); thr[q, "per_cycle"] = x[math.ceil(x.size * 0.99) - 1]
        for s in raw:
            ben = loop_stats(raw[s][ben_key(info, "nis")].astype(float), raw[s][ben_key(info, "iat")].astype(float), *P)
            for (cls, tier), H in G[G.seed == s].groupby(["class", "tier"]):
                a, t = cell_key(raw[s], info, cls, tier); st = loop_stats(a.astype(float), t.astype(float), *P); on = [ONS[i % 3] for i in range(len(a))]
                H = H.set_index(["detector", "threshold_rule"])
                for q, h in thr.items():
                    p = np.mean(first_alarm(st[q[0]] > h, on) >= 0); fb = (ben[q[0]] > h).mean()
                    worst = max(worst, abs(p - H.loc[q].detection_probability), abs(fb - H.loc[q].achieved_cycle_fpr)); n += 1
                v = sum((st[z] > {"NIS": chi2.ppf(0.99, m), "CUSUM": 5.0, "JIT": 1.0}[z]).astype(int) for z in ("NIS", "CUSUM", "JIT")) >= 2
                worst = max(worst, abs(np.mean(first_alarm(v, on) >= 0) - H.loc[("K2", "default_rule")].detection_probability)); n += 1
    report(f"{folder}: {csv}", worst < 1e-7, f"{len(pick)} of {len(groups)} conditions, {n} values, max diff {worst:.1e}")


CELLS = [("outage", t) for t in range(4)] + [("stealth_fdia", t) for t in range(4)] + [("ramp_bias", t) for t in range(4)]


def idx_cell(prefix):
    def f(raw, info, cls, tier):
        p = info[prefix]; q = raw[f"{p}|att_cell"] == CELLS.index((cls, tier)); return raw[f"{p}|att_nis"][q], raw[f"{p}|att_iat"][q]
    return f


def scada_cell(raw, info, cls, tier):
    p = f"{info['profile']}|{cls}{tier}"; return raw[f"{p}|{info['stale_handling']}"], raw[f"{p}|iat{info['scan_interval_s']:g}"]


def jacobians():
    sys.path.insert(0, os.path.abspath(os.path.join(ROOT, "..", "..")))
    from core.grid_topology import get_ieee_case_data, build_ybus
    C = pd.read_csv(os.path.join(ROOT, "measurement_sets", "measurement_configurations.csv")); O = pd.read_csv(os.path.join(ROOT, "measurement_sets", "observability_diagnostics.csv"))
    from pypower.api import ppoption, runpf
    import importlib
    bad = 0; n = 0; worst = 0
    for case, G in C.groupby("case"):
        cd = get_ieee_case_data(case); Y, _, _ = build_ybus(cd); N = len(Y)
        res, ok = runpf(getattr(importlib.import_module("pypower." + case), case)(), ppoption(VERBOSE=0, OUT_ALL=0)); b = res["bus"]
        th0 = np.deg2rad(b[:, 8] - b[0, 8]); v0 = b[:, 7]; br = cd["branch"]
        def z(x):                                           # complex-power formulation, independent of xmon_ext
            V = x[N - 1:] * np.exp(1j * np.concatenate([[0], x[:N - 1]])); S = V * np.conj(Y @ V)
            f, t = br[:, 0].astype(int) - 1, br[:, 1].astype(int) - 1; y = 1 / (br[:, 2] + 1j * br[:, 3]); tap = np.where(br[:, 8] == 0, 1, br[:, 8]) * np.exp(1j * np.deg2rad(br[:, 9]))
            Sf = V[f] * np.conj((y + 0.5j * br[:, 4]) / abs(tap)**2 * V[f] - y / np.conj(tap) * V[t])
            return np.concatenate([x[N - 1:], S.real, S.imag, Sf.real, Sf.imag])
        x0 = np.concatenate([th0[1:], v0]); h = 1e-6
        J = np.array([(z(x0 + h * e) - z(x0 - h * e)) / (2 * h) for e in np.eye(2 * N - 1)]).T
        for r in G.itertuples():
            i = lambda s: np.array([int(q) - 1 for q in str(s).split()], int) if isinstance(s, str) or s == s else np.array([], int)
            sel = lambda s: i("" if s != s else str(int(s)) if isinstance(s, float) else s)
            v, p, f = sel(r.voltage_buses), sel(r.injection_buses), sel(r.flow_branches); L = len(br)
            H = J[np.concatenate([v, N + p, 2 * N + p, 3 * N + f, 3 * N + L + f])]; sv = np.linalg.svd(H, compute_uv=False)
            rk = int((sv > 1e-6).sum()); o = O[(O.case == case) & (O.configuration == r.configuration) & (O.state == "solved_nominal")].iloc[0]; n += 1
            bad += rk != o.numerical_rank
            if rk == 2 * N - 1:
                worst = max(worst, abs(sv[-1] - o.sigma_min) / o.sigma_min)
    report("observability: rank from an independent complex-power Jacobian", bad == 0, f"{n} configurations")
    report("observability: smallest singular values", worst < 1e-3, f"max rel diff {worst:.1e}")


if __name__ == "__main__":
    matched()
    pooled("measurement_sets", "detection_by_measurement_set.csv", lambda i, w: f"{i['configuration']}|cal_{w}", lambda i, w: f"{i['configuration']}|ben_{w}",
           idx_cell("configuration"), lambda i: f"{i['configuration']}|m", ["case", "configuration"])
    pooled("operating_points", "detection_by_operating_point.csv", lambda i, w: (i["operating_point"] if i["calibration"] == "recalibrated" else "OP0_nominal") + f"|cal_{w}",
           lambda i, w: f"{i['operating_point']}|ben_{w}", idx_cell("operating_point"), lambda i: "m", ["case", "operating_point", "calibration"], 8)
    pooled("scada_timing", "detection_by_scada_condition.csv", lambda i, w: f"{i['profile']}|cal|" + (i["stale_handling"] if w == "nis" else f"iat{i['scan_interval_s']:g}"),
           lambda i, w: f"{i['profile']}|ben|" + (i["stale_handling"] if w == "nis" else f"iat{i['scan_interval_s']:g}"), scada_cell, lambda i: "m",
           ["case", "profile", "stale_handling", "scan_interval_s"], 6)
    pooled("coordinated_attacks", "attack_detection.csv", lambda i, w: f"cal|{w}", lambda i, w: f"ben|{w}", lambda r, i, c, t: (r[f"{c}{t}|nis"], r[f"{c}{t}|iat"]),
           lambda i: "m", ["case"], 4)
    jacobians()
    print("ALL PASS" if not fail else f"{len(fail)} FAILED"); sys.exit(bool(fail))
