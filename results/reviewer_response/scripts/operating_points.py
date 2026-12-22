#!/usr/bin/env python3
"""Loading / generation operating points (R2-7d, R3-2).

Stages: define | simulate CASE SEED | evaluate
Every operating point is a separate AC power-flow solution (PYPOWER, with
reactive limits enforced by PV-to-PQ switching at non-slack buses). Points that do
not converge or violate the validity rule below are kept in operating_points.csv with the reason and are
excluded from detection. Seeds only change noise and attack realisations, never the operating point.

Validity rule (fixed before any detection result): converged; largest P/Q mismatch between the
independent h(x) and the solved schedule < 1e-6 p.u.; all |V| in [0.90, 1.10] p.u.; slack-bus active
power inside its generator limits. Branch loading is not part of the rule and is not checked.
"""
import os, sys, time
import numpy as np, pandas as pd
import xmon_ext as X, sequences as S
from xmon_ext import Detectors, CASES, SEEDS, MON

OUT = os.path.join(X.REPO, "results", "reviewer_response", "operating_points")
RAW = os.path.join(OUT, "raw_npz"); os.makedirs(RAW, exist_ok=True)
EXP, N_CAL, N_BEN, N_ATT, N_TR = 43, 40, 40, 3, 6
CELLS = [("outage", t) for t in range(4)] + [("stealth_fdia", t) for t in range(4)] + [("ramp_bias", t) for t in range(4)]
# id: (P-load factor, Q-load factor, dispatch rule, description)
OPS = {
    "OP0_nominal": (1.00, 1.00, "base", "published case"),
    "OP1_load070": (0.70, 0.70, "scaled", "light load, generation scaled with load"),
    "OP2_load085": (0.85, 0.85, "scaled", "reduced load, generation scaled with load"),
    "OP3_load115": (1.15, 1.15, "scaled", "increased load, generation scaled with load"),
    "OP4_load130": (1.30, 1.30, "scaled", "heavy load, generation scaled with load"),
    "OP5_redispatch": (1.00, 1.00, "shift", "30 % of the largest non-slack unit moved to the other non-slack units (to the slack if none)"),
    "OP6_slackheavy": (1.00, 1.00, "slack", "all non-slack units reduced by 20 %, slack picks up"),
    "OP7_reactive": (1.00, 1.40, "base", "reactive demand +40 %"),
    "OP8_nonuniformA": (1.00, 1.00, "random", "bus loads scaled independently, U(0.75,1.25), draw A"),
    "OP9_nonuniformB": (1.00, 1.00, "random", "bus loads scaled independently, U(0.75,1.25), draw B"),
    "OP10_load200": (2.00, 2.00, "scaled", "extreme load, generation scaled with load"),
    "OP11_load320": (3.20, 3.20, "scaled", "beyond-nose stress case, generation scaled with load"),
}
TRANS = [("OP0_nominal", "OP3_load115", 100), ("OP0_nominal", "OP3_load115", 20),
         ("OP0_nominal", "OP2_load085", 100), ("OP0_nominal", "OP5_redispatch", 100)]


def build(cd, op):
    kp, kq, rule, _ = OPS[op]
    bus, gen = np.array(cd["bus"], float), np.array(cd["gen"], float)
    slack = int(bus[bus[:, 1] == 3, 0][0])
    ns = np.where((gen[:, 0] != slack) & (gen[:, 7] > 0) & (gen[:, 1] > 0))[0]
    fp, fq = np.full(len(bus), kp), np.full(len(bus), kq)
    if rule == "random":
        rng = np.random.default_rng([EXP, X.CASE_ID[cd["case_name"]], 0 if op.endswith("A") else 1])
        fp = rng.uniform(0.75, 1.25, len(bus)); fq = fp
    bus[:, 2] *= fp; bus[:, 3] *= fq
    if rule == "scaled":
        gen[:, 1] *= kp
    elif rule == "slack":
        gen[ns, 1] *= 0.8
    elif rule == "shift" and len(ns):
        i = ns[np.argmax(gen[ns, 1])]; dp = 0.3 * gen[i, 1]; gen[i, 1] -= dp
        o = ns[ns != i]
        if len(o):
            gen[o, 1] += dp / len(o)
    return bus, gen


def solve(cd, op):
    bus, gen = build(cd, op)
    return bus, gen, *X.solve_pf(cd, bus, gen, qlim=True)


def check(net, cd, x, ok, res, why):
    d = dict(converged=ok, max_p_mismatch=np.nan, max_q_mismatch=np.nan, vmin=np.nan, vmax=np.nan, slack_p_mw=np.nan,
             slack_within_limits=False, n_pv_to_pq=np.nan, total_load_mw=np.nan, total_load_mvar=np.nan,
             max_angle_deg=np.nan, valid=False, reason=why)
    if not ok:
        return d
    b, g = np.asarray(res["bus"], float), np.asarray(res["gen"], float)
    N, base = net.N, cd["baseMVA"]
    z = net.h(x[None])[0]
    sp, sq = -b[:, 2] / base, -b[:, 3] / base
    for r in g[g[:, 7] > 0]:
        sp[int(r[0]) - 1] += r[1] / base; sq[int(r[0]) - 1] += r[2] / base
    slack = int(np.asarray(cd["bus"])[np.asarray(cd["bus"])[:, 1] == 3, 0][0])
    gs = g[(g[:, 0] == slack) & (g[:, 7] > 0)][0]
    d.update(max_p_mismatch=abs(z[N:2*N] - sp).max(), max_q_mismatch=abs(z[2*N:3*N] - sq).max(), vmin=b[:, 7].min(),
             vmax=b[:, 7].max(), slack_p_mw=gs[1], slack_within_limits=bool(gs[9] - 1e-6 <= gs[1] <= gs[8] + 1e-6),
             n_pv_to_pq=int(res["n_switched"]), total_load_mw=b[:, 2].sum(), total_load_mvar=b[:, 3].sum(),
             max_angle_deg=abs(np.rad2deg(x[:N-1])).max())
    bad = []
    if max(d["max_p_mismatch"], d["max_q_mismatch"]) > 1e-6: bad.append("mismatch")
    if d["vmin"] < 0.90 or d["vmax"] > 1.10: bad.append("voltage outside [0.90, 1.10]")
    if not d["slack_within_limits"]: bad.append("slack active power outside limits")
    d.update(valid=not bad, reason="; ".join(bad))
    return d


def define():
    a, b = [], []
    for case in CASES:
        cd = X.get_ieee_case_data(case); net = X.Net(case)
        for op, (kp, kq, rule, desc) in OPS.items():
            bus, gen, x, ok, res, why = solve(cd, op)
            d = check(net, cd, x, ok, res, why)
            a.append(dict(case=case, operating_point=op, p_load_factor=kp if rule != "random" else np.nan,
                          q_load_factor=kq if rule != "random" else np.nan, dispatch_rule=rule, description=desc,
                          total_load_mw=d["total_load_mw"], total_load_mvar=d["total_load_mvar"], valid=d["valid"], reason=d["reason"]))
            b.append(dict(case=case, operating_point=op, **{k: v for k, v in d.items() if not k.startswith("total")}))
    A, B = pd.DataFrame(a), pd.DataFrame(b)
    A.to_csv(os.path.join(OUT, "operating_points.csv"), index=False, float_format="%.10g")
    B.to_csv(os.path.join(OUT, "powerflow_validation.csv"), index=False, float_format="%.6g")
    return A, B


f32 = np.float32


def simulate(case, seed):
    A = pd.read_csv(os.path.join(OUT, "operating_points.csv"))
    ok = list(A[(A.case == case) & A.valid].operating_point)
    cd, net, t0 = X.get_ieee_case_data(case), X.Net(case), time.time()
    d = {"m": net.m}
    for op in ok:
        k = list(OPS).index(op)
        bus, gen, x0 = solve(cd, op)[:3]
        # outage variants at this operating point (generator outputs and loads of the point)
        outs, _ = X.outage_variants(cd, bus, gen)
        for part, st, n in (("cal", 0, N_CAL), ("ben", 1, N_BEN)):
            Z, T = S.generate(net, X.rng_for(EXP, case, seed, 100 * k + st), "benign", 0, X.pseudo_onset(n), x0)
            d[f"{op}|{part}_nis"], d[f"{op}|{part}_iat"] = S.run_batches(net, Z).astype(f32), T.astype(f32)
        rng = X.rng_for(EXP, case, seed, 100 * k + 2)
        nis, iat, idx = [], [], []
        for ci, (cls, tier) in enumerate(CELLS):
            Z, T = S.generate(net, rng, cls, tier, X.pseudo_onset(N_ATT), x0, outs)
            if Z is None:
                print("infeasible outage", case, op, tier, outs[tier][3]); continue
            nis.append(S.run_batches(net, Z)); iat.append(T); idx += [ci] * N_ATT
        d[f"{op}|att_nis"], d[f"{op}|att_iat"] = np.concatenate(nis).astype(f32), np.concatenate(iat).astype(f32)
        d[f"{op}|att_cell"] = np.array(idx, np.int8)
    for j, (a, b, dur) in enumerate(TRANS):                 # benign transitions, power flow solved along the path
        if a not in ok or b not in ok:
            continue
        ba, ga = build(cd, a); bb, gb = build(cd, b)
        path = [X.solve_pf(cd, ba + u * (bb - ba), ga + u * (gb - ga), qlim=True)[0] for u in np.linspace(0, 1, dur + 1)]
        path, on = np.array(path), X.pseudo_onset(N_TR)
        rng = X.rng_for(EXP, case, seed, 5000 + j)
        W0 = S.benign_states(net, rng, np.zeros(net.n), N_TR)
        u = np.clip(np.arange(S.L)[None] - X.W - on[:, None] + 1, 0, dur)
        Z = np.stack([net.h(W0[i] + path[u[i]]) for i in range(N_TR)])
        Z += rng.normal(size=Z.shape) * net.sd
        d[f"trans{j}|nis"], d[f"trans{j}|iat"] = S.run_batches(net, Z).astype(f32), S.timing(rng, N_TR)[:, X.W:].astype(f32)
    np.savez_compressed(os.path.join(RAW, f"{case}_{seed}.npz"), **d)
    print("op", case, seed, "%.0f s" % (time.time() - t0), flush=True)


def evaluate():
    import common_eval as C
    A = pd.read_csv(os.path.join(OUT, "operating_points.csv"))
    rows, trans, diag = [], [], []
    for case in CASES:
        raw = {s: dict(np.load(os.path.join(RAW, f"{case}_{s}.npz"))) for s in SEEDS if os.path.exists(os.path.join(RAW, f"{case}_{s}.npz"))}      # case118: fewer seeds, see README
        ok, m = list(A[(A.case == case) & A.valid].operating_point), int(raw[SEEDS[0]]["m"])
        pool = lambda op, w: np.concatenate([raw[s][f"{op}|cal_{w}"] for s in raw])
        F = {op: C.Frozen(pool(op, "nis"), pool(op, "iat"), m) for op in ok}
        for op in ok:
            ben = {s: (raw[s][f"{op}|ben_nis"], raw[s][f"{op}|ben_iat"]) for s in raw}
            x = np.concatenate([ben[s][0] for s in raw]).astype(float)
            diag.append(dict(case=case, operating_point=op, benign_nis_over_m=x.mean() / m, benign_nis_var_over_2m=x.var() / (2 * m),
                             chi2_exceedance=(x > F[op].D.nis_thr).mean()))
            cells = []
            for ci, (cls, tier) in enumerate(CELLS):
                data = {}
                for s in raw:
                    q = raw[s][f"{op}|att_cell"] == ci
                    if q.any():
                        data[s] = (raw[s][f"{op}|att_nis"][q], raw[s][f"{op}|att_iat"][q], X.pseudo_onset(N_ATT))
                if data:
                    cells.append(dict(meta={"class": cls, "tier": tier}, data=data))
            for mode, f in (("recalibrated", F[op]), ("nominal_thresholds", F["OP0_nominal"])):
                rows += C.score(f, ben, cells, dict(case=case, operating_point=op, calibration=mode))
        f = F["OP0_nominal"]
        for j, (a, b, dur) in enumerate(TRANS):
            for s in raw:
                if f"trans{j}|nis" not in raw[s]:
                    continue
                al = f.alarms(raw[s][f"trans{j}|nis"], raw[s][f"trans{j}|iat"])
                for (d, r), v in al.items():
                    det, dl, n, tot = X.eval_alarm(v, X.pseudo_onset(N_TR))
                    trans.append(dict(case=case, seed=s, from_point=a, to_point=b, ramp_cycles=dur, detector=d, threshold_rule=r,
                                      n_sequences=N_TR, n_alarmed=int(det.sum()), sequence_false_alarm=det.mean(), cycle_false_alarm_rate=n.sum() / tot.sum()))
    E = pd.DataFrame(rows)
    E.to_csv(os.path.join(OUT, "detection_by_operating_point.csv"), index=False, float_format="%.10g")
    s = C.summary(E, ["case", "operating_point", "calibration", "class", "tier", "detector", "threshold_rule"])
    s.to_csv(os.path.join(OUT, "operating_condition_summary.csv"), index=False, float_format="%.10g")
    pd.DataFrame(trans).to_csv(os.path.join(OUT, "benign_transitions.csv"), index=False, float_format="%.10g")
    pd.DataFrame(diag).to_csv(os.path.join(OUT, "benign_nis_by_operating_point.csv"), index=False, float_format="%.10g")
    print(len(E), "rows;", len(s), "summary rows")


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "define":
        print(define()[0].to_string())
    elif c == "simulate":
        simulate(sys.argv[2], int(sys.argv[3]))
    elif c == "evaluate":
        evaluate()
