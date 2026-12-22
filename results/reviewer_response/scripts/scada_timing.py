#!/usr/bin/env python3
"""Seconds-scale SCADA polling (R2-5). SIMULATION with documented assumptions, not field data.

Stages: simulate CASE SEED | evaluate
Five separate effects are modelled (values and sources: scada_assumptions.csv):
  scan interval T       2, 4, 10 s
  scheduling jitter     Gaussian start-time jitter of each poll, sd 0.02 T
  latency               lognormal, median 0.15 s, log-sd 0.5 (per scan)
  packet loss           each RTU (= one bus) fails independently per scan with probability p; the control
                        centre keeps the LAST VALUE; every failed RTU adds one 0.2 s time-out to the scan
  delayed data          with probability p/2 an RTU answer belongs to the previous scan (one-scan-old value)
Profiles: good (p = 0.1 %) and degraded (p = 1 %). handling = hold (stale value enters the estimator, core
behaviour) or flag (stale channels carry a quality flag and get ~zero weight in the update).
The state moves by one Q step PER SCAN; scan length therefore only enters the timing stream.
Attacks (from onset): slow_poll (interval x (1+d)), jitter_injection (extra delay U(0, d T) per scan),
rtu_dos (loss probability raised), stealth_fdia (electrical only, v2 definition), stealth_plus_jitter.
"""
import os, sys, time
import numpy as np, pandas as pd
import xmon_ext as X, sequences as S, common_eval as C
from xmon_ext import CASES, SEEDS, W, MON

OUT = os.path.join(X.REPO, "results", "reviewer_response", "scada_timing")
RAW = os.path.join(OUT, "raw_npz"); os.makedirs(RAW, exist_ok=True)
EXP, N_CAL, N_BEN, N_ATT = 44, 40, 40, 3
T_SCAN, JIT_FRAC, LAT_MED, LAT_SIG, TIMEOUT = [2.0, 4.0, 10.0], 0.02, 0.15, 0.5, 0.2
PROFILES = {"good": 0.001, "degraded": 0.01}
SLOW, JINJ, DOS = [0.05, 0.10, 0.20, 0.40], [0.05, 0.10, 0.20, 0.40], [0.02, 0.05, 0.10, 0.20]
CELLS = [(c, t) for c in ("slow_poll", "jitter_injection", "rtu_dos", "stealth_fdia", "stealth_plus_jitter") for t in range(4)]
L = S.L


def electrical(net, rng, x0, b, onset, p, dos=None, fdia=None):
    """Measurements at the control centre, missing-channel mask (True = stale) and failures per scan."""
    Xs = S.benign_states(net, rng, x0, b)
    act = np.zeros((b, L), bool) if onset is None else np.arange(L)[None] - W >= np.asarray(onset)[:, None]
    if fdia is not None:
        c = rng.normal(size=(b, net.n)) * S.STEALTH_AMP[fdia]
        Xs = Xs + act[:, :, None] * c[:, None]
    Z = np.stack([net.h(Xs[i]) for i in range(b)]); Z += rng.normal(size=Z.shape) * net.sd
    pk = np.where(act, dos, p) if dos is not None else np.full((b, L), p)
    lost = rng.random((b, L, net.N)) < pk[:, :, None]
    late = (rng.random((b, L, net.N)) < pk[:, :, None] / 2) & ~lost
    lost[:, 0] = late[:, 0] = False
    R = Z.copy()
    for k in range(1, L):
        lo, la = np.tile(lost[:, k], 3), np.tile(late[:, k], 3)
        R[:, k] = np.where(lo, R[:, k - 1], np.where(la, Z[:, k - 1], Z[:, k]))
    return R, np.tile(lost | late, 3), lost.sum(2)


def arrival_intervals(rng, T, nfail, onset=None, slow=0.0, jinj=0.0):
    b = nfail.shape[0]
    act = np.zeros((b, L), bool) if onset is None else np.arange(L)[None] - W >= np.asarray(onset)[:, None]
    start = np.cumsum(np.where(act, T * (1 + slow), T), axis=1)
    t = start + rng.normal(size=(b, L)) * JIT_FRAC * T + LAT_MED * np.exp(LAT_SIG * rng.normal(size=(b, L))) + TIMEOUT * nfail
    t += act * rng.random((b, L)) * jinj * T
    return np.diff(t, axis=1, prepend=t[:, :1] - T)[:, W:]


def nis_both(net, Z, stale):
    size = 10 if net.N > 50 else 50
    hold = S.run_batches(net, Z)
    w = np.where(stale, 1e-8, 1.0)
    flag = np.concatenate([X.run_nis(net, Z[i:i + size], weight=w[i:i + size]) for i in range(0, len(Z), size)])
    return hold.astype(np.float32), flag.astype(np.float32)


def simulate(case, seed):
    net, x0, t0, d = X.Net(case), X.nominal_state(case), time.time(), {"m": 3 * X.Net(case).N}
    for pi, (prof, p) in enumerate(PROFILES.items()):
        for part, st, n in (("cal", 0, N_CAL), ("ben", 1, N_BEN)):
            r = X.rng_for(EXP, case, seed, 100 * pi + st)
            Z, stale, nf = electrical(net, r, x0, n, None, p)
            d[f"{prof}|{part}|hold"], d[f"{prof}|{part}|flag"] = nis_both(net, Z, stale)
            for T in T_SCAN:
                d[f"{prof}|{part}|iat{T:g}"] = arrival_intervals(r, T, nf).astype(np.float32)
        r = X.rng_for(EXP, case, seed, 100 * pi + 2)
        for cls, t in CELLS:
            o = X.pseudo_onset(N_ATT)
            Z, stale, nf = electrical(net, r, x0, N_ATT, o, p, DOS[t] if cls == "rtu_dos" else None, t if cls.startswith("stealth") else None)
            k = f"{prof}|{cls}{t}"
            d[k + "|hold"], d[k + "|flag"] = nis_both(net, Z, stale)
            for T in T_SCAN:
                d[k + f"|iat{T:g}"] = arrival_intervals(r, T, nf, o, SLOW[t] if cls == "slow_poll" else 0,
                                                        JINJ[t] if cls.endswith("jitter") or cls == "jitter_injection" else 0).astype(np.float32)
    np.savez_compressed(os.path.join(RAW, f"{case}_{seed}.npz"), **d)
    print("scada", case, seed, "%.0f s" % (time.time() - t0), flush=True)


GROUP = {"JIT": "timing_only", "NIS": "electrical_only", "CUSUM": "electrical_only", "EWMA": "electrical_only", "WINDOW": "electrical_only",
         "K2": "fused", "K1": "fused", "LEAKY": "fused", "SCOMP": "fused"}


def evaluate():
    rows, diag = [], []
    for case in CASES:
        raw = {s: dict(np.load(os.path.join(RAW, f"{case}_{s}.npz"))) for s in SEEDS if os.path.exists(os.path.join(RAW, f"{case}_{s}.npz"))}      # case118: fewer seeds, see README
        m = int(raw[SEEDS[0]]["m"])
        for prof in PROFILES:
            for hd in ("hold", "flag"):
                for T in T_SCAN:
                    g = lambda s, k: (raw[s][f"{prof}|{k}|{hd}"], raw[s][f"{prof}|{k}|iat{T:g}"])
                    F = C.Frozen(np.concatenate([g(s, "cal")[0] for s in raw]), np.concatenate([g(s, "cal")[1] for s in raw]), m)
                    ben = {s: g(s, "ben") for s in raw}
                    x = np.concatenate([b[0] for b in ben.values()]).astype(float); y = np.concatenate([b[1] for b in ben.values()]).astype(float)
                    diag.append(dict(case=case, profile=prof, stale_handling=hd, scan_interval_s=T, benign_nis_over_m=x.mean() / m,
                                     chi2_exceedance=(x > F.D.nis_thr).mean(), interval_mean_s=y.mean(), interval_sd_s=y.std(),
                                     interval_p01_s=np.percentile(y, 1), interval_p99_s=np.percentile(y, 99)))
                    cells = [dict(meta={"class": c, "tier": t}, data={s: g(s, f"{c}{t}") + (X.pseudo_onset(N_ATT),) for s in raw}) for c, t in CELLS]
                    rows += C.score(F, ben, cells, dict(case=case, profile=prof, stale_handling=hd, scan_interval_s=T))
    E = pd.DataFrame(rows); E["evidence_group"] = E.detector.map(GROUP)
    k = ["case", "profile", "stale_handling", "scan_interval_s", "class", "tier", "evidence_group", "detector", "threshold_rule"]
    E = E[k + [c for c in E.columns if c not in k]]
    E.to_csv(os.path.join(OUT, "detection_by_scada_condition.csv"), index=False, float_format="%.8g")
    C.summary(E, k).to_csv(os.path.join(OUT, "scada_timing_summary.csv"), index=False, float_format="%.8g")
    pd.DataFrame(diag).to_csv(os.path.join(OUT, "benign_timing_diagnostics.csv"), index=False, float_format="%.8g")
    print(len(E), "rows")


if __name__ == "__main__":
    {"simulate": lambda: simulate(sys.argv[2], int(sys.argv[3])), "evaluate": evaluate}[sys.argv[1]]()
