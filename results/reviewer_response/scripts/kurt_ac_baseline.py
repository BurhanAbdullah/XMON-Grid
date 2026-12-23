#!/usr/bin/env python3
"""Generalised CUSUM of Kurt, Yilmaz and Wang (IEEE TIFS 14(2), 2019, Algorithm 1), ADAPTED to the AC model and run on the SAME
sequences as the main matched comparison (R2-1). Not a faithful reproduction. Adaptations: (i) both Kalman filters are extended filters with
the analytical AC Jacobian and the Q and R of this study; (ii) one scan per cycle (lambda = 1) instead of five samples per interval; (iii) meters are
whitened by their standard deviation, and the bounds of the paper are kept as ratios to the meter noise: gamma = 0.022 / 0.01 = 2.2 standard
deviations, added variance >= 1e-2 / 1e-4 = 100 noise variances. Nothing was tuned on attack data.
The sequences are regenerated from the recorded random streams; the NIS of the no-attack filter is compared with the committed file.
Thresholds: 5 % per benign calibration sequence, same rule as every other detector. The 118-bus case is not run (run time of two filters).
Usage: kurt_ac_baseline.py run CASE SEED | table"""
import os, sys, time, glob
import numpy as np, pandas as pd
import matched_fpr as M, sequences as S, xmon_ext as X
from xmon_ext import W, MON
OUT = os.path.join(X.REPO, "results", "reviewer_response", "kurt_ac_baseline"); RAW = os.path.join(OUT, "raw_npz"); os.makedirs(RAW, exist_ok=True)
GAM, VAR = 2.2, 1.0 + 100.0


def hypotheses(e):
    """Whitened residual e (b, m): minimum cost over {none, FDI, jamming, both}, estimated injection and total variance."""
    a = np.where(np.abs(e) >= GAM, e, np.where(e >= 0, GAM, -GAM)); z, za = e**2, (e - a)**2
    v, va = np.maximum(z, VAR), np.maximum(za, VAR)
    u = np.stack([z, za, np.log(v) + z / v, np.log(va) + za / va]); k = u.argmin(0)
    return u.min(0), np.where((k == 1) | (k == 3), a, 0.0), np.where(k == 2, v, np.where(k == 3, va, 1.0))


def run(net, Z):
    f0, f1 = X.BatchEKF(net), X.BatchEKF(net); b = len(Z); f0.start(b); f1.start(b); r0 = f0.rinv
    G, N = np.empty((b, MON)), np.empty((b, MON)); g = np.zeros(b)
    for k in range(S.L):
        f0.predict(); nis = f0.update(Z[:, k])
        if k < W:
            if k == W - 1:
                f1.x, f1.P = f0.x.copy(), f0.P.copy()
            continue
        hx = net.h(f1.x); u, a, v = hypotheses((Z[:, k] - hx) / net.sd)
        f1.rinv = r0 / v; f1.predict(); f1.update(Z[:, k] - a * net.sd)
        e0 = (Z[:, k] - net.h(f0.x)) / net.sd
        g = np.maximum(0.0, g + 0.5 * ((e0**2).sum(1) - u.sum(1))); z = g == 0
        f1.x[z], f1.P[z] = f0.x[z], f0.P[z]
        G[:, k - W], N[:, k - W] = g, nis
    return G, N


def batches(net, Z):
    size = 50 if net.N < 20 else 25
    p = [run(net, Z[i:i + size]) for i in range(0, len(Z), size)]
    return np.concatenate([q[0] for q in p]), np.concatenate([q[1] for q in p])


def benign(net, rng, x0, n, step=50):
    out = []
    for i in range(0, n, step):
        Z, _ = S.generate(net, rng, "benign", 0, X.pseudo_onset(min(step, n - i)), x0); out.append(batches(net, Z))
    return np.concatenate([o[0] for o in out]), np.concatenate([o[1] for o in out])


def simulate(case, seed):
    net, x0, t = X.Net(case), X.nominal_state(case), time.time()
    gc, nc = benign(net, X.rng_for(M.EXP, case, seed, 0), x0, M.N_CAL); gb, nb = benign(net, X.rng_for(M.EXP, case, seed, 2), x0, M.N_BEN)
    outs, _ = X.outage_variants(net.cd); ra, rc = X.rng_for(M.EXP, case, seed, 3), X.rng_for(M.EXP, case, seed, 4); ga, na = [], []
    for cls in M.CLASSES:
        for tier in range(4):
            Z, _ = S.generate(net, rc if cls == "benign_load" else ra, cls, tier, X.pseudo_onset(M.N_ATT), x0, outs); q = batches(net, Z); ga.append(q[0]); na.append(q[1])
    ga, na = np.concatenate(ga), np.concatenate(na); c, e = M.load(case, seed, "cal"), M.load(case, seed, "eval")
    dev = max(np.abs(a / b - 1).max() for a, b in ((nc, c["cal_nis"]), (nb, e["ben_nis"]), (na, e["att_nis"])))
    assert dev < 1e-5, dev
    np.savez_compressed(os.path.join(RAW, f"{case}_{seed}.npz"), cal=gc.astype("f4"), ben=gb.astype("f4"), att=ga.astype("f4"), nis_max_rel_diff=dev)
    print(case, seed, f"{time.time() - t:.0f} s", dev, flush=True)


def table():
    rows = []
    for p in sorted(glob.glob(RAW + "/*.npz")):
        case, seed = os.path.basename(p)[:-4].split("_"); d = np.load(p); e = M.load(case, int(seed), "eval"); on = X.pseudo_onset(len(d["cal"]))
        th = X.seq_threshold(d["cal"].astype(float), on, 0.05); fa = X.eval_alarm(d["ben"] > th, X.pseudo_onset(len(d["ben"])))[0]; det, dl, _, _ = X.eval_alarm(d["att"] > th, e["att_onset"])
        for ci, cn in enumerate(e["classes"]):
            for t in range(4):
                m = (e["att_cls"] == ci) & (e["att_tier"] == t); q = det[m]
                rows.append((case, int(seed), str(cn), t, th, int(m.sum()), int(q.sum()), np.median(dl[m][q]) if q.any() else np.nan, len(fa), int(fa.sum()), np.median(d["cal"][:, -1]), float(d["nis_max_rel_diff"])))
    pd.DataFrame(rows, columns=["case", "seed", "class", "tier", "threshold", "n_sequences", "n_detected", "median_delay_cycles", "n_benign_sequences", "n_false_alarms", "benign_median_final_g", "nis_max_rel_diff"]).to_csv(os.path.join(OUT, "kurt_ac_detection.csv"), index=False, float_format="%.8g")


if __name__ == "__main__":
    simulate(sys.argv[2], int(sys.argv[3])) if sys.argv[1] == "run" else table()
