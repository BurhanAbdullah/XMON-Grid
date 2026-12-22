#!/usr/bin/env python3
"""Composite-weight sensitivity and component-contribution analysis.

Uses ONLY the committed reviewer-protocol-v2 raw outputs (no simulation is rerun).

Per run (case, seed), the composite score is rebuilt from the stored per-cycle arrays:
  S_NIS    = min(1, max(0, nis)  / (2 nis_thr))
  S_CUSUM  = min(1, max(0, g)    / (2 cusum_thr))
  S_JIT    = min(1, max(0, jbar) / (2 eta_mu)),  eta_mu = 2.0 (core default, not stored)
  S_comp   = clip(w1 S_NIS + w2 S_CUSUM + w3 S_JIT, 0, 1)
  theta_k  = alpha theta_{k-1} + S_comp,k   (theta reset to 0 at the start of each sequence)
  alarm    = theta_k > tau,  tau = mean + k * sd of theta over the BENIGN CALIBRATION sequences

Calibration components (g, jbar) are rebuilt from the stored cal_nis / cal_iat, using the
stored mu0, sd0, nis_thr, cusum_thr.

Verification before any analysis is accepted (see checks table): the rebuilt test-set s_comp,
theta and a_seq must equal the stored arrays, and the rebuilt calibration must reproduce the
stored seq_thr for the original configuration (w=(0.5,0.3,0.2), alpha=0.90, k=3).

Outputs:
  results/reviewer_response/weight_sensitivity/
  results/reviewer_response/component_contribution/
"""
import glob
import itertools
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
RAW = os.path.join(REPO, "results", "reviewer_protocol_v2", "raw_npz")
OUT_W = os.path.join(REPO, "results", "reviewer_response", "weight_sensitivity")
OUT_C = os.path.join(REPO, "results", "reviewer_response", "component_contribution")
os.makedirs(OUT_W, exist_ok=True)
os.makedirs(OUT_C, exist_ok=True)

N_SEQ, MON, N_BEN, N_CAL = 264, 200, 24, 24
JIT_ETA_MU = 2.0        # core CommunicationJitterDetector default eta_mu (used in S_JIT)
JIT_WINDOW = 20         # core CommunicationJitterDetector default W
CUSUM_MU0, CUSUM_KAPPA = 0.0, 0.5   # core CUSUMDetector defaults
ORIG_W = (0.50, 0.30, 0.20)
ORIG_ALPHA, ORIG_K = 0.90, 3.0
ALPHAS = [0.80, 0.85, 0.90, 0.95]
KS = [2.0, 3.0, 4.0]
MON_IDX = np.arange(MON)
CLS_NAME = {0: "benign", 1: "outage", 2: "stealth_fdia", 3: "ramp_bias",
            4: "voltage_scale", 5: "timing", 6: "benign_load"}
T_CRIT_DF4 = 2.776      # two-sided 95 % t quantile, df = 4 (five seeds)

# Simplex grid: all (w1,w2,w3) on a 0.1 grid with sum 1 (66 combinations)
SIMPLEX = [(a / 10, b / 10, (10 - a - b) / 10)
           for a in range(11) for b in range(11 - a)]
NAMED = {
    "original": ORIG_W,
    "equal": (1 / 3, 1 / 3, 1 / 3),
    "nis_dominant": (0.7, 0.2, 0.1),
    "cusum_dominant": (0.2, 0.7, 0.1),
    "timing_dominant": (0.1, 0.2, 0.7),
    "nis_only": (1.0, 0.0, 0.0),
    "cusum_only": (0.0, 1.0, 0.0),
    "timing_only": (0.0, 0.0, 1.0),
    "no_timing": (0.5, 0.5, 0.0),
}


def leaky(s, alpha):
    """Leaky accumulator over rows: theta_k = alpha theta_{k-1} + s_k, theta_0 = 0."""
    th = np.empty_like(s)
    t = np.zeros(s.shape[0])
    for k in range(s.shape[1]):
        t = alpha * t + s[:, k]
        th[:, k] = t
    return th


def wilson(k, n, z=1.959964):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, c - h), min(1.0, c + h))


def load_run(path):
    d = np.load(path)
    run = {k: d[k] for k in d.files}
    run["name"] = os.path.basename(path)[:-4]
    run["case"] = str(run["case"])
    run["seed"] = int(run["seed"])
    return run


def reshape_test(run):
    """(264, 200) views of every per-cycle array, verifying the sequence layout."""
    seq = run["seq"].reshape(N_SEQ, MON)
    assert np.array_equal(seq, np.repeat(np.arange(N_SEQ)[:, None], MON, 1)), "layout"
    out = {}
    for k in ["nis", "g", "jbar", "s_comp", "theta", "a_seq", "a_nis", "a_cusum",
              "a_jit", "d_k2", "d_k1", "mon", "cls", "tier", "onset"]:
        out[k] = run[k].reshape(N_SEQ, MON)
    return out


def s_components_test(T, run):
    s_nis = np.minimum(1.0, np.maximum(0.0, T["nis"]) / (2.0 * float(run["nis_thr"])))
    s_cus = np.minimum(1.0, np.maximum(0.0, T["g"]) / (2.0 * float(run["cusum_thr"])))
    s_jit = np.minimum(1.0, np.maximum(0.0, T["jbar"]) / (2.0 * JIT_ETA_MU))
    return s_nis, s_cus, s_jit


def s_components_cal(run):
    nis = run["cal_nis"].reshape(N_CAL, MON)
    iat = run["cal_iat"].reshape(N_CAL, MON)
    mu0, sd0 = float(run["mu0"]), float(run["sd0"])
    g = np.zeros_like(nis)
    gk = np.zeros(N_CAL)
    for k in range(MON):
        y = (nis[:, k] - mu0) / sd0
        gk = np.maximum(0.0, gk + y - CUSUM_MU0 - CUSUM_KAPPA)
        g[:, k] = gk
    mu_T = float(iat.ravel().mean())
    sig_T = float(iat.ravel().std()) + 1e-9
    J = np.abs(iat - mu_T) / sig_T
    jbar = np.zeros_like(J)
    for k in range(MON):
        lo = max(0, k - JIT_WINDOW + 1)
        jbar[:, k] = J[:, lo:k + 1].mean(axis=1)
    s_nis = np.minimum(1.0, np.maximum(0.0, nis) / (2.0 * float(run["nis_thr"])))
    s_cus = np.minimum(1.0, np.maximum(0.0, g) / (2.0 * float(run["cusum_thr"])))
    s_jit = np.minimum(1.0, np.maximum(0.0, jbar) / (2.0 * JIT_ETA_MU))
    return s_nis, s_cus, s_jit, mu0, sd0, mu_T, sig_T


def composite(w, s_nis, s_cus, s_jit):
    s = w[0] * s_nis + w[1] * s_cus + w[2] * s_jit
    return np.clip(s, 0.0, 1.0)


def threshold_from_cal(theta_cal, k):
    v = theta_cal.ravel()
    return float(v.mean() + k * v.std())


def sequence_outcomes(alarm, onset_vec):
    """Per-sequence: any alarm at cycle >= onset_vec, and first-alarm delay."""
    mask = MON_IDX[None, :] >= onset_vec[:, None]
    m = alarm & mask
    hit = m.any(axis=1)
    first = np.argmax(m, axis=1)
    delay = np.where(hit, first - onset_vec, np.nan)
    return hit, delay


def pseudo_onsets(n_ben):
    return np.array([(40, 60, 80)[i % 3] for i in range(n_ben)])


def cell_metrics(alarm, T, pseudo):
    """Metrics for every (class, tier) cell of one run, plus the benign reference.

    alarm: (264, 200) boolean alarms of one detector configuration.
    Returns a list of dict rows; benign rows carry class 'benign'.
    """
    ben = T["cls"][:, 0] == 0
    ben_idx = np.where(ben)[0]
    # benign reference: any alarm at cycle >= pseudo onset, benign sequences only
    b_hit, _ = sequence_outcomes(alarm[ben_idx], pseudo)
    ben_ref = float(b_hit.mean())
    # benign operating metrics over all monitored benign cycles
    fa_per_1000 = 1000.0 * float(alarm[ben_idx].mean())
    seq_fa_all = float(alarm[ben_idx].any(axis=1).mean())
    rows = [dict(cls="benign", tier=-1, n_seq=int(ben_idx.size), detect_prob=np.nan,
                 benign_ref=ben_ref, adj_detect_prob=np.nan, median_delay=np.nan,
                 cycle_recall=np.nan, fa_per_1000_cycles=fa_per_1000,
                 seq_fa_prob_post_pseudo=ben_ref, seq_fa_prob_all_cycles=seq_fa_all,
                 hits=int(b_hit.sum()))]
    for c in sorted(set(T["cls"].ravel().tolist()) - {0}):
        for t in sorted(set(T["tier"][T["cls"] == c].tolist())):
            idx = np.where((T["cls"][:, 0] == c) & (T["tier"][:, 0] == t))[0]
            onset = T["onset"][idx, 0]
            hit, delay = sequence_outcomes(alarm[idx], onset)
            p = float(hit.mean())
            adj = max(0.0, (p - ben_ref) / (1 - ben_ref)) if ben_ref < 1 else np.nan
            post = MON_IDX[None, :] >= onset[:, None]
            cyc = float((alarm[idx] & post).sum() / post.sum())
            rows.append(dict(cls=CLS_NAME[int(c)], tier=int(t), n_seq=int(idx.size),
                             detect_prob=p, benign_ref=ben_ref, adj_detect_prob=adj,
                             median_delay=float(np.nanmedian(delay)) if hit.any() else np.nan,
                             cycle_recall=cyc, fa_per_1000_cycles=np.nan,
                             seq_fa_prob_post_pseudo=np.nan, seq_fa_prob_all_cycles=np.nan,
                             hits=int(hit.sum())))
    return rows


def ewma_window_alarms(nis_test, nis_cal):
    """EWMA(0.2) and 10-cycle window sum on NIS, thresholds at the 99th percentile of calibration."""
    def ewma(x):
        out = np.empty_like(x)
        s = np.zeros(x.shape[0])
        for k in range(x.shape[1]):
            s = x[:, k] if k == 0 else 0.2 * x[:, k] + 0.8 * s
            out[:, k] = s
        return out

    def win(x):
        out = np.empty_like(x)
        for k in range(x.shape[1]):
            lo = max(0, k - 9)
            out[:, k] = x[:, lo:k + 1].sum(axis=1)
        return out
    thr_e = np.percentile(ewma(nis_cal), 99)
    thr_w = np.percentile(win(nis_cal), 99)
    return ewma(nis_test) > thr_e, win(nis_test) > thr_w


def verify_run(run, T, s_test, s_cal):
    """Hard checks: the rebuilt pipeline must reproduce the stored arrays."""
    s_nis, s_cus, s_jit = s_test
    s_orig = composite(ORIG_W, s_nis, s_cus, s_jit)
    theta_orig = leaky(s_orig, ORIG_ALPHA)
    checks = {}
    checks["s_comp_max_abs_diff"] = float(np.max(np.abs(s_orig - T["s_comp"])))
    checks["theta_max_abs_diff"] = float(np.max(np.abs(theta_orig - T["theta"])))
    checks["a_seq_mismatch"] = int(np.sum((theta_orig > float(run["seq_thr"])) != T["a_seq"].astype(bool)))
    sc = composite(ORIG_W, *s_cal)
    thr_rebuilt = threshold_from_cal(leaky(sc, ORIG_ALPHA), ORIG_K)
    checks["seq_thr_rebuilt"] = thr_rebuilt
    checks["seq_thr_stored"] = float(run["seq_thr"])
    checks["seq_thr_abs_diff"] = abs(thr_rebuilt - float(run["seq_thr"]))
    checks["cal_mu0_abs_diff"] = abs(float(run["cal_nis"].mean()) - float(run["mu0"]))
    return checks


def main():
    t0 = time.time()
    files = sorted(glob.glob(os.path.join(RAW, "case*_*.npz")))
    assert len(files) == 20, len(files)
    runs = []
    check_rows = []
    for f in files:
        run = load_run(f)
        T = reshape_test(run)
        s_test = s_components_test(T, run)
        s_cal = s_components_cal(run)[:3]
        ck = verify_run(run, T, s_test, s_cal)
        ck.update(run=run["name"], case=run["case"], seed=run["seed"])
        check_rows.append(ck)
        pseudo = pseudo_onsets(N_BEN)
        runs.append((run, T, s_test, s_cal, pseudo))
    checks = pd.DataFrame(check_rows)
    checks.to_csv(os.path.join(OUT_W, "composite_rebuild_checks.csv"), index=False)
    tol = 1e-12
    bad = checks[(checks.s_comp_max_abs_diff > tol) | (checks.theta_max_abs_diff > tol)
                 | (checks.a_seq_mismatch > 0) | (checks.seq_thr_abs_diff > tol)
                 | (checks.cal_mu0_abs_diff > 1e-9)]
    if len(bad):
        print(bad.to_string())
        raise SystemExit("rebuild checks failed; refusing to write analysis outputs")
    print("rebuild checks passed for", len(checks), "runs; max seq_thr diff",
          checks.seq_thr_abs_diff.max(), "max s_comp diff", checks.s_comp_max_abs_diff.max())

    # ------------------------------------------------------------------ weight x leaky grid
    grid_rows = []
    per_seq_rows = []
    named_cfgs = {}
    for name, w in NAMED.items():
        named_cfgs[name] = (round(w[0], 6), round(w[1], 6), round(w[2], 6), ORIG_ALPHA, ORIG_K)
    named_set = set(named_cfgs.values())
    for alpha in ALPHAS:
        for k in KS:
            if alpha != ORIG_ALPHA or k != ORIG_K:
                named_set.add((round(ORIG_W[0], 6), round(ORIG_W[1], 6), round(ORIG_W[2], 6), alpha, k))
    named_name = {v: n for n, v in named_cfgs.items()}
    t_grid = time.time()
    n_cfg = 0
    for (w1, w2, w3) in SIMPLEX:
        w = (w1, w2, w3)
        for alpha in ALPHAS:
            for k in KS:
                cfg_key = (round(w1, 6), round(w2, 6), round(w3, 6), alpha, k)
                n_cfg += 1
                for run, T, s_test, s_cal, pseudo in runs:
                    sc = composite(w, *s_cal)
                    thr = threshold_from_cal(leaky(sc, alpha), k)
                    th = leaky(composite(w, *s_test), alpha)
                    alarm = th > thr
                    rows = cell_metrics(alarm, T, pseudo)
                    for r in rows:
                        r.update(config_id=f"w{w1:.1f}-{w2:.1f}-{w3:.1f}_a{alpha:.2f}_k{k:g}",
                                 w_nis=w1, w_cusum=w2, w_jit=w3, alpha=alpha, k=k,
                                 tau_cal=thr, case=run["case"], seed=run["seed"],
                                 named=named_name.get(cfg_key, ""))
                        grid_rows.append(r)
                    if cfg_key in named_set:
                        ben_set = set(np.where(T["cls"][:, 0] == 0)[0].tolist())
                        for i in range(N_SEQ):
                            per_seq_rows.append(dict(
                                case=run["case"], seed=run["seed"],
                                config_id=f"w{w1:.1f}-{w2:.1f}-{w3:.1f}_a{alpha:.2f}_k{k:g}",
                                named=named_name.get(cfg_key, ""),
                                seq_id=i, cls=CLS_NAME[int(T["cls"][i, 0])],
                                tier=int(T["tier"][i, 0]), onset=int(T["onset"][i, 0]),
                                pseudo_onset=int(pseudo[i]) if i in ben_set else -1,
                                any_alarm_all_cycles=bool(alarm[i].any()),
                                any_alarm_post_onset=bool(
                                    (alarm[i] & (MON_IDX >= (pseudo[i] if T["cls"][i, 0] == 0 else T["onset"][i, 0]))).any()),
                                tau_cal=thr))
    print("grid configs", n_cfg, "elapsed %.1f s" % (time.time() - t_grid))
    grid = pd.DataFrame(grid_rows)
    grid.to_csv(os.path.join(OUT_W, "weight_grid_per_run.csv"), index=False)
    pd.DataFrame(per_seq_rows).to_csv(os.path.join(OUT_W, "per_sequence_named_configs.csv"), index=False)

    # summary over seeds (mean, sd, t-interval) and pooled Wilson interval for detection
    keys = ["config_id", "w_nis", "w_cusum", "w_jit", "alpha", "k", "named", "cls", "tier"]
    g_ = grid.groupby(keys, dropna=False)
    summ = g_.agg(n_runs=("seed", "count"),
                  n_seq_per_run=("n_seq", "first"),
                  detect_prob_mean=("detect_prob", "mean"),
                  detect_prob_sd=("detect_prob", "std"),
                  adj_mean=("adj_detect_prob", "mean"),
                  adj_sd=("adj_detect_prob", "std"),
                  cycle_recall_mean=("cycle_recall", "mean"),
                  median_delay_mean=("median_delay", "mean"),
                  benign_ref_mean=("benign_ref", "mean"),
                  fa_per_1000_mean=("fa_per_1000_cycles", "mean"),
                  fa_per_1000_sd=("fa_per_1000_cycles", "std"),
                  seq_fa_post_pseudo_mean=("seq_fa_prob_post_pseudo", "mean"),
                  seq_fa_all_mean=("seq_fa_prob_all_cycles", "mean"),
                  hits_total=("hits", "sum")).reset_index()
    summ["n_seq_pooled"] = summ["n_runs"] * summ["n_seq_per_run"]
    summ["adj_t95_halfwidth"] = T_CRIT_DF4 * summ["adj_sd"] / np.sqrt(summ["n_runs"])
    w_lo, w_hi = zip(*[wilson(h, n) if n > 0 else (np.nan, np.nan)
                       for h, n in zip(summ["hits_total"], summ["n_seq_pooled"])])
    summ["detect_wilson_lo"] = w_lo
    summ["detect_wilson_hi"] = w_hi
    summ.to_csv(os.path.join(OUT_W, "weight_grid_summary.csv"), index=False)

    # ------------------------------------------------------------ component contribution
    comp_rows = []
    for run, T, s_test, s_cal, pseudo in runs:
        s_nis_t, s_cus_t, s_jit_t = s_test
        s_nis_c, s_cus_c, s_jit_c = s_cal
        detectors = {
            "NIS_single_cycle": T["a_nis"].astype(bool),
            "CUSUM_single_cycle": T["a_cusum"].astype(bool),
            "JIT_single_cycle": T["a_jit"].astype(bool),
            "K1_quorum": T["d_k1"].astype(bool),
            "K2_quorum": T["d_k2"].astype(bool),
            "LEAKY_composite_original": T["a_seq"].astype(bool),
        }
        ew, wi = ewma_window_alarms(run["nis"].reshape(N_SEQ, MON),
                                    run["cal_nis"].reshape(N_CAL, MON))
        detectors["EWMA_NIS"] = ew
        detectors["WINDOW_NIS"] = wi
        for name, w in [("LEAKY_NIS_only", (1, 0, 0)), ("LEAKY_CUSUM_only", (0, 1, 0)),
                        ("LEAKY_JIT_only", (0, 0, 1)), ("LEAKY_no_timing", (0.5, 0.5, 0))]:
            sc = composite(w, *s_cal)
            thr = threshold_from_cal(leaky(sc, ORIG_ALPHA), ORIG_K)
            detectors[name] = leaky(composite(w, *s_test), ORIG_ALPHA) > thr
        for det, alarm in detectors.items():
            for r in cell_metrics(alarm, T, pseudo):
                r.update(detector=det, case=run["case"], seed=run["seed"])
                comp_rows.append(r)
    comp = pd.DataFrame(comp_rows)
    comp.to_csv(os.path.join(OUT_C, "component_metrics_per_run.csv"), index=False)
    ck = ["detector", "cls", "tier"]
    cs = comp.groupby(ck, dropna=False).agg(
        n_runs=("seed", "count"), detect_prob_mean=("detect_prob", "mean"),
        detect_prob_sd=("detect_prob", "std"), adj_mean=("adj_detect_prob", "mean"),
        adj_sd=("adj_detect_prob", "std"), benign_ref_mean=("benign_ref", "mean"),
        cycle_recall_mean=("cycle_recall", "mean"), median_delay_mean=("median_delay", "mean"),
        fa_per_1000_mean=("fa_per_1000_cycles", "mean"),
        seq_fa_post_pseudo_mean=("seq_fa_prob_post_pseudo", "mean"),
        hits_total=("hits", "sum")).reset_index()
    cs["n_seq_pooled"] = cs["n_runs"] * 10
    cs.loc[cs.cls == "benign", "n_seq_pooled"] = cs.loc[cs.cls == "benign", "n_runs"] * N_BEN
    cs.to_csv(os.path.join(OUT_C, "component_summary.csv"), index=False)

    # paired differences between configurations on the same sequences (adjusted detection)
    piv = comp.pivot_table(index=["case", "seed", "cls", "tier"], columns="detector",
                           values="adj_detect_prob").reset_index()
    pairs = [("LEAKY_NIS_only", "NIS_single_cycle"), ("LEAKY_CUSUM_only", "CUSUM_single_cycle"),
             ("LEAKY_JIT_only", "JIT_single_cycle"), ("LEAKY_composite_original", "K2_quorum"),
             ("LEAKY_composite_original", "LEAKY_no_timing"),
             ("CUSUM_single_cycle", "EWMA_NIS"), ("CUSUM_single_cycle", "WINDOW_NIS"),
             ("LEAKY_composite_original", "NIS_single_cycle")]
    prow = []
    for a, b in pairs:
        if a not in piv or b not in piv:
            continue
        d = (piv[a] - piv[b]).rename("diff")
        tmp = piv[["case", "seed", "cls", "tier"]].copy()
        tmp["diff"] = d
        for (cls, tier), g2 in tmp.groupby(["cls", "tier"]):
            vals = g2.groupby("seed")["diff"].mean()
            prow.append(dict(comparison=f"{a} minus {b}", cls=cls, tier=tier,
                             diff_mean=float(vals.mean()), diff_sd=float(vals.std()),
                             n_seeds=int(vals.size),
                             diff_t95_halfwidth=float(T_CRIT_DF4 * vals.std() / np.sqrt(vals.size))))
    pd.DataFrame(prow).to_csv(os.path.join(OUT_C, "paired_adjusted_differences.csv"), index=False)
    print("wrote outputs in %.1f s total" % (time.time() - t0))


if __name__ == "__main__":
    sys.exit(main())
