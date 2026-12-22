#!/usr/bin/env python3
"""Independent verifier for the composite-weight sensitivity grid.

Deliberately shares NO code with composite_analysis.py. It uses explicit per-sequence
Python loops (no vectorised leaky recursion), reads only the committed raw npz files
and the committed CSV outputs, and checks:

  1. For every run and every checked configuration, the per-(class, tier) detect_prob,
     benign_ref and adj_detect_prob recomputed here equal the rows in
     weight_grid_per_run.csv (tolerance 1e-12).
  2. Only the original weights are checked, with the STORED calibration threshold
     seq_thr (alpha = 0.90, k = 3). Other grid cells are not verified here.
  3. Mean over runs of detect_prob and adj_detect_prob equals weight_grid_summary.csv.

Exit code 0 on pass, 1 on any mismatch.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

REPO = os.environ.get("XMON_REPO") or os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
RAW = os.path.join(REPO, "results", "reviewer_protocol_v2", "raw_npz")
OUT = os.path.join(REPO, "results", "reviewer_response", "weight_sensitivity")

N_SEQ, MON = 264, 200
N_BEN = 24
ETA_MU = 2.0          # core default, not stored in the raw files
ALPHA_CHECK = 0.90    # only alpha/k pair whose threshold is stored in raw files
TOL = 1e-12
PSEUDO = (40, 60, 80)
CLS_NAME = {0: "benign", 1: "outage", 2: "stealth_fdia", 3: "ramp_bias",
            4: "voltage_scale", 5: "timing", 6: "benign_load"}

# configurations to verify: (w_nis, w_cusum, w_jit).
# Only the ORIGINAL weights are checked: the stored seq_thr in each raw file is the
# calibration threshold for those weights. Other weight vectors need their own
# calibration threshold, which is rebuilt only in composite_analysis.py.
CHECK_WEIGHTS = {
    "original": (0.5, 0.3, 0.2),
}


def leaky_alarms(score_seq, alpha, tau):
    """score_seq: list of per-cycle scores for ONE sequence. Returns boolean list."""
    out = []
    theta = 0.0
    for s in score_seq:
        theta = alpha * theta + s
        out.append(theta > tau)
    return out


def verify_run(path):
    z = np.load(path)
    nis = z["nis"].reshape(N_SEQ, MON)
    g = z["g"].reshape(N_SEQ, MON)
    jbar = z["jbar"].reshape(N_SEQ, MON)
    cls = z["cls"].reshape(N_SEQ, MON)[:, 0]
    onset = z["onset"].reshape(N_SEQ, MON)[:, 0]
    tier = z["tier"].reshape(N_SEQ, MON)[:, 0]
    nis_thr = float(z["nis_thr"])
    cusum_thr = float(z["cusum_thr"])
    seq_thr = float(z["seq_thr"])
    stored_a_seq = z["a_seq"].reshape(N_SEQ, MON).astype(bool)
    case, seed = str(z["case"]), int(z["seed"])

    ben_seqs = [i for i in range(N_SEQ) if cls[i] == 0]
    assert len(ben_seqs) == N_BEN, len(ben_seqs)
    pseudo = {i: PSEUDO[j % 3] for j, i in enumerate(ben_seqs)}

    # component scores, explicit loops
    s_nis = [[min(1.0, max(0.0, nis[i, k]) / (2 * nis_thr)) for k in range(MON)] for i in range(N_SEQ)]
    s_cus = [[min(1.0, max(0.0, g[i, k]) / (2 * cusum_thr)) for k in range(MON)] for i in range(N_SEQ)]
    s_jit = [[min(1.0, max(0.0, jbar[i, k]) / (2 * ETA_MU)) for k in range(MON)] for i in range(N_SEQ)]

    results = {}
    for name, (w1, w2, w3) in CHECK_WEIGHTS.items():
        alarm = []
        for i in range(N_SEQ):
            sc = []
            for k in range(MON):
                s = w1 * s_nis[i][k] + w2 * s_cus[i][k] + w3 * s_jit[i][k]
                sc.append(min(1.0, max(0.0, s)))
            alarm.append(leaky_alarms(sc, ALPHA_CHECK, seq_thr))
        # per-(class, tier) metrics with explicit loops
        ben_hit = 0
        for i in ben_seqs:
            p = pseudo[i]
            if any(alarm[i][k] for k in range(p, MON)):
                ben_hit += 1
        ben_ref = ben_hit / len(ben_seqs)
        rows = {("benign", -1): dict(detect_prob=np.nan, benign_ref=ben_ref, adj=np.nan)}
        cells = sorted({(int(cls[i]), int(tier[i])) for i in range(N_SEQ) if cls[i] != 0})
        for c, t in cells:
            idx = [i for i in range(N_SEQ) if cls[i] == c and tier[i] == t]
            hit = 0
            for i in idx:
                o = int(onset[i])
                if any(alarm[i][k] for k in range(o, MON)):
                    hit += 1
            p = hit / len(idx)
            adj = max(0.0, (p - ben_ref) / (1 - ben_ref)) if ben_ref < 1 else np.nan
            rows[(CLS_NAME[c], t)] = dict(detect_prob=p, benign_ref=ben_ref, adj=adj)
        # stored sequence-level alarm cross-check (only meaningful for the original weights)
        a_seq_match = None
        if name == "original":
            mine = np.array(alarm, dtype=bool)
            a_seq_match = int((mine != stored_a_seq).sum())
        results[name] = (rows, a_seq_match, case, seed)
    return results


def main():
    files = sorted(glob.glob(os.path.join(RAW, "case*_*.npz")))
    assert len(files) == 20, len(files)
    per_run = pd.read_csv(os.path.join(OUT, "weight_grid_per_run.csv"), low_memory=False)
    summ = pd.read_csv(os.path.join(OUT, "weight_grid_summary.csv"))

    failures = []
    recomputed = []
    for f in files:
        res = verify_run(f)
        for name, (rows, a_seq_mismatch, case, seed) in res.items():
            w1, w2, w3 = CHECK_WEIGHTS[name]
            sel = per_run[(np.isclose(per_run.w_nis, w1)) & (np.isclose(per_run.w_cusum, w2))
                          & (np.isclose(per_run.w_jit, w3)) & (np.isclose(per_run.alpha, ALPHA_CHECK))
                          & (np.isclose(per_run.k, 3.0)) & (per_run.case == case) & (per_run.seed == seed)]
            for (cls_name, t), v in rows.items():
                r = sel[(sel.cls == cls_name) & (sel.tier == t)]
                if len(r) != 1:
                    failures.append(f"missing row {name} {case} {seed} {cls_name} {t}")
                    continue
                r = r.iloc[0]
                for mine, col in (("detect_prob", "detect_prob"), ("benign_ref", "benign_ref"),
                                  ("adj", "adj_detect_prob")):
                    a, b = v[mine], r[col]
                    if np.isnan(a) and (pd.isna(b)):
                        continue
                    if abs(a - b) > TOL:
                        failures.append(f"{name} {case} {seed} {cls_name} {t} {col}: "
                                        f"verifier={a!r} csv={b!r}")
                recomputed.append(dict(config=name, case=case, seed=seed, cls=cls_name, tier=t,
                                       detect_prob=v["detect_prob"], benign_ref=v["benign_ref"],
                                       adj=v["adj"]))
            if a_seq_mismatch is not None and a_seq_mismatch != 0:
                failures.append(f"a_seq mismatch {case} {seed}: {a_seq_mismatch}")

    # mean over the 20 runs vs weight_grid_summary.csv
    rec = pd.DataFrame(recomputed)
    for name, (w1, w2, w3) in CHECK_WEIGHTS.items():
        sub = rec[rec.config == name].groupby(["cls", "tier"]).agg(
            dp=("detect_prob", "mean"), adj=("adj", "mean")).reset_index()
        for _, r in sub.iterrows():
            s = summ[(np.isclose(summ.w_nis, w1)) & (np.isclose(summ.w_cusum, w2))
                     & (np.isclose(summ.w_jit, w3)) & (np.isclose(summ.alpha, ALPHA_CHECK))
                     & (np.isclose(summ.k, 3.0)) & (summ.cls == r.cls) & (summ.tier == r.tier)]
            if len(s) != 1:
                failures.append(f"summary row missing {name} {r.cls} {r.tier}")
                continue
            s = s.iloc[0]
            if not np.isnan(r.dp) and abs(r.dp - s.detect_prob_mean) > 1e-12:
                failures.append(f"summary detect mean {name} {r.cls} {r.tier}: {r.dp} vs {s.detect_prob_mean}")
            if not np.isnan(r.adj) and abs(r.adj - s.adj_mean) > 1e-12:
                failures.append(f"summary adj mean {name} {r.cls} {r.tier}: {r.adj} vs {s.adj_mean}")

    n_rows = len(recomputed)
    print(f"verified {n_rows} per-run cell rows across {len(files)} runs x {len(CHECK_WEIGHTS)} configs")
    if failures:
        print("FAIL:", len(failures))
        for f_ in failures[:50]:
            print("  ", f_)
        return 1
    print("PASS: all recomputed cells match weight_grid_per_run.csv and weight_grid_summary.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
