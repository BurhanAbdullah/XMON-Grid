#!/usr/bin/env python3
"""Independently recompute v2_adjusted_detection.csv from raw_npz and check it.

Does not import analyze_v2.py. Definitions, per run and per (class, tier, detector) cell:
  detect_prob = mean over attack sequences of [any alarm at a cycle >= onset]
  benign_ref  = mean over the 24 benign sequences of [any alarm at a cycle >= pseudo-onset],
                pseudo-onset of benign sequence index i = (40, 60, 80)[i % 3]
  adj         = max(0, (detect_prob - benign_ref) / (1 - benign_ref)), NaN if benign_ref == 1
Only attack classes outage, stealth_fdia, ramp_bias, voltage_scale and timing are compared.
benign_load (control) rows in the CSV are excluded. Exit status is nonzero on any mismatch.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.abspath(os.path.join(HERE, "..", "raw_npz"))
CSV = os.path.abspath(os.path.join(HERE, "..", "tables", "v2_adjusted_detection.csv"))
CLS = {1: "outage", 2: "stealth_fdia", 3: "ramp_bias", 4: "voltage_scale", 5: "timing"}
ALPHA, WIN, N_BENIGN, TOL = 0.2, 10, 24, 1e-12


def ewma_row(x):
    out, s = np.empty_like(x), 0.0
    for k, v in enumerate(x):
        s = v if k == 0 else ALPHA * v + (1 - ALPHA) * s
        out[k] = s
    return out


def window_row(x):
    return np.array([x[max(0, k - WIN + 1):k + 1].sum() for k in range(len(x))])


def recompute_run(path):
    d = np.load(path)
    case, seed = str(d["case"]), int(d["seed"])
    seq, cls, tier, mon, onset = d["seq"], d["cls"], d["tier"], d["mon"], d["onset"]
    ids = np.unique(seq)
    idx = {i: np.where(seq == i)[0] for i in ids}
    assert len(ids) == 264 and all(np.array_equal(mon[idx[i]], np.arange(200)) for i in ids)

    cal = d["cal_nis"].reshape(N_BENIGN, 200)
    thr = {"EWMA": np.percentile(np.array([ewma_row(c) for c in cal]), 99),
           "WINDOW": np.percentile(np.array([window_row(c) for c in cal]), 99)}
    nis = d["nis"]
    alarms = {"NIS": d["a_nis"].astype(bool), "CUSUM": d["a_cusum"].astype(bool),
              "JIT": d["a_jit"].astype(bool), "K2": d["d_k2"].astype(bool),
              "K1": d["d_k1"].astype(bool), "LEAKY": d["a_seq"].astype(bool)}
    for name, fn in (("EWMA", ewma_row), ("WINDOW", window_row)):
        a = np.zeros(len(nis), dtype=bool)
        for i in ids:
            a[idx[i]] = fn(nis[idx[i]]) > thr[name]
        alarms[name] = a

    benign = sorted(i for i in ids if cls[idx[i][0]] == 0)
    assert len(benign) == N_BENIGN
    pseudo = {i: (40, 60, 80)[int(i) % 3] for i in benign}

    def any_after(det, i, o):
        ix = idx[i]
        return bool(np.any(alarms[det][ix][mon[ix] >= o]))

    out = []
    for det in alarms:
        ref = float(np.mean([any_after(det, i, pseudo[i]) for i in benign]))
        for c, name in CLS.items():
            for t in sorted({int(tier[idx[i][0]]) for i in ids if cls[idx[i][0]] == c}):
                seqs = [i for i in ids if cls[idx[i][0]] == c and tier[idx[i][0]] == t]
                p = float(np.mean([any_after(det, i, int(onset[idx[i][0]])) for i in seqs]))
                adj = max(0.0, (p - ref) / (1 - ref)) if ref < 1 else np.nan
                out.append(dict(case=case, seed=seed, cls=name, tier=t, detector=det,
                                detect_prob=p, benign_ref=ref, adj_detect_prob=adj))
    return out


def main():
    files = sorted(glob.glob(os.path.join(RAW, "case*_*.npz")))
    mine = pd.DataFrame([r for f in files for r in recompute_run(f)])
    csv = pd.read_csv(CSV)
    csv = csv[csv["cls"].isin(CLS.values())]
    key = ["case", "seed", "cls", "tier", "detector"]
    m = mine.merge(csv, on=key, suffixes=("_mine", "_csv"), how="outer", indicator=True)
    ok = m["_merge"].eq("both").all() and len(m) == len(mine) == len(csv)
    print(f"runs {len(files)}  recomputed rows {len(mine)}  csv attack rows {len(csv)}  "
          f"unmatched {int((m['_merge'] != 'both').sum())}")
    for col in ["detect_prob", "benign_ref", "adj_detect_prob"]:
        a, b = m[col + "_mine"].values, m[col + "_csv"].values
        nan_ok = np.array_equal(np.isnan(a), np.isnan(b))
        diff = float(np.nanmax(np.abs(a - b))) if np.any(~np.isnan(a)) else 0.0
        print(f"{col}: max abs diff {diff:.3e}  nan pattern equal {nan_ok}")
        ok = ok and nan_ok and diff <= TOL
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
