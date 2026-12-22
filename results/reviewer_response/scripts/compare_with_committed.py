#!/usr/bin/env python3
"""Compare rebuilt CSV files with the committed versions (numbers to 1e-6, text exactly)."""
import io, os, subprocess, sys
import numpy as np, pandas as pd
RR = "results/reviewer_response"; bad = 0; n = 0
for d in ("matched_fpr", "measurement_sets", "coordinated_attacks", "scada_timing", "operating_points"):
    for f in sorted(os.listdir(os.path.join(RR, d))):
        if not f.endswith(".csv"):
            continue
        p = f"{RR}/{d}/{f}"; old = subprocess.run(["git", "show", "HEAD:" + p], capture_output=True)
        a, b = pd.read_csv(io.BytesIO(old.stdout)), pd.read_csv(p); ok = list(a.columns) == list(b.columns) and len(a) == len(b); n += 1
        for c in a.columns if ok else []:
            ok &= bool(np.allclose(a[c], b[c], rtol=1e-6, atol=1e-9, equal_nan=True)) if a[c].dtype.kind in "fi" else a[c].fillna("").astype(str).equals(b[c].fillna("").astype(str))
        bad += not ok; print("ok " if ok else "DIFF", p)
print(n, "files,", bad, "different"); sys.exit(bool(bad))
