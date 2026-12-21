import subprocess, sys, tempfile, os, platform
import numpy as np
import scipy, sklearn
REPO = os.path.abspath(".")
out = os.path.join(tempfile.mkdtemp(), "case9_2026.npz")
subprocess.run([sys.executable, "results/reviewer_protocol_v2/scripts/run_v2.py", "case9", "2026", out, "10"], check=True)
fresh = np.load(out)
ref = np.load("results/reviewer_protocol_v2/raw_npz/case9_2026.npz")
print("platform", platform.platform(), "python", platform.python_version())
print("numpy", np.__version__, "scipy", scipy.__version__, "sklearn", sklearn.__version__)
for key in ref.files:
    a, b = fresh[key], ref[key]
    if a.dtype.kind != "f":
        print(f"{key}: discrete equal={np.array_equal(a, b)}")
        continue
    d = np.abs(a - b)
    nz = b != 0
    rel = np.max(d[nz] / np.abs(b[nz])) if nz.any() else 0.0
    print(f"{key}: n={a.size} n_diff={int(np.sum(a != b))} max_abs={np.max(d):.3e} max_rel={rel:.3e}")
print("--- BLAS/LAPACK")
np.show_config()
