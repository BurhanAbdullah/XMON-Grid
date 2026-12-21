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
    if a.size == 0:
        print(f"{key}: empty"); continue
    d = np.abs(a - b)
    nz = b != 0
    i_rel = np.argmax(np.where(nz, d / np.where(nz, np.abs(b), 1), 0))
    rel = d[i_rel] / abs(b[i_rel]) if nz[i_rel] else 0.0
    margin = np.max(d / (1e-11 + 1e-9 * np.abs(b)))
    print(f"{key}: n={a.size} n_diff={int(np.sum(a != b))} max_abs={np.max(d):.3e} max_rel={rel:.3e} at_rel_idx={i_rel} b={b[i_rel]:.6e} tol_margin={margin:.3e}")
print("--- BLAS/LAPACK")
import io, contextlib
buf=io.StringIO()
with contextlib.redirect_stdout(buf): np.show_config()
print("\n".join(l for l in buf.getvalue().splitlines() if "openblas" in l.lower() or "blas" in l.lower() or "lapack" in l.lower() or "version" in l.lower() or "cpu" in l.lower()))
import threadpoolctl
print(threadpoolctl.threadpool_info())
