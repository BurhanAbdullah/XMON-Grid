#!/usr/bin/env python3
"""Shared library for the reviewer-response experiments (matched FPR, measurement sets,
operating points, SCADA timing, coordinated attacks).

The detectors and the estimator are those of core/ (unchanged). This module only adds:
  * a batched information-form implementation of the SAME EKF recursion, so that the
    118-bus runs are affordable. For a diagonal R,
        Lambda = P_pred^-1 + H' R^-1 H,  P_post = Lambda^-1,  d = P_post H' R^-1 r,
        NIS    = (r - H d)' R^-1 (r - H d) + d' P_pred^-1 d  (= r' S^-1 r),
    which is algebraically identical to the Joseph-form update in core/xmon_model.py.
    tests/test_reviewer_response_experiments.py checks it against core/ and against the
    committed reviewer-protocol-v2 raw files;
  * branch-flow measurements and arbitrary measurement subsets with analytical Jacobians;
  * vectorised versions of the core detector recursions (also tested against v2 files).
"""
import os, sys, json, hashlib
import numpy as np
from scipy.linalg import lapack
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.environ.get("XMON_REPO") or os.path.abspath(os.path.join(HERE, "..", "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)
from core.grid_topology import get_ieee_case_data, build_ybus          # noqa: E402
from core.data_pipeline import _select_outage_branch                   # noqa: E402
from pypower.api import ppoption, runpf                                # noqa: E402

CASES = ["case9", "case14", "case30", "case118"]
CASE_ID = {c: i for i, c in enumerate(CASES)}
SEEDS = [2026, 2027, 2028, 2029, 2030]
W, MON, ONSETS = 50, 200, (40, 60, 80)
SD_V, SD_PQ, SD_TH_Q, SD_V_Q = 0.002, 0.005, 0.001, 0.002     # core estimator settings
MU_T, SD_T = 0.004, 0.0005                                    # v2 timing model
KAPPA, TAU_CUSUM, ETA_S, ETA_M, JW = 0.5, 5.0, 3.5, 2.0, 20   # core defaults
WTS, ALPHA_TH = (0.50, 0.30, 0.20), 0.90
EWMA_L, WIN = 0.2, 10


def rng_for(exp_id, case, seed, stream):
    """Independent generator per (experiment, case, seed, stream) via SeedSequence entropy."""
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence(
        [int(exp_id), CASE_ID[case], int(seed), int(stream)])))


# ------------------------------------------------------------------ network model
class Net:
    """Measurement model z = [V, P, Q] (order of core) + [Pf, Qf] from-end branch flows."""

    def __init__(self, case, case_data=None, rows=None, with_flows=False):
        self.case = case
        self.cd = case_data if case_data is not None else get_ieee_case_data(case)
        self.N = N = self.cd["num_buses"]
        self.n = 2 * N - 1
        _, self.G, self.B = build_ybus(self.cd)
        br = np.asarray(self.cd["branch"], float)
        on = br[:, 10] != 0
        self.f, self.t = br[on, 0].astype(int) - 1, br[on, 1].astype(int) - 1
        y = 1.0 / (br[on, 2] + 1j * br[on, 3])
        tap = np.where(br[on, 8] == 0, 1.0, br[on, 8]) * np.exp(1j * np.deg2rad(br[on, 9]))
        yff = (y + 0.5j * br[on, 4]) / (tap * np.conj(tap))
        yft = -y / np.conj(tap)
        self.gff, self.bff, self.gft, self.bft = yff.real, yff.imag, yft.real, yft.imag
        self.L = len(self.f)
        self.with_flows = with_flows
        full = 3 * N + (2 * self.L if with_flows else 0)
        self.rows = np.arange(full) if rows is None else np.asarray(rows, int)
        sd = np.concatenate([np.full(N, SD_V), np.full(full - N, SD_PQ)])
        self.sd = sd[self.rows]
        self.m = len(self.rows)
        self.all_rows = self.m == full

    def split(self, X):
        th = np.zeros((X.shape[0], self.N))
        th[:, 1:] = X[:, :self.N - 1]
        return th, X[:, self.N - 1:]

    def h(self, X):
        th, v = self.split(X)
        d = th[:, :, None] - th[:, None, :]
        c, s = np.cos(d), np.sin(d)
        P = v * np.einsum("bij,bj->bi", self.G * c + self.B * s, v)
        Q = v * np.einsum("bij,bj->bi", self.G * s - self.B * c, v)
        out = [v, P, Q]
        if self.with_flows:
            vf, vt = v[:, self.f], v[:, self.t]
            df = th[:, self.f] - th[:, self.t]
            cf, sf = np.cos(df), np.sin(df)
            out += [vf**2 * self.gff + vf * vt * (self.gft * cf + self.bft * sf),
                    -vf**2 * self.bff + vf * vt * (self.gft * sf - self.bft * cf)]
        z = np.concatenate(out, axis=1)
        return z if self.all_rows else z[:, self.rows]

    def hH(self, X):
        """h(x) and the analytical Jacobian for a batch of states."""
        b, N = X.shape[0], self.N
        th, v = self.split(X)
        d = th[:, :, None] - th[:, None, :]
        c, s = np.cos(d), np.sin(d)
        pt, qt = self.G * c + self.B * s, self.G * s - self.B * c
        Pv, Qv = np.einsum("bij,bj->bi", pt, v), np.einsum("bij,bj->bi", qt, v)
        P, Q = v * Pv, v * Qv
        i = np.arange(N)
        vv = v[:, :, None] * v[:, None, :]
        hpt, hqt = vv * qt, -vv * pt
        hpt[:, i, i] = 0.0; hqt[:, i, i] = 0.0
        hpt[:, i, i] = -hpt.sum(2); hqt[:, i, i] = -hqt.sum(2)
        hpv, hqv = v[:, :, None] * pt, v[:, :, None] * qt
        hpv[:, i, i] = Pv + v * np.diag(self.G)
        hqv[:, i, i] = Qv - v * np.diag(self.B)
        nr = 3 * N + (2 * self.L if self.with_flows else 0)
        H = np.zeros((b, nr, self.n))
        H[:, i, N - 1 + i] = 1.0
        H[:, N:2 * N, :N - 1], H[:, N:2 * N, N - 1:] = hpt[:, :, 1:], hpv
        H[:, 2 * N:3 * N, :N - 1], H[:, 2 * N:3 * N, N - 1:] = hqt[:, :, 1:], hqv
        zs = [v, P, Q]
        if self.with_flows:
            f, t, l = self.f, self.t, np.arange(self.L)
            vf, vt = v[:, f], v[:, t]
            df = th[:, f] - th[:, t]
            cf, sf = np.cos(df), np.sin(df)
            a, e = self.gft * cf + self.bft * sf, self.gft * sf - self.bft * cf
            zs += [vf**2 * self.gff + vf * vt * a, -vf**2 * self.bff + vf * vt * e]
            full = np.zeros((b, 2 * self.L, 2 * N))          # [theta_1..N, V_1..N]
            r1, r2 = l, self.L + l
            full[:, r1, f] += -vf * vt * e;  full[:, r1, t] += vf * vt * e
            full[:, r1, N + f] += 2 * vf * self.gff + vt * a;  full[:, r1, N + t] += vf * a
            full[:, r2, f] += vf * vt * a;   full[:, r2, t] += -vf * vt * a
            full[:, r2, N + f] += -2 * vf * self.bff + vt * e; full[:, r2, N + t] += vf * e
            H[:, 3 * N:, :] = full[:, :, 1:]
        z = np.concatenate(zs, axis=1)
        if self.all_rows:
            return z, H
        return z[:, self.rows], H[:, self.rows, :]


_LOW = {}


def _inv_spd(A):
    if A.shape[-1] < 80:
        M = np.linalg.inv(A)
        return 0.5 * (M + np.swapaxes(M, 1, 2))
    out = np.empty_like(A)
    for k in range(A.shape[0]):
        c, info = lapack.dpotrf(A[k].T, lower=1, overwrite_a=0)
        if info:
            raise np.linalg.LinAlgError("not positive definite")
        inv, info = lapack.dpotri(c, lower=1, overwrite_c=1)
        out[k] = np.where(_LOW.setdefault(A.shape[-1], np.tri(A.shape[-1], k=-1, dtype=bool)), inv, inv.T)
    return out


def _gram(H, rinv):
    A = H * np.sqrt(np.atleast_2d(rinv))[:, :, None]
    return np.matmul(np.swapaxes(A, 1, 2), A)


class BatchEKF:
    """Same recursion as core PowerSystemStateEstimator, for a batch of sequences."""

    def __init__(self, net):
        self.net = net
        N = net.N
        self.q = np.concatenate([np.full(N - 1, SD_TH_Q**2), np.full(N, SD_V_Q**2)])
        self.rinv = 1.0 / net.sd**2

    def start(self, b):
        self.x = np.zeros((b, self.net.n)); self.x[:, self.net.N - 1:] = 1.0
        self.P = np.repeat(np.eye(self.net.n)[None] * 1e-3, b, 0)

    def predict(self):
        i = np.arange(self.net.n)
        Pp = self.P; Pp[:, i, i] += self.q
        self.Pi = _inv_spd(Pp)
        self.hx, self.H = self.net.hH(self.x)
        self.P = _inv_spd(self.Pi + _gram(self.H, self.rinv))

    def nis_of(self, Z):
        """NIS of candidate measurements at the current prediction (no state change)."""
        r = Z - self.hx
        d = np.einsum("bij,bj->bi", self.P, np.einsum("bji,bj->bi", self.H, r * self.rinv))
        e = r - np.einsum("bij,bj->bi", self.H, d)
        J = np.einsum("bi,bi->b", e * self.rinv, e)
        return J + np.einsum("bi,bij,bj->b", d, self.Pi, d), d, e, J

    def update(self, Z):
        nis, d, e, J = self.nis_of(Z)
        self.x = self.x + d
        self.post_e = e
        return nis


def wls_J(net, x0, Z, rinv, it=3):
    """Weighted residual of a static WLS estimate started at x0 (classical bad-data test)."""
    x = x0.copy()
    for _ in range(it):
        hx, H = net.hH(x)
        b = np.einsum("bji,bj->bi", H, (Z - hx) * rinv)
        x = x + np.linalg.solve(_gram(H, rinv), b[:, :, None])[:, :, 0]
    e = Z - net.h(x)
    return np.einsum("bi,bi->b", e * rinv, e)


def run_nis(net, Z, attacker=None, want_wls=False, weight=None):
    """Z: (b, W+MON, m). Returns NIS over the monitored cycles, optional extras."""
    ekf = BatchEKF(net)
    b, L = Z.shape[:2]
    ekf.start(b)
    nis = np.empty((b, L)); wls = np.full((b, L), np.nan)
    for k in range(L):
        if weight is not None:                 # weight 1 = normal channel, ~0 = flagged as missing
            ekf.rinv = weight[:, k] / net.sd**2
        ekf.predict()
        zk = Z[:, k]
        if attacker is not None:
            zk = attacker(k, ekf, zk)
        nis[:, k] = ekf.update(zk)
        if want_wls and k >= W and k % want_wls == 0:
            wls[:, k] = wls_J(net, ekf.x, zk, ekf.rinv)
    return (nis[:, W:], wls[:, W:]) if want_wls else nis[:, W:]


# ------------------------------------------------------------------ detectors (vectorised core)
def cusum(nis, mu0, sd0, kappa=KAPPA):
    y = (nis - mu0) / sd0
    g = np.zeros_like(y); s = np.zeros(y.shape[0])
    for k in range(y.shape[1]):
        s = np.maximum(0.0, s + y[:, k] - 0.0 - kappa); g[:, k] = s
    return g


def jitter(iat, mu, sd):
    """Returns (J_k, Jbar_k)."""
    J = np.abs(iat - mu) / sd
    c = np.cumsum(np.pad(J, ((0, 0), (1, 0))), axis=1)
    k = np.arange(J.shape[1]); lo = np.maximum(0, k - JW + 1)
    return J, (c[:, k + 1] - c[:, lo]) / (k + 1 - lo)


def leaky(s):
    th = np.empty_like(s); t = np.zeros(s.shape[0])
    for k in range(s.shape[1]):
        t = ALPHA_TH * t + s[:, k]; th[:, k] = t
    return th


def ewma(nis):
    e = np.empty_like(nis); e[:, 0] = nis[:, 0]
    for k in range(1, nis.shape[1]):
        e[:, k] = EWMA_L * nis[:, k] + (1 - EWMA_L) * e[:, k - 1]
    return e


def window(nis):
    c = np.cumsum(np.pad(nis, ((0, 0), (1, 0))), axis=1)
    k = np.arange(nis.shape[1]); lo = np.maximum(0, k - WIN + 1)
    return c[:, k + 1] - c[:, lo]


class Detectors:
    """Statistics of every detector, standardised on benign calibration data only.

    Continuous statistics: NIS, CUSUM g, EWMA, WINDOW, SCOMP, LEAKY, JIT.
    JIT is min(J/eta_sigma, Jbar/eta_mu): the core rule is exactly JIT > 1.
    K2 / K1 are the second largest / largest of the calibration-quantile levels of
    (NIS, CUSUM, JIT); thresholding them equals a 2-of-3 / 1-of-3 vote whose three
    component thresholds sit at one common benign quantile.
    """
    STATS = ["NIS", "CUSUM", "EWMA", "WINDOW", "SCOMP", "LEAKY", "JIT", "K2", "K1"]

    def __init__(self, cal_nis, cal_iat, m):
        self.m = m
        self.mu0, self.sd0 = float(cal_nis.mean()), float(cal_nis.std()) + 1e-9
        self.muT, self.sdT = float(cal_iat.mean()), float(cal_iat.std()) + 1e-9
        self.nis_thr = float(chi2.ppf(0.99, m))
        s = self._base(cal_nis, cal_iat)
        self.ref = {k: np.sort(s[k].ravel()) for k in ("NIS", "CUSUM", "JIT")}
        self.fixed = {"NIS": self.nis_thr, "CUSUM": TAU_CUSUM, "JIT": 1.0,
                      "LEAKY": float(s["LEAKY"].mean() + 3 * s["LEAKY"].std()),
                      "SCOMP": float(np.percentile(s["SCOMP"], 99)),
                      "EWMA": float(np.percentile(s["EWMA"], 99)),
                      "WINDOW": float(np.percentile(s["WINDOW"], 99))}

    def _base(self, nis, iat):
        g = cusum(nis, self.mu0, self.sd0)
        J, Jb = jitter(iat, self.muT, self.sdT)
        sc = (WTS[0] * np.minimum(1, nis / (2 * self.nis_thr))
              + WTS[1] * np.minimum(1, g / (2 * TAU_CUSUM))
              + WTS[2] * np.minimum(1, Jb / (2 * ETA_M)))
        sc = np.clip(sc, 0, 1)
        return {"NIS": nis, "CUSUM": g, "EWMA": ewma(nis), "WINDOW": window(nis),
                "SCOMP": sc, "LEAKY": leaky(sc), "JIT": np.minimum(J / ETA_S, Jb / ETA_M)}

    def _level(self, name, x):
        r = self.ref[name]
        return np.searchsorted(r, x, side="left") / len(r)

    def stats(self, nis, iat):
        s = self._base(nis, iat)
        u = np.sort(np.stack([self._level(k, s[k]) for k in ("NIS", "CUSUM", "JIT")]), axis=0)
        s["K2"], s["K1"] = u[1], u[2]
        return s

    def fixed_alarms(self, s):
        a = {k: s[k] > self.fixed[k] for k in self.fixed}
        v = a["NIS"].astype(int) + a["CUSUM"] + a["JIT"]
        a["K2"], a["K1"] = v >= 2, v >= 1
        return a


def pseudo_onset(n):
    return np.array([ONSETS[i % 3] for i in range(n)])


def post_mask(onset):
    return np.arange(MON)[None, :] >= np.asarray(onset)[:, None]


def seq_max(stat, onset):
    return np.where(post_mask(onset), stat, -np.inf).max(1)


def cycle_threshold(cal, f):
    """Smallest calibration value whose exceedance fraction is <= f (alarm is strict >)."""
    x = np.sort(cal.ravel()); n = len(x)
    return float(x[min(n - 1, int(np.ceil(n * (1 - f))) - 1)])


def seq_threshold(cal, onset, f):
    x = np.sort(seq_max(cal, onset)); n = len(x)
    return float(x[min(n - 1, int(np.ceil(n * (1 - f))) - 1)])


def wilson(k, n, z=1.959964):
    if n == 0:
        return np.nan, np.nan
    p = k / n; den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


def eval_alarm(alarm, onset):
    """Sequence-level outcome: detected?, delay, post-onset cycle recall."""
    pm = post_mask(onset); a = alarm & pm
    det = a.any(1)
    first = np.where(det, a.argmax(1) - np.asarray(onset), -1)
    return det, first, a.sum(1), pm.sum(1)


def sha256(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ------------------------------------------------------------------ operating points / outages
PPOPT = ppoption(VERBOSE=0, OUT_ALL=0, ENFORCE_Q_LIMS=0)


def solve_pf(cd, bus=None, gen=None, branch=None, qlim=False):
    """AC power flow. qlim=True switches non-slack PV buses to PQ at a violated reactive limit and
    re-solves (at most 15 rounds). PYPOWER's own ENFORCE_Q_LIMS raises IndexError with the pinned
    NumPy, so the switching is done here."""
    bus = np.array(cd["bus"] if bus is None else bus, float)
    gen = np.array(cd["gen"] if gen is None else gen, float)
    switched = set()
    for _ in range(15):
        b1, g1 = bus.copy(), gen.copy()
        for i, q in switched:                       # fixed-Q generator -> negative load on a PQ bus
            k = int(np.where(b1[:, 0] == g1[i, 0])[0][0])
            b1[k, 1] = 1; b1[k, 2] -= g1[i, 1]; b1[k, 3] -= q; g1[i, 7] = 0
        mpc = {"version": "2", "baseMVA": cd["baseMVA"], "bus": b1, "gen": g1,
               "gencost": np.array(cd["gencost"], float),
               "branch": np.array(cd["branch"] if branch is None else branch, float)}
        try:
            res, ok = runpf(mpc, PPOPT)
        except Exception as exc:
            return None, False, None, type(exc).__name__
        if not ok or not np.isfinite(res["bus"][:, 7]).all():
            return None, False, None, "power flow did not converge"
        if not qlim:
            break
        slack = b1[b1[:, 1] == 3, 0][0]
        new = [(i, r[3] if r[2] > r[3] + 1e-4 else r[4]) for i, r in enumerate(res["gen"])
               if r[7] > 0 and r[0] != slack and (r[2] > r[3] + 1e-4 or r[2] < r[4] - 1e-4)]
        if not new:
            break
        switched |= set(new)
    else:
        return None, False, None, "reactive-limit switching did not settle"
    b = np.asarray(res["bus"], float)
    res["n_switched"] = len(switched)
    x = np.concatenate([np.deg2rad(b[1:, 8] - b[0, 8]), b[:, 7]])
    return x, True, res, ""


def nominal_state(case):
    """Solved published case with angles referenced to bus 1.

    core.data_pipeline._nominal_state drops the bus-1 angle WITHOUT subtracting it. That is harmless when
    bus 1 is the slack bus (cases 9, 14, 30) but wrong for case118 (slack bus 69, bus-1 angle 10.97 deg):
    the core/v2 case118 state is not a power-flow solution (bus-1 injection -5.74 instead of -0.51 p.u.).
    core/ and the v2 files are left unchanged; every reviewer-response experiment uses this function.
    """
    x, ok, _, why = solve_pf(get_ieee_case_data(case))
    if not ok:
        raise RuntimeError(why)
    return x


OUT_FRAC = [0.25, 0.50, 0.75, 1.00]


def outage_variants(cd, bus=None, gen=None):
    """v2 outage definition: weaken one non-islanding branch, re-solve the AC power flow."""
    idx, a, b = _select_outage_branch(cd)
    out = []
    for f in OUT_FRAC:
        br = np.asarray(cd["branch"], float).copy()
        if f >= 1.0:
            br[idx, 10] = 0.0
        else:
            br[idx, 2] /= (1 - f); br[idx, 3] /= (1 - f)
        x, ok, _, why = solve_pf(cd, bus, gen, br)
        out.append((x, {**cd, "branch": br}, ok, why))
    return out, (a, b)
