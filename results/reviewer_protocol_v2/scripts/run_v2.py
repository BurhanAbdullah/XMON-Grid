#!/usr/bin/env python3
"""Reviewer-driven protocol (v2) for XMON-Grid.

Core detector code (repo core/, commit 3bf598b) is used unchanged.
Changes relative to the frozen protocol, all in this script:
  * benign states follow the random walk that the EKF assumes (noise Q),
    so the benign NIS is matched to the estimator model;
  * every sequence has a 50-cycle estimator warm-up (excluded from all
    metrics and calibration) instead of a flat start in the monitored window;
  * calibration uses converged benign sequences only;
  * the anomaly onset is a random cycle in {40, 60, 80} of a 200-cycle
    monitored window, so detection after convergence is the main endpoint;
  * each sequence has a single constant severity tier;
  * branch outages are re-solved with a power flow and given four tiers
    (partial line weakening, fraction f = 0.25 .. 1.0);
  * stealthy state-consistent FDIA: z = h(x + c) (no additive offset);
  * growing measurement bias on the voltage channels (ramp);
  * voltage-scale operating-point change, with a matched benign control
    (same change, label benign);
  * timing attack: inter-arrival mean and spread inflated, state untouched.

Usage: python3 run_v2.py CASE SEED OUT_NPZ [NSEQ]
"""
import sys, os, time
import numpy as np

REPO = os.environ.get("XMON_REPO") or os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
sys.path.insert(0, REPO)
os.chdir(REPO)
from core.xmon_model import XMONGridModel
from core.data_pipeline import _nominal_state, _select_outage_branch
from core.grid_topology import get_ieee_case_data, build_ybus, compute_h_x
from pypower.api import ppoption, runpf

case = sys.argv[1]
seed = int(sys.argv[2])
out = os.path.abspath(sys.argv[3])  # absolute before chdir
NSEQ = int(sys.argv[4]) if len(sys.argv) > 4 else 12

W = 50            # estimator warm-up (not scored)
MON = 200         # monitored cycles per sequence
ONSETS = [40, 60, 80]
NCAL = 24         # benign calibration sequences (converged)
NBEN = 24         # benign test sequences
CLASSES = ["outage", "stealth_fdia", "ramp_bias", "voltage_scale", "timing"]
CLS_ID = {"benign": 0, "outage": 1, "stealth_fdia": 2, "ramp_bias": 3,
          "voltage_scale": 4, "timing": 5, "benign_load": 6}
OUT_FRAC = [0.25, 0.50, 0.75, 1.00]
STEALTH_AMP = [0.0005, 0.001, 0.002, 0.004]    # rad (angles) and p.u. (voltages)
RAMP_SLOPE = [2e-5, 5e-5, 1e-4, 2e-4]           # p.u. per cycle on V channels
VSCALE = [0.005, 0.01, 0.02, 0.04]
TIMING_DELTA = [0.10, 0.20, 0.40, 0.80]
MU_T, SD_T = 0.004, 0.0005

model = XMONGridModel(case_name=case)
est = model.estimator
N = est.N
DIM = est.state_dim
MDIM = est.meas_dim
x0 = _nominal_state(case)
cd = get_ieee_case_data(case)
Lq = np.sqrt(np.diag(est.Q))
Lr = np.sqrt(np.diag(est.R))
_, G, B = build_ybus(cd)
case_id = {"case9": 0, "case14": 1, "case30": 2, "case118": 3}[case]

# ---- outage variants: partial weakening of one non-islanding branch, re-solved
from pypower.api import ppoption as _pp
ppopt = _pp(VERBOSE=0, OUT_ALL=0)
oidx, ofrom, oto = _select_outage_branch(cd)
OUTAGE = []   # per tier: (x_post, G_t, B_t, success)
for f in OUT_FRAC:
    br = np.asarray(cd["branch"], float).copy()
    if f >= 1.0:
        br[oidx, 10] = 0.0
    else:
        br[oidx, 2] /= (1.0 - f)
        br[oidx, 3] /= (1.0 - f)
    mpc = {"version": "2", "baseMVA": cd["baseMVA"], "bus": np.asarray(cd["bus"], float),
           "gen": np.asarray(cd["gen"], float), "gencost": np.asarray(cd["gencost"], float),
           "branch": br}
    res, ok = runpf(mpc, ppopt)
    if not ok:
        OUTAGE.append((None, None, None, False))
        continue
    bus = np.asarray(res["bus"], float)
    x_post = np.concatenate([np.deg2rad(bus[:, 8])[1:], bus[:, 7]])
    ocase = {**cd, "branch": br}
    _, Gt, Bt = build_ybus(ocase)
    OUTAGE.append((x_post, Gt, Bt, True))


def gen_sequence(rng, cls, tier, onset):
    """Return (Z, DT, labels) for W+MON cycles. cls is a key of CLS_ID."""
    L = W + MON
    Z = np.empty((L, MDIM))
    DT = np.empty(L)
    lab = np.zeros(MON, dtype=int)
    x = x0.copy()
    if cls == "outage":
        x_post, Gt, Bt, ok = OUTAGE[tier]
        if not ok:
            return None
    if cls == "stealth_fdia":
        c = np.concatenate([rng.normal(0, 1, N - 1) * STEALTH_AMP[tier],
                            rng.normal(0, 1, N) * STEALTH_AMP[tier]])
    d = VSCALE[tier]
    s = RAMP_SLOPE[tier]
    td = TIMING_DELTA[tier]
    for k in range(L):
        x = x + rng.normal(0, 1, DIM) * Lq
        mon = k - W
        active = cls not in ("benign", "benign_load") and mon >= onset
        mu, sd = MU_T, SD_T
        xk, Gu, Bu = x, G, B
        bias = np.zeros(MDIM)
        if mon >= 0:
            lab[mon] = int(active and cls not in ("benign_load",))
        if active:
            if cls == "outage":
                xk, Gu, Bu = x - x0 + x_post, Gt, Bt
            elif cls == "stealth_fdia":
                xk = x + c
            elif cls == "ramp_bias":
                bias[:N] = s * (mon - onset + 1)
            elif cls == "voltage_scale":
                xk = x.copy(); xk[N - 1:] *= (1.0 - d)
            elif cls == "benign_load":
                xk = x.copy(); xk[N - 1:] *= (1.0 - d)
            elif cls == "timing":
                mu, sd = MU_T * (1 + td), SD_T * (1 + td)
        if cls == "benign_load" and mon >= onset:
            xk = x.copy(); xk[N - 1:] *= (1.0 - d)
        Z[k] = compute_h_x(xk, Gu, Bu) + bias + rng.normal(0, 1, MDIM) * Lr
        DT[k] = max(1e-4, rng.normal(mu, sd))
    return Z, DT, lab


def run_model(Z, DT, onset_flag=None):
    """Run the core detector pipeline with the frozen-model thresholds."""
    model.reset()
    for k in range(W):
        est.step(Z[k])
    rows = []
    for j in range(MON):
        r = model.step(Z[W + j], DT[W + j])
        rows.append((r["nis"], r["a_nis"], r["cusum_g"], r["a_cusum"],
                     r["jitter_bar"], r["a_jitter"], r["s_comp"], r["theta_seq"],
                     r["a_seq"], r["d_k2"], r["d_k1"]))
    return np.array(rows, dtype=float)


t0 = time.perf_counter()
ss = np.random.SeedSequence([seed, case_id])
rngs = [np.random.RandomState(int(q.generate_state(1)[0])) for q in ss.spawn(4)]
rng_cal, rng_ben, rng_att, rng_ctl = rngs

# ---- calibration on converged benign sequences (warm-up discarded)
cal_seq = []
for i in range(NCAL):
    Z, DT, _ = gen_sequence(rng_cal, "benign", 0, ONSETS[0])
    cal_seq.append((Z, DT))
cal_nis, cal_iat = [], []
for Z, DT in cal_seq:
    est.reset()
    for k in range(W):
        est.step(Z[k])
    for j in range(MON):
        cal_nis.append(est.step(Z[W + j])["nis"])
        cal_iat.append(DT[W + j])
model.cusum_detector.calibrate(np.array(cal_nis))
model.jitter_detector.calibrate(np.array(cal_iat))
mu0, sd0 = model.cusum_detector.baseline_mean, model.cusum_detector.baseline_std
s_all, th_all = [], []
for Z, DT in cal_seq:
    rows = run_model(Z, DT)
    s_all.append(rows[:, 6]); th_all.append(rows[:, 7])
s_all = np.concatenate(s_all); th_all = np.concatenate(th_all)
tau_comp = float(np.percentile(s_all, 99.0))
seq_thr = float(th_all.mean() + 3.0 * th_all.std())
model.tau_comp = tau_comp
model.sequential_accumulator.threshold = seq_thr
model.reset()

# ---- test sequences
cols = {k: [] for k in ["nis", "a_nis", "g", "a_cusum", "jbar", "a_jit", "s_comp",
                        "theta", "a_seq", "d_k2", "d_k1", "label", "seq", "cls", "tier",
                        "mon", "onset"]}
seq_id = 0


def add_seq(rows, lab, cls_name, tier, onset):
    global seq_id
    n = rows.shape[0]
    cols["nis"].append(rows[:, 0]); cols["a_nis"].append(rows[:, 1])
    cols["g"].append(rows[:, 2]); cols["a_cusum"].append(rows[:, 3])
    cols["jbar"].append(rows[:, 4]); cols["a_jit"].append(rows[:, 5])
    cols["s_comp"].append(rows[:, 6]); cols["theta"].append(rows[:, 7])
    cols["a_seq"].append(rows[:, 8]); cols["d_k2"].append(rows[:, 9])
    cols["d_k1"].append(rows[:, 10])
    cols["label"].append(lab)
    cols["seq"].append(np.full(n, seq_id))
    cols["cls"].append(np.full(n, CLS_ID[cls_name]))
    cols["tier"].append(np.full(n, tier))
    cols["mon"].append(np.arange(n))
    cols["onset"].append(np.full(n, onset))
    seq_id += 1


for i in range(NBEN):
    Z, DT, lab = gen_sequence(rng_ben, "benign", 0, ONSETS[0])
    add_seq(run_model(Z, DT), lab, "benign", -1, -1)

skipped = []
for cls in CLASSES:
    for tier in range(4):
        for j in range(NSEQ):
            onset = ONSETS[j % 3]
            res = gen_sequence(rng_att, cls, tier, onset)
            if res is None:
                skipped.append((cls, tier)); continue
            Z, DT, lab = res
            add_seq(run_model(Z, DT), lab, cls, tier, onset)

for tier in range(4):
    for j in range(NSEQ):
        onset = ONSETS[j % 3]
        Z, DT, lab = gen_sequence(rng_ctl, "benign_load", tier, onset)
        add_seq(run_model(Z, DT), lab, "benign_load", tier, onset)

arr = {k: np.concatenate(v) for k, v in cols.items()}
np.savez_compressed(out, **arr,
                    cal_nis=np.array(cal_nis), cal_iat=np.array(cal_iat),
                    mu0=mu0, sd0=sd0, tau_comp=tau_comp, seq_thr=seq_thr,
                    nis_thr=float(model.nis_detector.threshold),
                    cusum_thr=float(model.cusum_detector.threshold),
                    m=MDIM, case=case, seed=seed, W=W, MON=MON,
                    outage_branch=np.array([ofrom, oto]),
                    outage_ok=np.array([o[3] for o in OUTAGE]),
                    skipped=np.array(skipped, dtype=object) if skipped else np.array([]))
print(case, seed, "sequences", seq_id, "elapsed %.1f s" % (time.perf_counter() - t0),
      "tau_comp %.4f seq_thr %.4f" % (tau_comp, seq_thr), "skipped", skipped, flush=True)
