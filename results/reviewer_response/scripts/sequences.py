#!/usr/bin/env python3
"""Vectorised sequence generators. Definitions of the v2 classes are those of run_v2.py."""
import numpy as np
import xmon_ext as X
from xmon_ext import W, MON

STEALTH_AMP = [0.0005, 0.001, 0.002, 0.004]
RAMP_SLOPE = [2e-5, 5e-5, 1e-4, 2e-4]
VSCALE = [0.005, 0.01, 0.02, 0.04]
TIMING_DELTA = [0.10, 0.20, 0.40, 0.80]
L = W + MON


def benign_states(net, rng, x0, b):
    """Random walk with the estimator's Q, started at the operating point x0."""
    q = np.sqrt(np.concatenate([np.full(net.N - 1, X.SD_TH_Q**2), np.full(net.N, X.SD_V_Q**2)]))
    return x0 + np.cumsum(rng.normal(size=(b, L, net.n)) * q, axis=1)


def timing(rng, b, onset=None, delta=0.0):
    mu, sd = np.full((b, L), X.MU_T), np.full((b, L), X.SD_T)
    if onset is not None:
        act = np.arange(L)[None] - W >= np.asarray(onset)[:, None]
        mu, sd = np.where(act, mu * (1 + delta), mu), np.where(act, sd * (1 + delta), sd)
    return np.maximum(1e-4, rng.normal(size=(b, L)) * sd + mu)


def generate(net, rng, cls, tier, onset, x0, outages=None):
    """Return Z (b, L, m) and inter-arrival times for the monitored cycles (b, MON)."""
    onset = np.asarray(onset); b = len(onset)
    Xs = benign_states(net, rng, x0, b)
    act = (np.arange(L)[None] - W >= onset[:, None]) if cls != "benign" else np.zeros((b, L), bool)
    if cls == "stealth_fdia":
        c = rng.normal(size=(b, net.n)) * STEALTH_AMP[tier]
        Xs = Xs + act[:, :, None] * c[:, None, :]
    if cls in ("voltage_scale", "benign_load"):
        Xs = Xs.copy(); Xs[:, :, net.N - 1:] *= 1.0 - VSCALE[tier] * act[:, :, None]
    onet = None
    if cls == "outage":
        x_post, ocd, ok, _ = outages[tier]
        if not ok:
            return None, None
        Xs = Xs + act[:, :, None] * (x_post - x0)
        onet = X.Net(net.case, ocd, net.rows if not net.all_rows else None, net.with_flows) \
            if not net.with_flows else None
        if net.with_flows:
            onet = outage_flow_net(net, ocd)
    Z = np.empty((b, L, net.m))
    for i in range(b):
        Z[i] = net.h(Xs[i])
        if onet is not None:
            Z[i, act[i]] = onet.h(Xs[i, act[i]])
    if cls == "ramp_bias":
        k = np.maximum(0, np.arange(L)[None] - W - onset[:, None] + 1)
        vch = (net.rows < net.N).astype(float)
        Z += RAMP_SLOPE[tier] * k[:, :, None] * vch
    Z += rng.normal(size=Z.shape) * net.sd
    T = timing(rng, b, onset if cls == "timing" else None, TIMING_DELTA[tier] if cls == "timing" else 0)
    return Z, T[:, W:]


class outage_flow_net:
    """h(x) after the outage with the row layout of the intact network (tripped branch reads 0)."""

    def __init__(self, net, ocd):
        full = {**ocd, "branch": np.asarray(ocd["branch"], float).copy()}
        off = np.asarray(net.cd["branch"], float)[:, 10] != 0
        lost = off & (full["branch"][:, 10] == 0)
        full["branch"][lost, 2:4] = 1e9; full["branch"][lost, 4] = 0.0; full["branch"][lost, 10] = 1
        self.n = X.Net(net.case, full, None if net.all_rows else net.rows, True)

    def h(self, x):
        return self.n.h(x)


def run_batches(net, Z, size=None):
    size = size or (10 if net.N > 50 else 50)
    return np.concatenate([X.run_nis(net, Z[i:i + size]) for i in range(0, len(Z), size)])
