"""Regression tests for the bus-1 reference-angle repair (core.data_pipeline._nominal_state)."""
import importlib, os, sys
import numpy as np, pytest
from pypower.api import ppoption, runpf

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..")); sys.path.insert(0, ROOT)
from core.data_pipeline import _nominal_state  # noqa: E402
from core.grid_topology import build_ybus, compute_h_x, get_ieee_case_data  # noqa: E402

CASES = ["case9", "case14", "case30", "case118"]


def solve(case):
    mpc = getattr(importlib.import_module("pypower." + case), case)()
    mpc["gen"] = mpc["gen"].astype(float)      # case9 ships an integer gen table, which truncates the solved outputs
    res, ok = runpf(mpc, ppoption(VERBOSE=0, OUT_ALL=0)); assert ok
    b, g, base = res["bus"], res["gen"], res["baseMVA"]; p, q = -b[:, 2] / base, -b[:, 3] / base
    for r in g[g[:, 7] > 0]:
        p[int(r[0]) - 1] += r[1] / base; q[int(r[0]) - 1] += r[2] / base
    return np.deg2rad(b[:, 8]), b[:, 7], p, q


@pytest.mark.parametrize("case", CASES)
def test_state_reproduces_voltage_and_angle_differences(case):
    va, vm, _, _ = solve(case); x = _nominal_state(case); n = len(vm)
    th = np.concatenate([[0.0], x[:n - 1]])
    assert np.allclose(th, va - va[0], atol=1e-12) and np.allclose(x[n - 1:], vm, atol=1e-12)


@pytest.mark.parametrize("case", CASES)
def test_injections_equal_the_solved_schedule(case):
    _, vm, p, q = solve(case); n = len(vm); _, G, B = build_ybus(get_ieee_case_data(case)); h = compute_h_x(_nominal_state(case), G, B)
    assert abs(h[n:2 * n] - p).max() < 1e-6 and abs(h[2 * n:] - q).max() < 1e-6


@pytest.mark.parametrize("case", CASES)
def test_complex_power_balance(case):
    """Injection from h(x) equals V conj(Y V) with the solved complex voltages (angle shift invariant)."""
    va, vm, _, _ = solve(case); n = len(vm); Y, G, B = build_ybus(get_ieee_case_data(case)); V = vm * np.exp(1j * va); S = V * np.conj(Y @ V)
    h = compute_h_x(_nominal_state(case), G, B); assert abs(h[n:2 * n] + 1j * h[2 * n:] - S).max() < 1e-10


def test_historical_defect_is_reproduced_and_limited_to_case118():
    for case in CASES:
        va, vm, p, _ = solve(case); n = len(vm); _, G, B = build_ybus(get_ieee_case_data(case))
        err = abs(compute_h_x(np.concatenate([va[1:], vm]), G, B)[n:2 * n] - p)
        if case == "case118":
            assert err.max() == pytest.approx(5.2277, abs=1e-3) and err.argmax() == 0
        else:
            assert err.max() < 1e-6
