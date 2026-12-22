"""Tests for the composite-weight sensitivity analysis (reviewer-response evidence).

These tests use only committed raw outputs and committed CSVs; no simulation is rerun.
"""
import importlib.util
import os
import sys

import numpy as np
import pandas as pd
import pytest

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS = os.path.join(REPO, "results", "reviewer_response", "scripts")
WS = os.path.join(REPO, "results", "reviewer_response", "weight_sensitivity")


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(SCRIPTS, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def ca():
    return _load("composite_analysis")


def test_leaky_matches_explicit_recursion(ca):
    rng = np.random.default_rng(0)
    s = rng.random((5, 30))
    alpha = 0.9
    th = ca.leaky(s, alpha)
    for i in range(s.shape[0]):
        t = 0.0
        for k in range(s.shape[1]):
            t = alpha * t + s[i, k]
            assert th[i, k] == pytest.approx(t, abs=1e-14)


def test_composite_is_clipped_and_weighted(ca):
    s1 = np.array([0.2, 1.0, 0.0])
    s2 = np.array([0.1, 1.0, 0.0])
    s3 = np.array([0.0, 1.0, 0.0])
    out = ca.composite((0.5, 0.3, 0.2), s1, s2, s3)
    assert out[0] == pytest.approx(0.5 * 0.2 + 0.3 * 0.1)
    assert out[1] == pytest.approx(1.0)  # clipped at 1
    assert out[2] == 0.0


def test_threshold_is_mean_plus_k_sd(ca):
    v = np.arange(10, dtype=float)
    assert ca.threshold_from_cal(v, 3.0) == pytest.approx(v.mean() + 3.0 * v.std())


def test_sequence_outcomes_first_alarm_delay(ca):
    alarm = np.zeros((2, 200), dtype=bool)
    alarm[0, 46] = True
    alarm[1, 2] = True  # before onset: must not count
    hit, delay = ca.sequence_outcomes(alarm, np.array([40, 40]))
    assert hit.tolist() == [True, False]
    assert delay[0] == 6


def test_rebuild_checks_all_exact():
    checks = pd.read_csv(os.path.join(WS, "composite_rebuild_checks.csv"))
    assert len(checks) == 20
    assert checks.s_comp_max_abs_diff.max() == 0.0
    assert checks.theta_max_abs_diff.max() == 0.0
    assert int(checks.a_seq_mismatch.sum()) == 0
    assert checks.seq_thr_abs_diff.max() == 0.0


def test_grid_summary_has_20_runs_per_cell():
    summ = pd.read_csv(os.path.join(WS, "weight_grid_summary.csv"))
    assert (summ.n_runs == 20).all()
    assert summ.config_id.nunique() == 792


def test_independent_verifier_passes():
    vc = _load("verify_composite")
    assert vc.main() == 0
