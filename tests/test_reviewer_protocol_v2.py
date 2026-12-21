"""Integrity, consistency and determinism checks for the reviewer-protocol v2 runs.

These tests read the committed raw outputs in
results/reviewer_protocol_v2/raw_npz and check them against the protocol
documented in results/reviewer_protocol_v2/README.md. They never rewrite
committed files. The determinism test regenerates one run into a temporary
directory and compares every array with the committed copy.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
V2 = REPO / "results" / "reviewer_protocol_v2"
RAW = V2 / "raw_npz"
RUNNER = V2 / "scripts" / "run_v2.py"

CASES = ["case9", "case14", "case30", "case118"]
SEEDS = [2026, 2027, 2028, 2029, 2030]
ALL_RUNS = [f"{c}_{s}" for c in CASES for s in SEEDS]

N_SEQ = 264          # 24 benign + 5 classes x 4 tiers x 10 + benign_load 4 x 10 (per protocol)
N_MON = 200          # monitored cycles per sequence
N_CAL = 24           # converged benign calibration sequences
ONSETS = {40, 60, 80}
N_CYCLES = N_SEQ * N_MON


def _load(name):
    return np.load(RAW / f"{name}.npz", allow_pickle=False)


@pytest.mark.parametrize("name", ALL_RUNS)
def test_raw_file_present_and_complete(name):
    d = _load(name)
    assert d["nis"].shape == (N_CYCLES,)
    assert len(np.unique(d["seq"])) == N_SEQ
    assert d["cal_nis"].shape == (N_CAL * N_MON,)
    assert int(d["W"]) == 50
    assert int(d["MON"]) == N_MON
    assert str(d["case"]) == name.split("_")[0]
    assert int(d["seed"]) == int(name.split("_")[1])


@pytest.mark.parametrize("name", ALL_RUNS)
def test_sequence_structure(name):
    d = _load(name)
    seq = d["seq"]
    mon = d["mon"]
    onset = d["onset"]
    for s in np.unique(seq):
        idx = np.where(seq == s)[0]
        assert idx.size == N_MON, f"sequence {s} has {idx.size} cycles"
        assert np.array_equal(mon[idx], np.arange(N_MON))
        assert len(np.unique(onset[idx])) == 1, f"onset varies inside sequence {s}"
        assert len(np.unique(d["cls"][idx])) == 1
        assert len(np.unique(d["tier"][idx])) == 1
        if d["cls"][idx][0] == 0:
            # benign sequences carry no onset and no severity tier
            assert int(onset[idx][0]) == -1
            assert int(d["tier"][idx][0]) == -1
        else:
            assert int(onset[idx][0]) in ONSETS
            assert int(d["tier"][idx][0]) in {0, 1, 2, 3}


@pytest.mark.parametrize("name", ALL_RUNS)
def test_vote_consistency(name):
    d = _load(name)
    votes3 = d["a_nis"] + d["a_cusum"] + d["a_jit"]
    assert np.array_equal(d["d_k2"], (votes3 >= 2).astype(d["d_k2"].dtype))
    assert np.array_equal(d["d_k1"], (votes3 >= 1).astype(d["d_k1"].dtype))
    for key in ("a_nis", "a_cusum", "a_jit", "d_k2", "d_k1"):
        assert set(np.unique(d[key])).issubset({0.0, 1.0}), key


@pytest.mark.parametrize("name", ALL_RUNS)
def test_benign_nis_is_matched_to_model(name):
    """Under the matched benign random walk the normalised NIS should be near 1."""
    d = _load(name)
    benign = d["cls"] == 0
    ratio = d["nis"][benign].mean() / int(d["m"])
    assert 0.95 <= ratio <= 1.05, f"benign NIS/m = {ratio:.4f}"


@pytest.mark.parametrize("name", ALL_RUNS)
def test_labels_mark_post_onset_attack_cycles(name):
    """label is 1 only for attack classes 1-5 at or after onset.

    Benign (class 0) and benign_load (class 6) are labelled 0 everywhere.
    """
    d = _load(name)
    cls, mon, onset, label = d["cls"], d["mon"], d["onset"], d["label"]
    attack_cls = (cls >= 1) & (cls <= 5)
    expected = (attack_cls & (mon >= onset)).astype(label.dtype)
    assert np.array_equal(label, expected)


@pytest.mark.parametrize("name", ALL_RUNS)
def test_no_nonfinite_values(name):
    d = _load(name)
    for key in ("nis", "g", "jbar", "s_comp", "theta", "cal_nis", "cal_iat"):
        assert np.all(np.isfinite(d[key])), key


def test_determinism_case9_seed2026_regenerated(tmp_path):
    """Regenerate case9 seed 2026 and compare every array with the committed file.

    Discrete arrays (labels, alarms, onsets, counts) must match exactly.
    Continuous arrays must match to a tight tolerance: bit-for-bit equality
    was observed on one development machine, but a hosted CI runner produced
    last-bit differences in the floating-point output, so exact equality is
    not portable across platforms.
    """
    out = tmp_path / "case9_2026.npz"
    subprocess.run(
        [sys.executable, str(RUNNER), "case9", "2026", str(out), "10"],
        check=True,
        cwd=tmp_path,
        timeout=600,
    )
    fresh = np.load(out, allow_pickle=False)
    committed = _load("case9_2026")
    assert set(fresh.files) == set(committed.files)
    for key in committed.files:
        a, b = fresh[key], committed[key]
        if a.dtype.kind == "f":
            assert np.allclose(a, b, rtol=1e-9, atol=1e-11, equal_nan=True), (
                f"{key}: max abs diff {np.nanmax(np.abs(a - b)):.3e}"
            )
        else:
            assert np.array_equal(a, b), key
