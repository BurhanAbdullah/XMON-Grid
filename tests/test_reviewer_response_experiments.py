"""Tests for the matched-FPR, measurement-set, operating-point, SCADA and attack experiments."""
import glob, hashlib, os, subprocess, sys
import numpy as np, pandas as pd, pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RR = os.path.join(ROOT, "results", "reviewer_response"); SCR = os.path.join(RR, "scripts")
sys.path[:0] = [ROOT, SCR]
import xmon_ext as X, sequences as S, attacks, matched_fpr, measurement_sets, operating_points, kurt_baseline  # noqa: E402
from core.xmon_model import PowerSystemStateEstimator, XMONGridModel  # noqa: E402

V2 = os.path.join(ROOT, "results", "reviewer_protocol_v2", "raw_npz")
CASES, SEEDS = X.CASES, X.SEEDS


@pytest.mark.parametrize("case,cycles", [("case9", 60), ("case14", 60), ("case30", 30), ("case118", 4)])
def test_fast_filter_equals_core(case, cycles):
    net, est = X.Net(case), PowerSystemStateEstimator(case); r = np.random.default_rng(3)
    x = X.nominal_state(case) + np.cumsum(r.normal(size=(cycles, net.n)) * 0.0015, axis=0)
    Z = net.h(x) + r.normal(size=(cycles, net.m)) * net.sd
    f = X.BatchEKF(net); f.start(1)
    for k in range(cycles):
        f.predict(); a = f.update(Z[k:k + 1])[0]; b = est.step(Z[k])
        assert a == pytest.approx(b["nis"], rel=1e-8)
    assert np.allclose(f.x[0], est.x_hat, atol=1e-9)


@pytest.mark.parametrize("run", ["case9_2026", "case30_2028", "case118_2030"])
def test_detector_recursions_equal_committed_v2(run):
    d = np.load(os.path.join(V2, run + ".npz"))
    D = X.Detectors(d["cal_nis"].reshape(24, 200), d["cal_iat"].reshape(24, 200), int(d["m"]))
    assert D.fixed["LEAKY"] == pytest.approx(float(d["seq_thr"]), rel=1e-12) and D.fixed["SCOMP"] == pytest.approx(float(d["tau_comp"]), rel=1e-12)
    # v2 test arrays were produced by core/; inter-arrival times are not stored, so timing parts use jbar
    g = X.cusum(d["nis"].reshape(264, 200), float(d["mu0"]), float(d["sd0"]))
    assert np.allclose(g, d["g"].reshape(264, 200), rtol=1e-10, atol=1e-10)


def test_jitter_and_votes_equal_core():
    m = XMONGridModel("case9"); r = np.random.default_rng(1); cal = r.normal(27, 7, (24, 200)); ct = r.normal(4e-3, 5e-4, (24, 200))
    D = X.Detectors(cal, ct, 27); m.cusum_detector.calibrate(cal); m.jitter_detector.calibrate(ct)
    nis, iat = r.normal(33, 9, (1, 200)), r.normal(4.6e-3, 1.4e-3, (1, 200)); al = D.fixed_alarms(D.stats(nis, iat))
    for k in range(200):
        a, b, c = m.nis_detector.update(nis[0, k])[0], m.cusum_detector.update(nis[0, k])[0], m.jitter_detector.update(iat[0, k])[0]
        assert (al["NIS"][0, k], al["CUSUM"][0, k], al["JIT"][0, k]) == (a, b, c) and al["K2"][0, k] == (a + b + c >= 2)


@pytest.mark.parametrize("case", CASES)
def test_branch_flow_jacobian(case):
    net = X.Net(case, with_flows=True); x = X.nominal_state(case)
    H = net.hH(x[None])[1][0]; F = measurement_sets.fd_jacobian(net, x)
    assert np.abs(H - F).max() < 1e-6


def test_random_streams_are_separate():
    seen = set()
    for exp in (41, 42, 43, 44, 45):
        for case in CASES:
            for seed in SEEDS:
                for st in range(5):
                    seen.add(X.rng_for(exp, case, seed, st).integers(2**62))
    assert len(seen) == 5 * 4 * 5 * 5


def test_threshold_functions_respect_the_target():
    r = np.random.default_rng(0); c = r.normal(size=(200, 200)); on = X.pseudo_onset(200)
    for f in (0.01, 0.05, 0.10):
        assert (c > X.cycle_threshold(c, f)).mean() <= f + 1e-12
    for f in (0.05, 0.10):
        assert (X.seq_max(c, on) > X.seq_threshold(c, on, f)).mean() <= f + 1e-12


def test_frozen_threshold_hash_and_recalibration():
    d = os.path.join(RR, "matched_fpr"); p = os.path.join(d, "matched_fpr_thresholds.csv")
    assert hashlib.sha256(open(p, "rb").read()).hexdigest() == open(p + ".sha256").read().split()[0]
    t = pd.read_csv(p, float_precision="round_trip"); D, c = matched_fpr.detectors("case14", 2027); s = D.stats(c["cal_nis"].astype(float), c["cal_iat"].astype(float))
    for r in t[(t.case == "case14") & (t.seed == 2027) & (t.target_type == "per_cycle")].itertuples():
        assert r.threshold == pytest.approx(X.cycle_threshold(s[r.detector], r.nominal_target), rel=1e-12)


def test_tampered_threshold_file_is_rejected(tmp_path, monkeypatch):
    p = tmp_path / "t.csv"; p.write_text("x"); (tmp_path / "s").write_text("0" * 64 + "  t.csv")
    monkeypatch.setattr(matched_fpr, "THR", str(p)); monkeypatch.setattr(matched_fpr, "SHA", str(tmp_path / "s"))
    with pytest.raises(SystemExit):
        matched_fpr.check_frozen()


@pytest.mark.parametrize("folder,suffix,n", [("matched_fpr", "_cal", 20), ("matched_fpr", "_eval", 20), ("measurement_sets", "", 20),
                                             ("operating_points", "", 19), ("scada_timing", "", 18), ("coordinated_attacks", "", 20)])
def test_raw_files_complete_and_finite(folder, suffix, n):
    fs = [os.path.join(RR, folder, "raw_npz", f"{c}_{s}{suffix}.npz") for c in CASES for s in SEEDS]
    skip = {"operating_points": ["case118_2030"], "scada_timing": ["case118_2029", "case118_2030"]}.get(folder, [])     # documented subset
    fs = [f for f in fs if os.path.basename(f)[:-4] not in skip]
    assert all(os.path.exists(f) for f in fs) and len(fs) == n
    for f in fs:
        d = np.load(f)
        for k in d.files:
            if d[k].dtype.kind == "f" and "wls" not in k:
                assert np.isfinite(d[k]).all(), (f, k)


def test_small_run_is_reproducible_from_source():
    """Regenerate part of a committed raw file (case9, seed 2026) from scratch."""
    net, x0 = X.Net("case9"), X.nominal_state("case9")
    n, t = matched_fpr.sim_benign(net, X.rng_for(41, "case9", 2026, 0), x0, 50)
    d = matched_fpr.load("case9", 2026, "cal")
    assert np.allclose(n, d["cal_nis"][:50], rtol=1e-5) and np.array_equal(t, d["cal_iat"][:50])


def test_benign_nis_is_calibrated():
    for case in CASES:
        d = matched_fpr.load(case, 2026, "eval"); m = matched_fpr.load(case, 2026, "cal")["m"]
        assert 0.97 < d["ben_nis"].mean() / m < 1.03


def test_invalid_operating_points_are_recorded_not_dropped():
    A = pd.read_csv(os.path.join(RR, "operating_points", "operating_points.csv")); E = pd.read_csv(os.path.join(RR, "operating_points", "detection_by_operating_point.csv"), usecols=["case", "operating_point"])
    assert len(A) == 4 * len(operating_points.OPS) and A[~A.valid].reason.notna().all() and (~A.valid).any()
    used = set(map(tuple, E.drop_duplicates().values)); assert used == set(map(tuple, A[A.valid][["case", "operating_point"]].values))


def test_unobservable_sets_are_excluded_from_detection():
    C = pd.read_csv(os.path.join(RR, "measurement_sets", "measurement_configurations.csv")); E = pd.read_csv(os.path.join(RR, "measurement_sets", "detection_by_measurement_set.csv"), usecols=["case", "configuration"])
    assert set(map(tuple, E.drop_duplicates().values)) == set(map(tuple, C[C.used_for_detection][["case", "configuration"]].values))


def test_state_consistent_attack_leaves_static_residual_unchanged():
    net = X.Net("case14"); x = X.nominal_state("case14"); r = np.random.default_rng(5); u = attacks.region(net, r) * 0.01
    e = r.normal(size=net.m) * net.sd; w = 1 / net.sd**2
    a = X.wls_J(net, x[None], (net.h(x[None])[0] + e)[None], w, 6)[0]; b = X.wls_J(net, (x + u)[None], (net.h((x + u)[None])[0] + e)[None], w, 6)[0]
    assert a == pytest.approx(b, rel=0.05)


def test_kurt_hypothesis_costs_are_constrained_minima():
    r = np.random.default_rng(2); e = r.normal(0, 0.03, (3, 4, 5)); u, a, s = kurt_baseline.hyp_terms(e); G, B, W2 = kurt_baseline.GAM, kurt_baseline.SB2, kurt_baseline.SW2
    ag = np.concatenate([np.linspace(-0.2, -G, 400), [0], np.linspace(G, 0.2, 400)]); sg = np.concatenate([[0], np.geomspace(B, 0.3, 300)])
    for i in range(3):
        for k in range(4):
            q = ((e[i, k][:, None] - ag)**2).sum(0)[:, None]; v = W2 + sg
            assert u[i, k] == pytest.approx((5 * np.log(v) + q / v).min(), abs=0.02) and u[i, k] <= (5 * np.log(v) + q / v).min() + 1e-9


def test_kurt_statistic_has_negative_drift_without_attack():
    z = kurt_baseline.run(kurt_baseline.h_matrix("incidence"), np.random.default_rng(1), 20)
    assert z[3].mean() < 0 and z[1].mean() / 115 == pytest.approx(1, abs=0.03)


def test_realized_false_alarms_match_raw_evaluation_data():
    """Table V(b): realized false alarms recounted from the raw benign evaluation streams with the frozen NIS thresholds."""
    d = os.path.join(RR, "matched_fpr"); t = pd.read_csv(os.path.join(d, "matched_fpr_thresholds.csv"), float_precision="round_trip")
    r = pd.read_csv(os.path.join(d, "realized_false_alarms.csv")).set_index(["case", "detector"])
    assert (r.n_benign_sequences == 1000).all() and len(r) == 32
    for case in ("case9", "case14", "case30", "case118"):
        k = 0
        for seed in range(2026, 2031):
            x = np.load(os.path.join(d, "raw_npz", f"{case}_{seed}_eval.npz"))["ben_nis"].astype(float)
            q = t[(t.case == case) & (t.seed == seed) & (t.detector == "NIS") & (t.target_type == "per_sequence") & (t.nominal_target == 0.05)].threshold.iloc[0]
            k += sum((x[i, [40, 60, 80][i % 3]:] > q).any() for i in range(len(x)))
        assert k == r.loc[(case, "NIS")].n_false_alarms


def test_scada_main_comparison_keeps_electrical_results():
    """R2-5: with SCADA timing the NIS and CUSUM counts equal those of the main comparison (same NIS data and thresholds)."""
    a = pd.read_csv(os.path.join(RR, "scada_main_comparison", "detection_per_seed.csv"))
    b = pd.read_csv(os.path.join(RR, "matched_fpr", "matched_fpr_evaluation.csv"))
    b = b[(b.target_type == "per_sequence") & (b.nominal_target == 0.05)]
    k = ["case", "seed", "class", "tier", "detector"]
    for d in ("NIS", "CUSUM"):
        y = b[b.detector == d].set_index(k).n_detected
        for _, g in a[a.detector == d].groupby("scan_interval_s"):
            x = g.set_index(k).n_detected
            assert len(x) == len(y) == 480 and (x.sort_index() == y.sort_index()).all()


def test_kurt_ac_baseline_counts_from_raw_statistics():
    """R2-1: counts recomputed from the stored statistic with an independent quantile and loop; same NIS as the main comparison."""
    d = pd.read_csv(os.path.join(RR, "kurt_ac_baseline", "kurt_ac_detection.csv"))
    assert sorted(d.case.unique()) == ["case14", "case30", "case9"] and d.nis_max_rel_diff.max() < 1e-6
    on = [40, 60, 80]
    for (case, seed), g in d.groupby(["case", "seed"]):
        r = np.load(os.path.join(RR, "kurt_ac_baseline", "raw_npz", f"{case}_{seed}.npz")); e = np.load(os.path.join(RR, "matched_fpr", "raw_npz", f"{case}_{seed}_eval.npz"))
        th = sorted(float(r["cal"][i, on[i % 3]:].max()) for i in range(200))[189]
        assert abs(th / g.threshold.iloc[0] - 1) < 1e-6
        assert sum(float(r["ben"][i, on[i % 3]:].max()) > th for i in range(200)) == g.n_false_alarms.iloc[0]
        hit = np.array([float(r["att"][i, o:].max()) > th for i, o in enumerate(e["att_onset"])]); names = [str(x) for x in e["classes"]]
        for q in g.itertuples():
            assert hit[(e["att_cls"] == names.index(q[3])) & (e["att_tier"] == q.tier)].sum() == q.n_detected


def test_outage_detection_depends_on_network():
    """R2-4d: Tier 1 outage values quoted for the 118-bus case at matched thresholds and the average over networks."""
    b = pd.read_csv(os.path.join(RR, "matched_fpr", "matched_fpr_evaluation.csv"))
    b = b[(b.target_type == "per_sequence") & (b.nominal_target == 0.05) & (b["class"] == "outage") & (b.tier == 0)]
    for d, one, mean in (("NIS", 18, 140), ("CUSUM", 30, 162), ("LEAKY", 31, 164), ("K2", 28, 159)):
        x = b[b.detector == d]
        assert x[x.case == "case118"].n_detected.sum() == one and x.n_detected.sum() == mean
