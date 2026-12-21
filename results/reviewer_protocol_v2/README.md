# Reviewer-protocol v2 runs (XMON-Grid)

Raw outputs, scripts and derived tables for the revised experiments requested in
the Frontiers review of manuscript 2081876. The detector code in `core/` is
unchanged from the frozen repository state. These runs use the benign
random-walk and onset protocol described below.

This document states what was run, what was checked, and what was not run.
It makes no claim that the detector outperforms the baselines beyond what the tables show.

## 1. Environment

Verified environment (on the development machine it reproduces the committed raw files bit-for-bit; on a hosted GitHub Actions runner the same pins gave last-bit differences in continuous outputs, see Section 8):

| Package       | Version |
|---------------|---------|
| Python        | 3.13    |
| numpy         | 2.5.3   |
| scipy         | 1.18.1  |
| scikit-learn  | 1.9.1   |
| matplotlib    | 3.11.2  |
| PYPOWER       | 5.1.21  |
| pandas        | 3.0.5   |
| pytest        | 9.1.1   |

The pins are in `results/reviewer_protocol_v2/requirements-v2.txt`.

The repository-level `requirements.txt` pins `numpy==1.26.4` and `pypower==5.1.19`.
In that older environment (checked for case9 seed 2026) the discrete outputs
(labels, alarms) are identical, but continuous statistics differ by up to about 3e-10.
Use `requirements-v2.txt` to reproduce the committed files exactly.

## 2. Installation

From the repository root:

    python3.13 -m venv .venv
    . .venv/bin/activate
    python -m pip install -r results/reviewer_protocol_v2/requirements-v2.txt

## 3. Reproduction commands

Single run (case, seed, output path, sequences per cell):

    python results/reviewer_protocol_v2/scripts/run_v2.py case9 2026 /tmp/case9_2026.npz 10

The output path may be relative or absolute. The script changes directory
internally, so it resolves the path first. The repository root is found from
the script's location. Set `XMON_REPO` to override it.

All 20 committed runs (cases 9, 14, 30, 118 x seeds 2026 to 2030):

    for c in case9 case14 case30 case118; do
      for s in 2026 2027 2028 2029 2030; do
        python results/reviewer_protocol_v2/scripts/run_v2.py $c $s \
          results/reviewer_protocol_v2/raw_npz/${c}_${s}.npz 10
      done
    done

Regenerate the tables from the raw files:

    python results/reviewer_protocol_v2/scripts/analyze_v2.py

Independently recompute the adjusted-detection table from raw outputs (exit 0 on pass):

    python results/reviewer_protocol_v2/scripts/verify_adjusted.py

Run the checks:

    python -m pytest -q tests

Continuous integration runs the test suite, regenerates the tables, and fails
if they differ from the committed copies (`.github/workflows/reviewer-protocol-v2.yml`).

## 4. Networks, seeds and sizes

- Cases: IEEE 9, 14, 30 and 118 bus (PYPOWER).
- Seeds: 2026, 2027, 2028, 2029, 2030. Per-run RNG streams come from
  `np.random.SeedSequence([seed, case_id]).spawn(4)`.
- Per run: 264 sequences (24 benign, 200 attack sequences over 5 classes x 4 tiers x 10,
  and 40 benign_load control sequences). 200 monitored cycles per sequence, after a
  50-cycle warm-up that is not scored.
- Calibration: 24 converged benign sequences per run, warm-up discarded.
- Onsets: 40, 60 or 80 cycles. Sequence j uses `ONSETS[j % 3]`.

## 5. Protocol

Benign process: `x_k = x_{k-1} + w_k`, `w ~ N(0, Q)`, matched to the estimator's
process noise. The earlier i.i.d. benign states are replaced.

Attack classes (tiers are severity levels, one constant tier per sequence):

| Class         | Tier values                               | Definition |
|---------------|-------------------------------------------|------------|
| outage        | branch impedance scaled by 1/(1-f), f in {0.25, 0.5, 0.75, 1.0} | Power flow re-solved with `runpf`. State shifted to the post-outage solution; measurements use the outage Ybus. |
| stealth_fdia  | per-state offset c ~ N(0, amp), amp in {0.0005, 0.001, 0.002, 0.004} | Measurements z = h(x + c). A single constant state shift. |
| ramp_bias     | slope in {2e-5, 5e-5, 1e-4, 2e-4} p.u./cycle | Additive bias on all voltage channels, growing by slope x (k - onset + 1). |
| voltage_scale | d in {0.005, 0.01, 0.02, 0.04}           | Voltage state scaled by (1 - d), persistent from onset. |
| timing        | delta in {0.10, 0.20, 0.40, 0.80}        | Inter-arrival mean and sd inflated by (1 + delta). State unchanged. |
| benign_load   | same magnitudes as voltage_scale         | Control. Labelled benign (label 0). |

Detectors:

- NIS: chi-square test on the normalised innovation squared, m = 3N.
- CUSUM: one-sided CUSUM on standardised NIS, threshold 5.0.
- JIT: timing monitor on inter-arrival times (benign mean 0.004 s, sd 0.0005 s).
- K2 / K1: quorum votes over NIS, CUSUM and JIT, requiring at least 2 (K2) or 1 (K1) alarms.
- Composite score: S = 0.50 S_NIS + 0.30 S_CUSUM + 0.20 S_JIT, threshold tau at the
  99th percentile of benign composite scores.
- LEAKY: accumulator Theta_k = 0.90 Theta_{k-1} + S_k, threshold mean + 3 sd of benign Theta.
- Baselines: EWMA (lambda = 0.2) and a 10-cycle window sum on NIS, thresholds at the
  benign 99th percentile of the calibration data.

## 6. Metric definitions

- Per-cycle false-alarm rate: alarms per 1000 benign cycles (`fa_per_1000_*`).
- Sequence false-alarm probability: fraction of benign sequences with at least one
  alarm after the pseudo-onset (`seq_fa_K2`, `seq_alarm_prob`).
- Detection probability (`detect_prob`): fraction of attack sequences with any alarm at or after onset.
  This counts false alarms that happen to fall after onset.
- Adjusted detection (`adj_detect_prob`): max(0, (P_att - P_ben) / (1 - P_ben)), where
  P_ben is the benign alarm probability over cycles at or after the pseudo-onset.
  Pseudo-onset for benign sequence i is (40, 60, 80)[i mod 3].
- Median delay and cycle recall: alarm delay after onset, and fraction of post-onset cycles alarmed.
- Matched-FPR recall (`v2_matched.csv`): threshold set at the 95th percentile of the
  benign statistic, computed in-sample for each seed.

Summary statistics across the five seeds are means and standard deviations (`*_sd`).

Independent verification of the adjusted metrics: `scripts/verify_adjusted.py` recomputes every
attack-cell row of `v2_adjusted_detection.csv` directly from `raw_npz` (it does not import
`analyze_v2.py`). All 3,200 rows (20 runs x 5 attack classes x 4 tiers x 8 detectors, 10 sequences
per cell, 24 benign reference sequences per run) match the committed CSV to within 1e-16. The
640 `benign_load` control rows in the CSV are excluded because that class is a control, not an
attack.

## 7. Outputs

- `raw_npz/case<N>_<seed>.npz` (20 files): 33 arrays per run, including per-cycle
  NIS, g, jitter, composite score, leaky accumulator, alarm indicators, labels,
  onset, sequence, class, tier, calibration arrays and thresholds.
- `tables/`:
  - `v2_benign.csv`: benign diagnostics (NIS/m, false alarms per 1000 cycles, sequence false-alarm probability).
  - `v2_detection.csv`: detection probability per case, class, tier and detector.
  - `v2_adjusted_detection.csv`: false-alarm-adjusted detection per sequence.
  - `v2_summary_over_seeds.csv`: means and sds over the five seeds.
  - `v2_control.csv`: benign_load control and voltage_scale comparison.
  - `v2_matched.csv`: matched-FPR recall.
  - `v2_onset.csv`: cycle recall by onset.
- `scripts/`: `run_v2.py` (simulation, the only script that produces `raw_npz/`), `analyze_v2.py` (tables), `worker.sh` (batch helper; it has hard-coded scratch paths and is not needed to reproduce the outputs), `conv_test.py` (convergence diagnostic with a hard-coded scratch path; no reported number depends on it).
- `tests/test_reviewer_protocol_v2.py` (repository root `tests/`): integrity, vote-consistency,
  benign-calibration and determinism checks.

## 8. Expected outputs and validation checks

Checks performed by the reviewer-protocol v2 tests (121 of the 141 tests in the full suite; the other 20 are the pre-existing tests). All pass on the verified commit and on the CI run:

- Each of the 20 raw files has 264 sequences of 200 cycles, with the correct warm-up.
- Onsets are in {40, 60, 80} for attack and control sequences, and -1 for benign sequences.
- Tiers are in {0, 1, 2, 3} for attack and control sequences, and -1 for benign sequences.
- `label` is 1 only for attack classes 1 to 5 at or after onset. Benign and benign_load are labelled 0.
- Vote consistency: `d_k2 = (a_nis + a_cusum + a_jit >= 2)` and `d_k1 = (votes >= 1)`, for every cycle.
- Benign NIS/m lies within 0.95 to 1.05 for every run. Across seeds the means are
  case118 1.0020, case14 1.0014, case30 1.0011, case9 0.9981.
- case9 seed 2026 regenerated from scratch: discrete arrays match exactly, and continuous arrays
  match within rtol 1e-9 and atol 1e-11. On the development machine all 33 arrays were bit-identical.
  On the GitHub Actions runner (Ubuntu 24.04, Python 3.13.18, the pins in Section 1) the first CI
  run found last-bit differences in the continuous arrays, so the test uses the tolerance above.
  Measured on the runner (two independent runners, identical numbers):
  `nis` max absolute difference 7.37e-11, max relative 3.68e-13, 52,689 of 52,800 values differ;
  `g` max absolute 1.02e-10; `s_comp` 1.25e-13; `theta` 8.45e-13; discrete arrays and `a_*`/`d_*`
  alarms are identical. Cause: OpenBLAS kernel selection. Forcing `OPENBLAS_CORETYPE=SkylakeX`
  on the development machine reproduces the runner's numbers exactly. `Haswell` and `Zen` reproduce
  the committed files bit-for-bit, and `Sandybridge` gives larger differences. The tolerance is
  therefore a property of the BLAS kernel, not of the detector. Margin at the test tolerance
  (rtol 1e-9, atol 1e-11): the worst array uses 14% of the allowed tolerance (`g`).

Reference values from the committed tables (mean over five seeds):

- Per-sequence K2 false-alarm probability: case118 0.108, case14 0.150, case30 0.033, case9 0.083.
- K2 false alarms per 1000 benign cycles: case118 0.67, case14 0.79, case30 0.25, case9 0.42.
- The NIS detector alone alarms after the pseudo-onset in 79% of benign sequences on case118
  (`benign_ref`). Its raw detection rates are therefore dominated by false alarms, and
  the adjusted values should be used for comparison.
- Voltage-scale control (`benign_load`): K2 flags 100% of sequences at all tiers, including the
  benign control. This is an operating-point effect of the changed voltage level, not a signature of the attack.

Observations from the adjusted tables (case118, mean over seeds), reported as found:

- Stealth FDIA, tier 0: adjusted detection NIS 0.38, K1 0.61, K2 0.01. The quorum loses
  the signal that NIS alone retains at the smallest offset.
- Stealth FDIA, tier 1: adjusted detection K2 0.43, LEAKY 0.14, NIS 1.00.
- Timing, tier 1: JIT 0.74 (adjusted), K2 0.05. Timing enters the quorum only through JIT.
- Timing, tier 2: adjusted detection K2 0.49, LEAKY 1.00, JIT 1.00. The quorum does not match the leaky accumulator.
- Outages: detected by NIS, CUSUM, K1, K2 and LEAKY at all tiers. JIT does not detect outages.

## 9. Known limitations and experiments not performed

Not performed in this run:

- Multiple operating points. All runs use one nominal load level per case.
- Realistic SCADA timing. The 4 ms inter-arrival used here is PMU-like. Slower SCADA polling was not modelled.
- Branch-flow and partial-injection measurements. Only voltage magnitude and P, Q injections at every bus were used.
- Coordinated or sparse attacks. Each stealth attack is one constant state shift.
- Realistic load model. The benign process is a random walk matched to Q. It is not a load profile.
- Seeds. Five seeds per case. Standard deviations over five seeds are rough.
- Matched-FPR thresholds are computed in-sample for each seed, so recall at matched FPR is optimistic.

Limitations visible in the results:

- The quorum does not dominate the leaky accumulator or the single NIS test in every cell (see Section 8).
- The voltage-scale result is an operating-point artefact, as stated above.
- The timing channel contributes only through JIT.

## 10. Reproducibility status

Regenerated from source on the development machine (Section 1) and compared with the committed
`raw_npz` file, array by array, for all 33 keys:

- Reproduced, all 33 arrays bit-identical: case9 seeds 2026 to 2030, case14 seeds 2026 to 2030,
  case30 seeds 2026 to 2030, case118 seed 2026 (16 of 20 runs). The CI runner was not used for these comparisons.
- Not re-executed: case118 seeds 2027, 2028, 2029, 2030. Each takes about 26 minutes
  (1570 s for seed 2026). Their committed files pass the integrity and vote-consistency tests
  but have not been regenerated and compared. Run the command in Section 3 to check them.
