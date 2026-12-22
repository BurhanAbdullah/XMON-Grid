# Reviewer experiments: results

Every value is read from the CSV named in its row. Matched threshold = 5 % false alarms per sequence, frozen on calibration data. All data are synthetic. Tiers are numbered 1 to 4 (0 to 3 in the CSV files).

## Detection at matched thresholds (`matched_fpr/matched_fpr_summary.csv`, 200 sequences per cell)

| Class | Tier | NIS | CUSUM | EWMA | WINDOW | LEAKY | timing | K=2 | K=1 |
|---|---|---|---|---|---|---|---|---|---|
| outage | 1 | 0.700 | 0.810 | 0.800 | 0.795 | 0.820 | 0.045 | 0.795 | 0.780 |
| outage | 2 | 0.885 | 0.925 | 0.900 | 0.915 | 0.935 | 0.055 | 0.915 | 0.910 |
| outage | 3 | 0.980 | 0.985 | 0.980 | 0.990 | 0.985 | 0.085 | 0.985 | 0.990 |
| outage | 4 | 0.985 | 1.000 | 0.995 | 0.990 | 1.000 | 0.055 | 0.995 | 0.990 |
| stealth_fdia | 1 | 0.045 | 0.075 | 0.075 | 0.065 | 0.065 | 0.075 | 0.075 | 0.040 |
| stealth_fdia | 2 | 0.265 | 0.155 | 0.150 | 0.090 | 0.100 | 0.080 | 0.210 | 0.265 |
| stealth_fdia | 3 | 0.785 | 0.600 | 0.610 | 0.495 | 0.525 | 0.025 | 0.675 | 0.770 |
| stealth_fdia | 4 | 1.000 | 0.985 | 0.985 | 0.960 | 0.970 | 0.050 | 0.990 | 0.995 |
| ramp_bias | 1 | 0.045 | 0.145 | 0.150 | 0.110 | 0.165 | 0.060 | 0.125 | 0.075 |
| ramp_bias | 2 | 0.290 | 0.385 | 0.415 | 0.400 | 0.405 | 0.055 | 0.410 | 0.365 |
| ramp_bias | 3 | 0.505 | 0.605 | 0.580 | 0.595 | 0.630 | 0.065 | 0.590 | 0.585 |
| ramp_bias | 4 | 0.695 | 0.885 | 0.860 | 0.855 | 0.890 | 0.050 | 0.835 | 0.855 |
| voltage_scale | 1 | 0.665 | 0.410 | 0.455 | 0.365 | 0.365 | 0.075 | 0.485 | 0.635 |
| voltage_scale | 2 | 1.000 | 0.995 | 0.995 | 0.970 | 0.985 | 0.065 | 1.000 | 1.000 |
| voltage_scale | 3 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.070 | 1.000 | 1.000 |
| voltage_scale | 4 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.075 | 1.000 | 1.000 |
| benign_load | 1 | 0.635 | 0.465 | 0.480 | 0.370 | 0.365 | 0.035 | 0.520 | 0.640 |
| benign_load | 2 | 1.000 | 1.000 | 1.000 | 0.985 | 0.985 | 0.055 | 1.000 | 1.000 |
| benign_load | 3 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.065 | 1.000 | 1.000 |
| benign_load | 4 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 0.055 | 1.000 | 1.000 |
| timing | 1 | 0.055 | 0.065 | 0.060 | 0.070 | 0.105 | 0.975 | 0.160 | 0.525 |
| timing | 2 | 0.060 | 0.055 | 0.065 | 0.065 | 0.260 | 1.000 | 0.335 | 1.000 |
| timing | 3 | 0.075 | 0.055 | 0.055 | 0.050 | 0.995 | 1.000 | 0.500 | 1.000 |
| timing | 4 | 0.065 | 0.050 | 0.065 | 0.045 | 1.000 | 1.000 | 0.610 | 1.000 |

## Findings, including negative ones

- Accumulation helps on gradual ramps (CUSUM minus NIS +0.121 [+0.096, +0.146]) and hurts on abrupt shifts (−0.070 [−0.094, −0.049]). `matched_fpr/matched_fpr_paired_differences.csv`
- The quorum K=2 is the best rule in no anomaly class. Same file.
- The NIS test alarms in 73.5% to 77.2% of the benign sequences at its nominal 1 % per-cycle threshold. `matched_fpr/matched_fpr_summary.csv`
- 39 of 48 operating points are valid. A 15 % load rise over 20 cycles raises false alarms in 0.535 (NIS) and 0.509 (CUSUM) of the benign sequences. `operating_points/operating_points.csv`, `benign_transitions.csv`
- Polling at 4 s: the shift at tier 3 is found in 0.800 by NIS and 0.683 by K=2. Holding lost values on the degraded link lowers tier-4 detection to 0.061 (flagged: 1.000). `scada_timing/scada_timing_summary.csv`
- Redundancy above one does not guarantee observability (M4, 118-bus, 1.21, rank deficient). `measurement_sets/observability_diagnostics.csv`
- A regional shift that grows over 100 cycles is not reliably detected: at most 0.108 for any detector and amplitude, against 0.051 to 0.072 false alarms. `coordinated_attacks/attack_detection_summary.csv`
- The Kurt et al. baseline is an adaptation, NOT a faithful reproduction. `literature_baseline/README.md`
- The earlier v2 outage results for case118 were too favorable (LEAKY tier 1: 1.00, corrected 0.40). `reference_angle_repair/COMPARISON.md`

Not performed: see the end of `EVIDENCE_MAP.md`.
