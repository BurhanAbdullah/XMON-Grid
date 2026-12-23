# Reviewer-response evidence (manuscript 2081876)

All data are synthetic. Raw outputs are float32 NIS values and inter-arrival times per sequence in `*/raw_npz`.

| Folder | Question | Simulate | Evaluate |
|---|---|---|---|
| `matched_fpr` | detection at thresholds frozen on independent calibration data | `matched_fpr.py simulate-cal CASE SEED`, `freeze`, `simulate-eval CASE SEED` | `matched_fpr.py evaluate`, `paired_comparison.py`, `benign_nis_diagnostics.py` |
| `weight_sensitivity_independent` | composite weights, forgetting factor, threshold rule | (uses `matched_fpr`) | `weight_sensitivity_independent.py` |
| `measurement_sets` | coverage, Jacobian, rank, conditioning | `measurement_sets.py diagnose`, `simulate CASE SEED` | `measurement_sets.py evaluate`, `observability_operating_points.py` |
| `operating_points` | loading, dispatch, benign transitions | `operating_points.py define`, `simulate CASE SEED` | `operating_points.py evaluate` |
| `scada_timing` | 2 to 10 s polling, latency, jitter, loss, stale data | `scada_timing.py simulate CASE SEED` | `scada_timing.py evaluate` |
| `scada_main_comparison` | main matched comparison with SCADA polling (2, 4, 10 s) instead of the 4 ms stream; NIS data unchanged | `scada_main_comparison.py` | same script |
| `kurt_ac_baseline` | generalised CUSUM of Kurt et al. (2019) adapted to the AC model, same sequences as the main comparison; not a faithful reproduction; 9, 14, 30-bus | `kurt_ac_baseline.py run CASE SEED` | `kurt_ac_baseline.py table` |
| `coordinated_attacks` | sparse, coordinated, model-informed, adaptive attacks | `attacks.py simulate CASE SEED` | `attacks.py evaluate` |
| `literature_baseline` | adaptation of the generalised CUSUM of Kurt et al. (2019), not a faithful reproduction (meter list not published) | `kurt_baseline.py run` | same |
| `reference_angle_repair` | effect of the 118-bus angle correction | `reference_angle_repair.py v2 STATE SEED`, `v1` | `reference_angle_repair.py compare` |

Seeds are 2026 to 2030. Documented subsets, chosen for run time: operating_points case118 uses seeds 2026-2029, scada_timing case118 uses
2026-2028, the paired v2 repetition uses all five seeds. The thresholds of `matched_fpr` were committed in 8d741ab, before any evaluation file existed.

`weight_sensitivity/` and `component_contribution/` are the earlier analyses on the v2 data. Their case118 rows are SUPERSEDED
(see `docs/REFERENCE_ANGLE_REPAIR.md`). Environment: Python 3.13 and `results/reviewer_protocol_v2/requirements-v2.txt` (figures also need Matplotlib).
Rebuild the summary with `build_master_results.py`; check everything with `verify_experiments.py` and `pytest tests`.
