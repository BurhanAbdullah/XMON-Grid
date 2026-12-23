# Comment ID to evidence

| ID | Topic | Evidence |
|---|---|---|
| R2-1 | literature, baseline | `literature/reference_verification.csv`, `literature_baseline/kurt_comparison_summary.csv` |
| R2-2 | benign process | `matched_fpr/benign_nis_diagnostics.csv` |
| R2-3 | warm-up, onset protocol | `matched_fpr/config.json`, `reference_angle_repair/flat_start_protocol_k2.csv` |
| R2-4 a-e | scenarios | `matched_fpr/matched_fpr_summary.csv`, `scripts/sequences.py` |
| R2-5 | SCADA timing | `scada_timing/scada_timing_summary.csv`, `scada_timing/scada_assumptions.csv` |
| R2-6 | coverage, observability | `measurement_sets/*.csv` |
| R2-7 a-c, R3-5 | metrics, matched false alarms | `matched_fpr/*.csv`, realized false alarms: `matched_fpr/realized_false_alarms.csv`, `scripts/false_alarm_audit.py` |
| R2-7d, R3-2 | operating points | `operating_points/*.csv` |
| R2-7e | weights | `weight_sensitivity_independent/weight_grid_summary.csv` |
| R2-8, R3-1, R3-4 | fusion | `matched_fpr/matched_fpr_paired_differences.csv` |
| R3-3 | sparse, coordinated, adaptive attacks | `coordinated_attacks/*.csv` |
| R3-6 | figures | `figures/`, `figures/FIGURE_CHANGES.md`, `scripts/make_diagrams.py`, `scripts/make_paper_figures.py`, `scripts/make_revision_figures.py` |
| R2-1 | published baseline on the AC data | `kurt_ac_baseline/kurt_ac_detection.csv`, `scripts/kurt_ac_baseline.py` |
| R2-5 | main comparison at SCADA timing | `scada_main_comparison/summary.csv`, `scripts/scada_main_comparison.py` |

Not performed: field data, hardware in the loop, transfer of thresholds between networks, attacks optimised against all detectors, exact numerical
reproduction of Kurt et al. (meter list not published), baselines for Huang, Manandhar and Ashok (full algorithms not verified).
