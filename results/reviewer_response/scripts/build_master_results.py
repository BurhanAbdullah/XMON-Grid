#!/usr/bin/env python3
"""MASTER_REVIEWER_RESULTS.csv: one long table of the pooled results of every reviewer experiment. Seed-level rows are in the per-experiment files."""
import os
import pandas as pd
RR = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")); R = lambda *a: pd.read_csv(os.path.join(RR, *a)); out = []
L = {"OP1": 0.7, "OP2": 0.85, "OP3": 1.15, "OP4": 1.3, "OP10": 2.0, "OP11": 3.2}


def add(d, exp, **k):
    d = d.copy(); d["experiment"] = exp
    for a, b in k.items():
        d[a] = d[b] if isinstance(b, str) and b in d.columns else b
    out.append(d)


m = R("matched_fpr", "matched_fpr_summary.csv"); m = m[m.case != "all"].rename(columns={"target_type": "threshold_rule"}); m["n_seeds"] = 5
add(m, "matched_fpr", operating_point="OP0_nominal", measurement_configuration="M1_full_injection", calibration_method="per seed, 200 benign sequences")
o = R("operating_points", "operating_condition_summary.csv"); add(o, "operating_points", measurement_configuration="M1_full_injection", calibration_method="calibration")
g = R("measurement_sets", "detection_by_measurement_set_summary.csv"); add(g, "measurement_sets", operating_point="OP0_nominal", measurement_configuration="configuration", calibration_method="pooled over seeds")
s = R("scada_timing", "scada_timing_summary.csv"); s["cond"] = s.profile + "/" + s.stale_handling + "/T=" + s.scan_interval_s.astype(str) + "s"; add(s, "scada_timing", operating_point="OP0_nominal", measurement_configuration="M1_full_injection", polling_condition="cond", calibration_method="pooled over seeds")
a = R("coordinated_attacks", "attack_detection_summary.csv"); add(a, "coordinated_attacks", operating_point="OP0_nominal", measurement_configuration="M1_full_injection", calibration_method="pooled over seeds")
E = pd.concat(out, ignore_index=True); op = E.operating_point.str.split("_").str[0]; E["load_level"] = op.map(L).fillna(1.0)
E["generation_condition"] = op.map({"OP5": "redispatch", "OP6": "slack-heavy", "OP1": "scaled", "OP2": "scaled", "OP3": "scaled", "OP4": "scaled", "OP10": "scaled", "OP11": "scaled"}).fillna("base")
E["nominal_target"] = E.nominal_target.fillna(E.threshold_rule.map({"default_rule": 0.01, "per_cycle": 0.01, "per_sequence": 0.05}))
E["false_alarms_per_1000_cycles"] = 1000 * E.achieved_cycle_fpr; E["missed_detection_rate"] = 1 - E.detection_probability; E["severity_tier"] = E.tier + 1
c = ["experiment", "case", "operating_point", "load_level", "generation_condition", "measurement_configuration", "polling_condition", "class", "severity_tier", "detector", "threshold_rule", "nominal_target", "calibration_method",
     "n_seeds", "n_sequences", "detection_probability", "wilson95_low", "wilson95_high", "detection_sd_over_seeds", "adjusted_detection_mean", "missed_detection_rate", "mean_of_median_delay", "post_onset_recall", "achieved_cycle_fpr",
     "false_alarms_per_1000_cycles", "achieved_sequence_fa"]
E[c].rename(columns={"case": "network", "class": "attack_class"}).to_csv(os.path.join(RR, "MASTER_REVIEWER_RESULTS.csv"), index=False, float_format="%.6g"); print(len(E), "rows")
