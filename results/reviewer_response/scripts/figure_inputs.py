#!/usr/bin/env python3
"""Data for the original Figures 4-13 and 15 in the CSV formats that the ORIGINAL plotting scripts read.

Figures 4-7 and 9-12: onset protocol (matched_fpr evaluation streams, corrected case118), default thresholds, ONE ROW PER SEQUENCE:
  recall = share of attacked sequences with an alarm after the onset; FPR = share of benign sequences with an alarm in the same window.
  Classes keep their positions: outage, state-consistent shift (was additive FDIA), voltage scale, sensor ramp (was drift). The timing class has no
  position in these figures and is not included. Prevalence is 160 attacked / 360 sequences per case and seed.
Figure 13: post-onset recall per cycle from matched_fpr_evaluation.csv (default rule, or matched at 1 % per cycle).
Figure 8:  flat-start protocol; case118 rows recomputed from the corrected core, other rows are the published ones.
Figure 15: calibration-size runs; case118 recomputed from the corrected core, other cases are the published ones.
Usage: figure_inputs.py PUBLISHED_DIR CASE118_RUN_DIR   (paper_revision of branch paper-revision-20261123; output of original_protocol_runs.py)
"""
import os, sys
import numpy as np, pandas as pd
import xmon_ext as X, matched_fpr as M

PUB, RUN = sys.argv[1:3]; OUT = os.path.join(X.REPO, "results", "reviewer_response", "figures", "inputs"); os.makedirs(OUT, exist_ok=True)
CLS = {"outage": "branch_outage", "stealth_fdia": "fdia", "voltage_scale": "load_shift", "ramp_bias": "stealth_drift"}
TIER = ["Tier 1 (Subtle)", "Tier 2 (Moderate)", "Tier 3 (Strong)", "Tier 4 (Severe)"]
rows = []
for case in X.CASES:
    for seed in X.SEEDS:
        D, _ = M.detectors(case, seed); e = M.load(case, seed, "eval")
        for lab, nis, iat, on, cl, ti in ((0, e["ben_nis"], e["ben_iat"], X.pseudo_onset(len(e["ben_nis"])), None, None), (1, e["att_nis"], e["att_iat"], e["att_onset"].astype(int), e["att_cls"], e["att_tier"])):
            s = D.stats(nis.astype(float), iat.astype(float)); a = D.fixed_alarms(s); pm = X.post_mask(on); any_ = lambda q: (q & pm).any(1).astype(int)
            inst = (s["NIS"] - D.mu0) / D.sd0 - X.KAPPA > X.TAU_CUSUM                     # CUSUM step without memory
            v = {"a_nis": any_(a["NIS"]), "a_cusum": any_(a["CUSUM"]), "a_jitter": any_(a["JIT"]), "a_seq": any_(a["LEAKY"]), "d_k1": any_(a["K1"]), "d_k2": any_(a["K2"]),
                 "cfgB": any_(a["CUSUM"] & a["JIT"]), "cfgC": any_(a["NIS"] & a["JIT"]), "cfgD": any_(a["NIS"] & a["CUSUM"]), "cfgE": any_(a["NIS"].astype(int) + inst + a["JIT"] >= 2), "cfgF": any_(a["SCOMP"]),
                 "s_comp": X.seq_max(s["SCOMP"], on)}
            for i in range(len(nis)):
                c = "baseline" if lab == 0 else CLS.get(M.CLASSES[cl[i]])
                if c:
                    rows.append(dict(seed=seed, case=case, scenario=c, severity_tier="" if lab == 0 else TIER[ti[i]], sequence=i, y_true=lab, **{k: q[i] for k, q in v.items()}))
T = pd.DataFrame(rows); T.to_csv(os.path.join(OUT, "sequence_outcomes.csv"), index=False, float_format="%.8g")


def met(y, a):
    tp, fn, fp, tn = ((y == 1) & (a == 1)).sum(), ((y == 1) & (a == 0)).sum(), ((y == 0) & (a == 1)).sum(), ((y == 0) & (a == 0)).sum()
    p = tp / (tp + fp) if tp + fp else 0.0; r = tp / (tp + fn); den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return dict(Precision=p, Recall=r, F1=2 * p * r / (p + r) if p + r else 0.0, FPR=fp / (fp + tn), MCC=(tp * tn - fp * fn) / den if den else 0.0, Accuracy=(tp + tn) / len(y))


P = T[T.seed == 2026]
pd.DataFrame([dict(Method=f"{i}. {k}", **met(P.y_true.values, P[c].values)) for i, (k, c) in enumerate([("NIS Standalone", "a_nis"), ("CUSUM Standalone", "a_cusum"), ("Jitter Standalone", "a_jitter"),
    ("Sequential-Only Detector", "a_seq"), ("XMON-Grid K=1 (Sensitivity Mode)", "d_k1"), ("XMON-Grid K=2 (Strict Majority)", "d_k2")], 1)]).to_csv(os.path.join(OUT, "comparative_results.csv"), index=False)
pd.DataFrame([dict(Configuration=k, **met(P.y_true.values, P[c].values)) for k, c in [("A. Full XMON-Grid (K=2 Quorum)", "d_k2"), ("B. XMON-Grid w/o NIS (CUSUM & Jitter, K=2/2)", "cfgB"),
    ("C. XMON-Grid w/o CUSUM (NIS & Jitter, K=2/2)", "cfgC"), ("D. XMON-Grid w/o Jitter (NIS & CUSUM, K=2/2)", "cfgD"), ("E. XMON-Grid w/o Sequential Accumulation (Memoryless CUSUM Quorum)", "cfgE"),
    ("F. XMON-Grid w/o Quorum Fusion (Continuous S_comp > per-case tau_comp)", "cfgF")]]).to_csv(os.path.join(OUT, "ablation_results.csv"), index=False)
for c in ("d_k1", "d_k2"):
    pd.DataFrame([dict(**met(g.y_true.values, g[c].values), seed=s) for s, g in T.groupby("seed")]).to_csv(os.path.join(OUT, f"perseed_{c}.csv"), index=False)
E = pd.read_csv(os.path.join(M.OUT, "matched_fpr_evaluation.csv")); r13 = []
for c, n in CLS.items():
    for t in range(4):
        for col, det, tt in (("a_cusum", "CUSUM", "default_rule"), ("d_k2", "K2", "default_rule"), ("m01_cusum_g", "CUSUM", "per_cycle"), ("m01_ewma", "EWMA", "per_cycle"), ("m01_win", "WINDOW", "per_cycle"), ("m01_nis", "NIS", "per_cycle")):
            q = E[(E["class"] == c) & (E.tier == t) & (E.detector == det) & (E.target_type == tt) & (E.nominal_target == 0.01)]; assert len(q) == 20
            r13.append(dict(cls=n, tier=TIER[t], col=col, Recall=q.post_onset_recall.mean(), Pd=q.detection_probability.mean(), delay_median=q.median_delay_cycles.mean()))
pd.DataFrame(r13).to_csv(os.path.join(OUT, "T_onset_class_tier.csv"), index=False)
# Figure 8
F = pd.read_csv(f"{PUB}/figures/source_data/Fig08_benign_alarms_by_cycle.csv"); R = pd.read_csv(f"{RUN}/trace_case118.csv"); R = R[R.y_true == 0]
new = pd.concat([R.groupby("sample_idx")[c].mean().rename("fraction").reset_index().assign(case="case118", rule=c) for c in ("d_k2", "a_nis")])
pd.concat([F[F.case != "case118"], new[F.columns]]).to_csv(os.path.join(OUT, "Fig08_benign_alarms_by_cycle.csv"), index=False)
for c in X.CASES:
    pd.read_csv(f"{RUN if c == 'case118' else PUB + '/results/raw'}/calib_size_{c}.csv").to_csv(os.path.join(OUT, f"calib_size_{c}.csv"), index=False)
print(pd.read_csv(os.path.join(OUT, "comparative_results.csv")).round(3).to_string()); print(pd.read_csv(os.path.join(OUT, "ablation_results.csv")).round(3).to_string()); print(pd.read_csv(os.path.join(OUT, "perseed_d_k2.csv")).round(3).to_string()); print(pd.read_csv(os.path.join(OUT, "perseed_d_k1.csv")).round(3).to_string())
