#!/usr/bin/env python3
"""Shared evaluation for experiments with pooled calibration (5 seeds x 40 = 200 benign sequences)."""
import numpy as np, pandas as pd
import xmon_ext as X
from xmon_ext import Detectors, MON

TARGETS = [("default_rule", 0.01), ("per_cycle", 0.01), ("per_sequence", 0.05)]


class Frozen:
    """Detector standardisation and thresholds from one pooled benign calibration set."""

    def __init__(self, cal_nis, cal_iat, m):
        self.D = D = Detectors(np.asarray(cal_nis, float), np.asarray(cal_iat, float), int(m))
        s = D.stats(np.asarray(cal_nis, float), np.asarray(cal_iat, float))
        on = X.pseudo_onset(len(cal_nis))
        self.thr = {}
        for det in Detectors.STATS:
            self.thr[det, "default_rule"] = D.fixed.get(det, np.nan)
            self.thr[det, "per_cycle"] = X.cycle_threshold(s[det], 0.01)
            self.thr[det, "per_sequence"] = X.seq_threshold(s[det], on, 0.05)
        self.n_cal = len(cal_nis)

    def alarms(self, nis, iat):
        s = self.D.stats(np.asarray(nis, float), np.asarray(iat, float))
        fx = self.D.fixed_alarms(s)
        return {(d, r): (fx[d] if r == "default_rule" else s[d] > self.thr[d, r])
                for d in Detectors.STATS for r, _ in TARGETS}


def score(frozen, benign, cells, keys, dets=Detectors.STATS):
    """benign: dict seed -> (nis, iat). cells: list of dict(meta..., data={seed: (nis, iat, onset)}).
    One row per cell x detector x rule x seed. False alarms come from the benign evaluation streams."""
    rows = []
    ba = {s: frozen.alarms(*b) for s, b in benign.items()}
    bs = {}
    for s, a in ba.items():
        for k, v in a.items():
            det, _, _, _ = X.eval_alarm(v, X.pseudo_onset(len(v)))
            bs[s, k] = (v.mean(), det.mean(), len(v))
    for c in cells:
        for s, (nis, iat, onset) in c["data"].items():
            al = frozen.alarms(nis, iat)
            for (d, r), a in al.items():
                if d not in dets:
                    continue
                det, delay, npost, tot = X.eval_alarm(a, onset)
                fc, fs, nb = bs[s, (d, r)]
                p = det.mean()
                rows.append({**keys, **c["meta"], "seed": s, "detector": d, "threshold_rule": r, "n_sequences": len(det),
                             "n_detected": int(det.sum()), "detection_probability": p, "missed_detection_probability": 1 - p,
                             "adjusted_detection_probability": max(0.0, (p - fs) / (1 - fs)) if fs < 1 else np.nan,
                             "median_delay_cycles": np.median(delay[det]) if det.any() else np.nan,
                             "post_onset_recall": npost.sum() / tot.sum(), "achieved_cycle_fpr": fc,
                             "false_alarms_per_1000_cycles": 1000 * fc, "achieved_sequence_fa": fs, "n_benign_sequences": nb})
    return rows


def summary(df, keys):
    """Pool sequences over seeds (Wilson interval) and give the mean / sd over the seed values."""
    out = []
    for k, g in df.groupby(keys, sort=False, dropna=False):
        n, d = int(g.n_sequences.sum()), int(g.n_detected.sum())
        lo, hi = X.wilson(d, n)
        by = g.groupby("seed")[["detection_probability", "adjusted_detection_probability", "achieved_sequence_fa", "achieved_cycle_fpr"]].mean()
        out.append(tuple(k) + (g.seed.nunique(), n, d, d / n, lo, hi, by.detection_probability.std(ddof=1),
                               by.adjusted_detection_probability.mean(), by.adjusted_detection_probability.std(ddof=1),
                               g.median_delay_cycles.mean(), g.post_onset_recall.mean(), by.achieved_cycle_fpr.mean(),
                               by.achieved_cycle_fpr.std(ddof=1), by.achieved_sequence_fa.mean(), by.achieved_sequence_fa.std(ddof=1)))
    return pd.DataFrame(out, columns=list(keys) + ["n_seeds", "n_sequences", "n_detected", "detection_probability", "wilson95_low",
                                                   "wilson95_high", "detection_sd_over_seeds", "adjusted_detection_mean", "adjusted_detection_sd",
                                                   "mean_of_median_delay", "post_onset_recall", "achieved_cycle_fpr", "achieved_cycle_fpr_sd",
                                                   "achieved_sequence_fa", "achieved_sequence_fa_sd"])
