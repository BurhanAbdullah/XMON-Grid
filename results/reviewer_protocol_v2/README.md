# Reviewer-protocol v2 runs (XMON-Grid)

Raw outputs and scripts for the revised experiments requested in the Frontiers
review of manuscript 2081876. Core detector code is unchanged: the runs use
`core/` at commit 3bf598b (this tagged commit).

Reproduce (from the repo root, after pointing `REPO` in `scripts/run_v2.py` at this checkout):

    python3 scripts/run_v2.py case9 2026 raw_npz/case9_2026.npz 10
    python3 scripts/analyze_v2.py   # reads raw_npz/, writes tables/

Seeds 2026-2030, cases IEEE 9/14/30/118, 10 sequences per (class, tier) cell,
24 benign test and 24 benign calibration sequences per case and seed.
Each sequence: 50-cycle warm-up (not scored), 200 monitored cycles, onset at 40, 60 or 80.

Files:
- raw_npz/*.npz: per-cycle statistics (NIS, CUSUM g_k, jitter, composite, leaky accumulator, votes), labels, onsets, calibrated thresholds.
- tables/: benign diagnostics, detection by class/tier/detector, benign operating-point control, matched-FPR recall, onset breakdown.
