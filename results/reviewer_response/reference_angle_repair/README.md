# Corrected case118 evidence (reference-angle repair)

## Status

| Item | State |
|---|---|
| Defect and repair in `core/data_pipeline.py::_nominal_state` | Fixed in commit `9aeeee5`; regression tests `tests/test_reference_angle.py` (13 passed) |
| Control: unaffected case9 seed 2026 re-run from the current core | Reproduces `results/reviewer_protocol_v2/raw_npz/case9_2026.npz` within tolerance (no differing arrays) |
| State against PYPOWER (nominal and four outage states, all cases) | DONE, `state_validation.csv`, all valid |
| v2 protocol re-run, case118, seeds 2026-2030, 10 sequences per cell | DONE, `raw_npz/`, `historical_vs_corrected_v2.csv`, `COMPARISON.md` |
| Matched-FPR, measurement-set and attack case118 files | Already produced from the corrected state, `provenance_case118.csv` |
| Weight sensitivity | `weight_sensitivity_independent/` uses the matched-FPR files above and is valid; `weight_sensitivity/` and `component_contribution/` use v2 data and their case118 rows are superseded |
| Flat-start protocol (Tables VI, Fig. 8 of the revision) | DONE, `flat_start_protocol_k2.csv` |

An earlier version of this file listed `matched_fpr/raw_npz/case118_*` as superseded because no regeneration was recorded. That was checked:
sequences were regenerated from both states with the recorded random streams. The committed files agree with the corrected state to
5e-8 (float32 precision) and differ from the historical state by 1e-2, for every seed and every experiment. `matched_fpr.py` never used
`core._nominal_state`; it calls `xmon_ext.nominal_state`, which references all angles to bus 1 (see commit 8d741ab).

## What was wrong

`_nominal_state` returned `va[1:]` without subtracting the solved bus-1 angle, while `compute_h_x` fixes
`theta_1 = 0`. The two agree only when bus 1 is the slack bus. Cases 9, 14 and 30 have bus 1 as slack, so they are
unaffected. In case118 the slack is bus 69 and bus 1 sits at 10.9727°. The reconstructed state was therefore not a
power-flow solution: the bus-1 active injection was −5.738 p.u. instead of −0.510 p.u. The maximum active-power error
was 5.23 p.u.; the repaired state gives 0.0.

## Superseded evidence (kept unchanged as history, scientifically invalid for case118)

- `results/reviewer_protocol_v2/raw_npz/case118_*.npz` and the case118 rows of its tables.
- Case118 rows of `results/reviewer_response/weight_sensitivity/` and `component_contribution/` as first committed.
- The submitted manuscript's 118-bus numbers.

Cases 9, 14 and 30 are not affected by the defect. Their historical results stand, subject to the other audits.

## Reproduction

```
bash results/reviewer_response/reference_angle_repair/scripts/run_case118_corrected.sh
```

Each run calls `results/reviewer_protocol_v2/scripts/run_v2.py case118 SEED OUT 10` with the same
seeds and sequence count as the frozen v2 protocol, so the random streams are identical and only the state
reference differs. Each seed takes roughly 30–40 minutes on the development machine.
