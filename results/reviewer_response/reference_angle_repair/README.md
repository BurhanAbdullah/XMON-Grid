# Corrected case118 evidence (reference-angle repair)

## Status

| Item | State |
|---|---|
| Defect and repair in `core/data_pipeline.py::_nominal_state` | Fixed in commit `9aeeee5`; regression tests `tests/test_reference_angle.py` (13 passed) |
| Control: unaffected case9 seed 2026 re-run from the current core | Reproduces `results/reviewer_protocol_v2/raw_npz/case9_2026.npz` within tolerance (no differing arrays) |
| v2 protocol re-run, case118, seeds 2026–2030, 10 sequences per cell | RUNNING (see `raw_npz/run_log.txt`); written only to `raw_npz/` here |
| Matched-FPR case118 re-run from the corrected core | NOT DONE |
| Measurement-set, operating-point, SCADA, attack and weight-sensitivity case118 re-runs | NOT DONE |

No corrected case118 result should be cited until its row above reads DONE and its tables are verified.

## What was wrong

`_nominal_state` returned `va[1:]` without subtracting the solved bus-1 angle, while `compute_h_x` fixes
`theta_1 = 0`. The two agree only when bus 1 is the slack bus. Cases 9, 14 and 30 have bus 1 as slack, so they are
unaffected. In case118 the slack is bus 69 and bus 1 sits at 10.9727°. The reconstructed state was therefore not a
power-flow solution: the bus-1 active injection was −5.738 p.u. instead of −0.510 p.u. The maximum active-power error
was 5.23 p.u.; the repaired state gives 0.0.

## Superseded evidence (kept unchanged as history, scientifically invalid for case118)

- `results/reviewer_protocol_v2/raw_npz/case118_*.npz` and the case118 rows of its tables.
- `results/reviewer_response/matched_fpr/raw_npz/case118_*` (committed in `8d741ab` and `dbeb91f`). Both
  commits predate or straddle the repair, and no regeneration from the corrected core is recorded.
- Case118 rows of `results/reviewer_response/weight_sensitivity*` and `component_contribution*` as first committed.
- The submitted manuscript's 118-bus numbers.

Cases 9, 14 and 30 are not affected by the defect. Their historical results stand, subject to the other audits.

## Reproduction

```
bash results/reviewer_response/reference_angle_repair/scripts/run_case118_corrected.sh
```

Each run calls `results/reviewer_protocol_v2/scripts/run_v2.py case118 SEED OUT 10` with the same
seeds and sequence count as the frozen v2 protocol, so the random streams are identical and only the state
reference differs. Each seed takes roughly 30–40 minutes on the development machine.
