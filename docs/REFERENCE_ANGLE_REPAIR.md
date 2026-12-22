# Reference-angle repair (118-bus case)

**Defect.** `core/data_pipeline.py::_nominal_state` returned `va[1:]`, while `core/grid_topology.py::compute_h_x`
fixes `theta_1 = 0`. The two agree only if the solved bus-1 angle is zero. Bus 1 is the slack bus in cases 9, 14 and 30
(angle 0). In case118 the slack is bus 69 and the solved bus-1 angle is 10.9727 deg, so the reconstructed state was not a
power-flow solution: the bus-1 active injection was -5.738 p.u. instead of -0.510 p.u. (error 5.228 p.u.).

**Repair.** `_nominal_state` now returns `va[1:] - va[0]`. Detector and estimator code are unchanged.

**Tests.** `tests/test_reference_angle.py` checks, for all four cases, the angle differences, voltages, P and Q schedule and
complex-power balance, and reproduces the historical defect.

**Affected evidence.** Every case118 number produced before the repair: the submitted manuscript and
`results/reviewer_protocol_v2` (`raw_npz/case118_*.npz` and the case118 rows of its tables), and the case118 rows of
`results/reviewer_response/weight_sensitivity` and `component_contribution` as first committed. These files are kept unchanged
as history and are SUPERSEDED for case118. Cases 9, 14 and 30 are not affected.

**Corrected evidence.** `results/reviewer_response/reference_angle_repair/` repeats the v2 case118 runs from the corrected state
with identical random streams. All matched-FPR, measurement-set, operating-point, SCADA and attack experiments use the corrected state.
