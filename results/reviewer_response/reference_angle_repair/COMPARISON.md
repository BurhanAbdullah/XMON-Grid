# Case118: corrected state against the superseded v2 runs

Same protocol (`reviewer_protocol_v2`, onset experiment, default thresholds), same random streams, five seeds, 10 sequences per class and tier. Only the
starting state and, for the outage, the post-outage state differ. `v2_historical_2026.npz` reproduces the committed v2 file to 6e-8, so the driver is equivalent.

| Class | Largest change in detection probability | Reading |
|---|---|---|
| outage | -0.60 (LEAKY, tier 1), -0.54 (K2), -0.44 (CUSUM), -0.22 (WINDOW), -0.20 (EWMA), -0.02 (NIS) | The historical state overstated outage detection. It was 1.00 for every detector except the timing monitor. |
| ramp_bias | -0.06 (LEAKY, tier 1) | one of 50 sequences is 0.02 |
| timing | +0.06 (EWMA, tier 3) | same |
| stealth_fdia | +0.04 | same |
| voltage_scale, benign_load | 0.00, -0.02 | unchanged |

False-alarm probabilities per benign sequence change by at most 0.034 (EWMA). The benign NIS/m is 1.002 with the corrected state.
The v2 files are not edited. Full tables: `historical_vs_corrected_v2.csv`, `historical_vs_corrected_v2_per_seed.csv`; state checks: `state_validation.csv`.
Tier numbers here start at 1; the CSV files start at 0.
