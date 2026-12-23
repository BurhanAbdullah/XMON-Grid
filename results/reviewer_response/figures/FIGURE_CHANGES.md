# Figure changes, by number

All 17 figures of the submission are kept with their numbers. No figure was added or removed.

| Figure | Style | Data |
|---|---|---|
| 1 | larger type, spacing (R3-6); calibration box text names the matched thresholds | not applicable |
| 2 | nothing | nothing |
| 3 | larger type, spacing (R3-6); box text describes the revised onset protocol; panel (a) title no longer says "only" | not applicable |
| 4 | F1-score bars removed (R2-7a) | onset protocol, one value per sequence, corrected 118-bus state |
| 5 | axis limits of (a) widened to fit the data | same as 4, five seeds |
| 6 | panel (b) shows recall and false-positive rate against the threshold instead of precision-recall (R2-7a) | same as 4, maximum of the composite score per sequence |
| 7 | F1-score bars removed (R2-7a); label N=360 | same as 4 |
| 8 | nothing | 118-bus row recomputed from the corrected state; other rows unchanged |
| 9 | nothing; label N=160; two class names | same as 4 |
| 10 | nothing | same as 4 |
| 11 | panel (a) shows recall instead of the F1-score (R2-7a) | same as 4; configuration F uses the per-case threshold |
| 12 | nothing | same as 4 |
| 13 | nothing; two class names | onset protocol, post-onset recall per cycle |
| 14 | F1-score curves removed (R2-7a) | nothing (9-bus case, not affected) |
| 15 | nothing | 118-bus panel recomputed from the corrected state; other panels unchanged |
| 16 | none | `Fig_latency.png`, unchanged from branch `paper-revision-20261123`: the stored five-repetition run (`inputs/latency_repeated.csv`). The submitted values (176.6 ms for case118) could not be traced to a stored file. |
| 17 | nothing | nothing |

Figures 4 to 15 use the original scripts (`make_paper_figures.py`, `make_revision_figures.py` from branch `paper-revision-20261123`) with the
inputs in `inputs/`, written by `figure_inputs.py`. Figure 14: `inputs/exp3_exp5_current.csv`, copied unchanged from that branch; Figure 16: `inputs/latency_repeated.csv` and `inputs/latency_hardware.csv`, copied unchanged from that branch; Figure 17: `results/paper_final_verified_20260908/current_physical_sanity.csv`. Figures 1 and 3: `make_diagrams.py` (also writes the .drawio files).
