#!/usr/bin/env python3
"""Which starting state produced the committed case118 raw files? Regenerates the first two sequences of a stream from the corrected and from the
historical (va[1:]) state with the recorded random stream and compares the NIS with the committed file."""
import os
import numpy as np, pandas as pd
import xmon_ext as X, sequences as S
from reference_angle_repair import raw_state
RR = os.path.join(X.REPO, "results", "reviewer_response"); cd = X.get_ieee_case_data("case118"); net = X.Net("case118")
ST = {"corrected": raw_state(cd, "corrected"), "historical": raw_state(cd, "historical")}; rows = []
for seed in X.SEEDS:
    f = lambda d, n: dict(np.load(os.path.join(RR, d, "raw_npz", n)))
    for name, exp, stream, first, ref in (("matched_fpr calibration", 41, 0, 50, f("matched_fpr", f"case118_{seed}_cal.npz")["cal_nis"]), ("matched_fpr benign evaluation", 41, 2, 50, f("matched_fpr", f"case118_{seed}_eval.npz")["ben_nis"]),
                                          ("measurement_sets M1 calibration", 42, 0, 40, f("measurement_sets", f"case118_{seed}.npz")["M1_full_injection|cal_nis"]), ("coordinated_attacks calibration", 45, 0, 10, f("coordinated_attacks", f"case118_{seed}.npz")["cal|nis"])):
        r = dict(file=name, seed=seed)
        for k, x in ST.items():
            Z, _ = S.generate(net, X.rng_for(exp, "case118", seed, stream), "benign", 0, X.pseudo_onset(first), x); y = X.run_nis(net, Z[:2]); r["max_rel_difference_" + k] = float((abs(y - ref[:2]) / ref[:2]).max())
        r["produced_from"] = "corrected" if r["max_rel_difference_corrected"] < 1e-5 < r["max_rel_difference_historical"] else "UNCLEAR"; rows.append(r)
E = pd.DataFrame(rows); E.to_csv(os.path.join(RR, "reference_angle_repair", "provenance_case118.csv"), index=False, float_format="%.3g"); print(E.to_string())
