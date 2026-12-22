# Reviewer comment to evidence mapping (manuscript 2081876)

Base: `reviewer-protocol-v2` at f44ec91 (CI green, run 50781210049). Local tag `reviewer-protocol-v2-verified`
points at f44ec91 and is NOT published to the remote. Sources: Frontiers review pages
(Reviewer 2 report 18 Dec 2026, Reviewer 3 report 19 Dec 2026, both "Major revision").

Status key: **Addressed-v2** = answered by the v2 protocol outputs; **Partial** = v2 helps but the
reviewer request is not fully met; **Limitation** = experiment not performed, must be stated as
future work; **Decision** = needs the authors' input before text is written.

## Reviewer 2

| # | Comment (short) | Status | Evidence / action |
|---|---|---|---|
| R2-1 | Missing literature: Kurt et al. TIFS 2019; distributed quickest detection TIFS 2018; Huang 2016; Ashok 2018; Manandhar 2014; Cooper et al. 2023. Include one as baseline. | Partial | Records must be verified before citing. Earlier search verified Kurt 2019, Huang 2016, Manandhar 2014 and Cooper 2023; Ashok 2018 and the distributed TIFS 2018 paper were NOT verified. No faithful baseline from the cited methods is implemented. Existing baselines: EWMA and 10-cycle window on NIS (v2). Decision: accept a stated limitation for the unimplemented baseline. |
| R2-2 | Benign data (i.i.d.) inconsistent with EKF random walk; NIS/m 1.4-1.5 in old Table XIV. | Addressed-v2 | v2 benign process is the matched random walk. Benign NIS/m means over seeds: case118 1.0020, case14 1.0014, case30 1.0011, case9 0.9981 (`tables/v2_benign.csv`). Old Tables V-XIII must be replaced in the main text. |
| R2-3 | Flat start every 60 cycles; calibration on transient; onset experiment should be main protocol. | Addressed-v2 | 50-cycle warm-up, 200 monitored cycles, onsets 40/60/80, calibration on 24 converged benign sequences (`tables/v2_onset.csv`). |
| R2-4a | Voltage-scale changes the state before h(x) — operating-point change, not attack; need benign runs with such changes. | Addressed-v2 (as a control) | `benign_load` control uses the same voltage-scale change. K2 flags it in 100% of sequences at all tiers (`tables/v2_control.csv`). The manuscript must state this is operating-point sensitivity, not attack evidence. |
| R2-4b | "Drift" redrawn every cycle; need growing bias. | Addressed-v2 | `ramp_bias`: additive bias growing by slope x (k - onset + 1). |
| R2-4c | Additive FDIA offset ignores h(x); recall 0.996 says little. | Partial | v2 `stealth_fdia` is z = h(x + c), c ~ N(0, amp), per state. It is still a single constant shift, not an adversarially optimized attack. State as limitation. |
| R2-4d | Outage power flow not re-solved. | Addressed-v2 | `outage`: impedance scaled by 1/(1-f), power flow re-solved with pypower `runpf`, state shifted, measurements use outage Ybus. |
| R2-4e | Mixed severity tiers in one sequence. | Addressed-v2 | One constant tier per sequence (`tables/v2_detection.csv`). |
| R2-5 | 4 ms interval is PMU-like, not SCADA; jitter detector rarely fires; K=2 is effectively NIS AND CUSUM. | Limitation (+ evidence) | v2 JIT detects timing only at tiers >= 1 (case118 tier 1: 0.74 adj; K2 tier 2 adj 0.49). No seconds-scale SCADA timing was run. The claim "K=2 is NIS AND CUSUM" must be checked: v2 K2 is majority of NIS, CUSUM, JIT, so the JIT vote matters when NIS and CUSUM disagree. Verify before writing. |
| R2-6 | Measurement set: V, P, Q at all buses; no branch flows; redundancy ~1.5; check observability. | Limitation | Not run. Observability was not checked numerically in v2. State as limitation; do not claim it. |
| R2-7a | Precision/F1 misleading at high attack prevalence. | Addressed-v2 | v2 reports no precision/F1. Remove from main text; use detection probability, delay, FA per 1000 cycles. |
| R2-7b | Per-cycle metrics correlated; sequence-level first. | Addressed-v2 | v2 main metrics are sequence-level (detect_prob, adjusted, delay). |
| R2-7c | McNemar assumes independent pairs. | Addressed-v2 | v2 has no McNemar test. Remove McNemar text. |
| R2-7d | One operating point per network; five seeds vary only noise. | Limitation | Not run. State as limitation (also R3-2). |
| R2-7e | Composite weights (0.5/0.3/0.2) and leaky threshold mu+3sigma need justification or sensitivity check. | Limitation | No sensitivity analysis was run. State the weights as fixed design choices; sensitivity analysis is future work. |
| R2-8 | Quorum does no better than leaky accumulator; timing adds little; EWMA/window match CUSUM. | Addressed-v2 (findings) | See Results below. Rewrite title/abstract claims. |
| R2-min-9 | Abstract CUSUM recall 0.5892 is matched-threshold, fixed threshold 0.5256 (old Table XVII). | Addressed-v2 (rewrite) | v1 numbers are obsolete. Recompute recall per v2 tables; state which threshold is used. |
| R2-min-10 | Quorum 65.0% vs sequential 64.4% ordering. | Addressed-v2 (rewrite) | Old statement; rewrite from v2 numbers. |
| R2-min-11 | Typos (lines 583-584, 592, 543, 645). | Addressed by rewrite | Typos are in the old text; re-check all new text. |
| R2-min-12 | K=2 F1 range inconsistent. | Addressed by removal | F1 removed (see R2-7a). |
| R2-min-13 | Table XX minus signs. | Addressed by rewrite | Old table; regenerate from v2 CSVs. |
| R2-min-14 | Author information differs (IISc affiliation, CRediT, "Funding acquisition" with no funding). | **Decision** | See Decisions below. |
| R2-min-15 | Reference [1] second author; loosely related conference citations; Table I "Not stated" for [37]. | **Decision + verification** | Needs reference verification before any change. |
| R2-min-16 | Text reads like a reply to reviewers; repeated caveats. | Addressed by rewrite | Edit for concision. |

## Reviewer 3

| # | Comment (short) | Status | Evidence / action |
|---|---|---|---|
| R3-1 | Clarify new contribution beyond NIS, CUSUM and fusion comparison. | Partial | Contribution is a controlled empirical comparison under the v2 protocol. Must not claim a new algorithm. |
| R3-2 | One operating point per network; vary loading/generation. | Limitation | Not run. |
| R3-3 | Coordinated, sparse, stealthy FDIA. | Limitation | Not run. v2 has one constant-shift stealth class only. |
| R3-4 | When is fusion preferable vs standalone or leaky accumulator? | Addressed-v2 | Use v2 results: K2 not consistently better; stealth tier 0 NIS adj 0.384 vs K2 0.012 (case118); timing tier 2 K2 adj 0.486 vs LEAKY 1.0 and JIT 1.0. |
| R3-5 | Matched-threshold detectors have different realized FPR; compare at matched FPR; independent conditions. | Partial | v2 matched-FPR table exists but thresholds are in-sample per seed, so recall is optimistic. Independent conditions were not run. |
| R3-6 | Figures 1 and 3 readability; consistent figure formatting. | Partial | Figures 1 and 3 drafts exist in `/home/claude/work/figs/` as draw.io + PNG/PDF/SVG. Not yet re-checked at column width. Figure 2 and results figures not rebuilt. |

## Decisions needed from the authors (blocking for the manuscript text)

1. **Author list and affiliations.** The submission PDF lists "Burhan U. Abdullah (IISc Bengaluru and SRM NCR), Suman L. Dhar (Sharda University), Nora Yusma b. Yusoff (UNITEN)". The Frontiers page lists "Burhan U Din Abdullah, Suman Lata Dhar and Nora Yusma bte Mohamed Yusoff". Reviewer 2 says the submission form and manuscript disagree. Which spelling, affiliation and CRediT roles are correct? Not changed until confirmed.
2. **Funding statement.** Reviewer 2 says "Funding acquisition" is declared with no funding reported. Confirm whether any funding applies; otherwise the statement is removed.
3. **Main-text structure.** Reviewer 2 asks that v2 be the main protocol. Proposed: v2 becomes Section IV results; old protocol results move to a supplementary or are removed. Confirm.
4. **Reference verification.** Ashok 2018 and the distributed TIFS 2018 paper could not be verified in an earlier search. Confirm whether to keep searching, or cite only verified records and state the rest as not verified.
5. **Unrequested experiments.** Not run: multiple operating points, SCADA-scale timing, branch flows/partial injection, coordinated/sparse attacks, composite-weight sensitivity. These will be stated as future work, not performed, unless you ask to run them.

## Not yet done (per brief)

- Manuscript source: the submission PDF (45 pages) is the base; the revised DOCX/PDF in uploads predates v2 and is not used as the base without your confirmation.
- No DOCX/PDF, yellow highlights, clean version, response letter, or page/line references have been produced. Page and line numbers can only be given after the PDF is generated.
