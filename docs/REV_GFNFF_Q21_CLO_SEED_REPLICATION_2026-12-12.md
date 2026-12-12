# RWP-Q Q21: Cl-O formations of skip_h, seed replication of Q19 M4 (Dec 12, 2026)
AI-generated, machine-run only, not reviewed. Measurement only, no source change, no rebuild. Scripts and small results in `test_cases/revgfnff_q21/`
(`PREREG.md` written before any run, `run_q21.sh`, `q21_analyse.py`, `q21_analyse.out`, `q21_results.json`; run directories `runs_*` not for commit).

## Question
Q19 M4 (docs/REV_GFNFF_Q19_SKIP_H_MD_2026-12-25.md): Cl-O formations of `cl_w30` 2000 K NVT, sum over 3 seeds (42-44), B0 = 1, B0Xh = 4. Real or seed scatter?

## Setup (as pre-registered)
Binary `release_m/curcuma`, md5 796ddf660ede3aa834854cac2c970c3a before and after. Arms B0 and B0Xh (B0 + `rev_well_tail_match_skip_h true`) with
`q19_nvt_clw.py`, cl_w30 (q -1), 2000 K NVT, 2 ps, otherwise Q19 part d. 30 new seeds 100-129, the same seeds in both arms (n = 30 pairs, 60 runs,
1 thread each, 6 at once). Cl-O formations = master `begin` of Cl-O pairs (`q12_events.analyse`, as Q19; reproduces Q19 for seeds 42-44: B0 0/1/0, B0Xh 2/0/2).

## Result (n = 30 seeds per arm)
| | B0 | B0Xh |
|---|---|---|
| Cl-O formations, sum | 34 | 28 |
| mean / median / max per run | 1.13 / 1 / 7 | 0.93 / 1 / 5 |
| runs with >= 1 formation | 17 of 30 | 16 of 30 |
| collapse (flag as Q19) | 1 of 30 (seed 127, t_end 1.923 ps) | 0 of 30 |
| react rebuilds per run, median (mean) | 305.5 (345.9) | 277.0 (339.4) |
| sum abs(dE_jump) per run, median (mean), kcal/mol | 17.7 (43.9) | 21.4 (46.0) |
| sum dE_jump (signed) per run, median (mean), kcal/mol | 1.6 (17.9) | 2.6 (15.7) |

Paired difference d = B0Xh - B0 per seed: 9 seeds positive, 13 negative, 8 ties. Mean d = -0.20, bootstrap 95% CI [-0.90, +0.47]
(percentile, 20000 resamples of the 30 pairs, `default_rng(1)`). Exact two-sided sign test p = 0.52 (n = 22 untied), exact signed-rank test p = 0.58.
Paired median difference of rebuilds +2.5, of sum abs(dE_jump) +2.3 kcal/mol (n = 30), i.e. no doubling of the rebuild jumps as in Q19 (135.7 vs 269.5 over 6 runs).
Trajectories of the two arms differ from some csv row on in 30 of 30 seeds (the switch acts in every run; first-difference time not interpreted).

## Verdict by the pre-registered rule
Upper 95% bound of mean d = +0.47 <= 1.0 and collapses B0Xh (0) <= B0 (1): **B0Xh is "not worse"**. The Q19 M4 difference (1 vs 4 in 3 runs) is within seed scatter:
the 30-seed totals are 34 vs 28, the per-seed spread (0 to 7) is larger than any arm difference.

## Limits and caveats
- Statement applies to cl_w30 2000 K NVT with these settings only (n = 30 seeds); h3o_w30, other temperatures and solutes not run.
- The CI is compatible with a difference of up to +0.47 formations per run (+47 % of the B0 mean 1.13) and down to -0.90; a small harm is not excluded.
- The Q19 B0 count (1 in 3 runs, 0.33 per run) lies at the low end of the replication distribution of B0 (mean 1.13); Q19 B0 was a low draw, which created M4.
- Cl-O formation counts are master begin events, not completed or surviving bonds; the Q19 note that formations can complete and break again applies.
- "Divergence" is reported as the collapse flag only; the one B0 collapse (seed 127) has no B0Xh counterpart event.
- No late changes to criteria or analysis (one implementation detail: scipy was not installed, the exact sign and signed-rank tests were coded in `q21_analyse.py`).
- Human production testing of skip_h is pending; the preset decision stays with the operator.
