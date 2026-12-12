# Q21 pre-registration (written before any run of this study; date Dec 12, 2026)
Question: is M4 of Q19 (Cl-O formations, B0 1 vs B0Xh 4, sum over 3 runs, n = 3 seeds) real or seed scatter?
- Binary: release_m/curcuma, md5 796ddf660ede3aa834854cac2c970c3a before and after (not rebuilt).
- Arms: B0 and B0Xh of `test_cases/revgfnff_q19/q19_nvt_clw.py` (B0 = react_contact_window_pair true + _skip F-H + react_corner_consistent true
  + react_undo_energy_consistent true; B0Xh = B0 + rev_well_tail_match_skip_h true). Protocol, start structure (cl_w30, q -1, 2000 K NVT, 2 ps)
  and all other settings exactly as Q19 part d. 30 new seeds 100-129 per arm, same seeds in both arms (n = 30 pairs). 1 thread per run, <= 6 runs at once.
- Metrics per run: Cl-O formations (q12_events.analyse, master 'begin' of Cl-O pairs, as Q19); collapse (q13/q5 flag: rc != 0, NaN, t_end < 2 ps, d < 0.5 A);
  sum of react rebuild dE_jump (signed and abs, kcal/mol, as q9_nvt.py). Informational: first csv row where Epot of B0Xh differs from B0 (same seed).
- Tests on Cl-O formations per seed, d = B0Xh - B0: paired sign test (ties dropped, two-sided exact), Wilcoxon signed-rank (two-sided, zero differences dropped,
  scipy exact/normal as scipy chooses), mean of d with bootstrap 95% CI (percentile, numpy default_rng(1), 20000 resamples of the 30 pairs).
  Also reported: median, max, share of runs with >= 1 formation per arm; total sums.
- Success rule (fixed now): B0Xh counts as "not worse" if the upper 95% bound of mean(d) <= 1.0 Cl-O formation per run AND collapses in B0Xh <= collapses in B0.
  Otherwise "worse". The p-values are reported, not part of the rule.
- Runs that fail to start or abort count as collapse; they stay in the Cl-O statistics with the formations logged up to the abort and are named.
- Late decisions, if any, are listed in the report as such; criteria are not changed after seeing results.
