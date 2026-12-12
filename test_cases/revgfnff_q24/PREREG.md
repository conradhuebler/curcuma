# Q24 pre-registration (written before any run of this study; date Dec 12, 2026)
Question: are M2 (r(N-C) max <= 1.7 A) and M3 (NVE drift, tolerance 0.3 kcal/mol/ps) of V1a + skip_h in Q19 (M2 5/6, 1.711 A at 1000 K s42;
M3 +0.47 on amide_w30, n = 3) real deficits or seed scatter?
- Binary: `release_m/curcuma`, md5 cce56f08ecf0556a408a1a846179e1ec before and after (read only, not rebuilt). Default preset b2 sets
  `rev_well_tail_match_skip_h true` (Q23), so no skip_h flag is passed.
- Arm A = B0 (react_contact_window_pair true, _skip F-H, react_corner_consistent true, react_undo_energy_consistent true) + b2 (skip_h via preset).
  Arm B = A + V1a (rev_anion_hyb_protonated true, rev_anion_hyb_elements N,P). Same Q7 BASE flags, wall, dt, thermostat as Q19 (`q19_md.py`, arms
  B0 and V1a of `q13_md.py`; the explicit-skip_h arms of Q19 are NOT used). Same seed in both arms (paired).
- Pre-run check (not outcome-relevant): one arm-A run (800 K, seed 100) repeated with explicit `-gfnff.rev_well_tail_match_skip_h true`; csv must be bitwise equal.
- At most 8 runs at the same time, 1 thread each. Collapse/NaN/abort runs are counted, not discarded.

## M2-rep (part a of Q19)
CH3NH- + 25 H2O (`mamide_w25`, q -1), NVT csvr 10 fs, 2 ps, dt 0.25 fs, Maxwell start, verbosity 2, 800 K and 1000 K, seeds 100-129 (n = 30 per
temperature and arm, 120 runs).
Metrics per run: r(N-C) max over the 10 fs trajectory frames (atoms 1,2; `q19_analyse.geo`); plan changes split heavy / N...H-O / other H (`q19_analyse.classify`), largest |dE_jump|.
A collapsed run (rc != 0, NaN, t_end < 2 ps, dmin < 0.5 A) counts as NOT <= 1.7 A; its r max is taken from the frames written. Dissociation = r(N-C) max > 3 A.
Per arm and temperature: share <= 1.7 A with Wilson 95% interval; paired difference B - A of the per-seed indicator (<= 1.7 A), bootstrap 95% CI
(percentile, numpy default_rng(1), 20000 resamples of the 30 pairs); also paired mean of r max difference (information).
**Rule (fixed now):** V1a (arm B) meets M2 if, at EACH temperature, (i) share <= 1.7 A in arm B >= 28/30, AND (ii) 0 dissociations (> 3 A) in arm B,
AND (iii) lower CI bound of the share difference B - A > -0.15. Otherwise "M2 not met" (the failing clause is named).

## M3-rep (part c of Q19)
NVE systems `amide_w30` and `mamide_w25` (both q -1), Q13 protocol (20 fs csvr 800 K, then 1 ps NVE, dt 0.25 fs), verbosity 2, seeds 100-109 (n = 10 per
system and arm, 40 runs).
Metrics per run: drift = slope of linear fit of Etot (kcal/mol/ps, `q13_md.analyse`), |drift|; S_master = sum of |dE_jump| of the `REACT rebuild` lines (Q21
pattern, kcal/mol) and number of rebuilds; S_plan = sum |dE_jump| of the FRAGENS plan changes (`plan_dEjump_abs`, information).
Per system: paired d_s = |drift_B| - |drift_A| per seed; mean d with bootstrap 95% CI (same bootstrap as above, 10 pairs); Q19-style |median drift B| - |median drift A|
(information). Paired difference of S_master (B - A) with the same bootstrap. Correlation |drift| vs S_master (Spearman and Pearson), pooled over both arms
per system (n = 20), and for the paired differences (n = 10).
**Rule (fixed now):** M3 met for a system if the upper CI bound of mean d <= 0.3 kcal/mol/ps; otherwise "M3 not met". If the rebuild sum explains the drift
(Spearman |rho| >= 0.7 pooled per system AND the S difference has the same sign as the drift difference), this is named as the explanation and marked as
non-isolated (correlation, no intervention). Q19 per-system cell n = 3 vs now n = 10.
- Criteria are not changed after the results. Late decisions are listed as such in the report.
