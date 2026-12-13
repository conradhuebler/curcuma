# RWP-Q Q28 pre-registration: EVB stage 2 after the new preset b2 (written Dec 13, 2026, before any Q28 calculation)

AI-generated (Claude Opus), not reviewed. Measurement and offline evaluation only; no source change, no rebuild.
Binary `release_m/curcuma`, md5 cce56f08ecf0556a408a1a846179e1ec (checked before the first run, recorded again in the report).
Only the edited ctest scripts of tests 21/22 (Part A, operator decision) were run before this file was written; they compute
no EVB number on the Q0 set.

## Background (Q27, docs/REV_GFNFF_Q27_DIABAT_GAP_NEW_B2_2026-12-13.md)
- OLD = `-method revgfnff -gfnff.rev_well_tail_match_skip_h false` (b2 of Dec 6 - Dec 12); NEW = `-method revgfnff` (b2 incl. skip_h).
- Coded EVB (`-gfnff.rev_vb_evb true`, built-in h table), 14 asymmetric TS with DLPNO reference: I MAD 9.53 (OLD) -> 14.43 (NEW);
  complex binding MAD (n = 33) 11.86 -> 10.80. Offline stage-2 rule recalibrated on NEW (h_Z from the 7 symmetric TS): I MAD
  11.38, binding 19.75. Marcus linear (reference numbers only): I MAD 4.3 (n = 14).

## Structure of the built-in h table (checked in the code before this file)
- `GFNFF::vbEvbBuild()` (src/core/energy_calculators/ff_methods/gfnff_frag_charge.cpp): `std::map<int, pair<h, s0>>` keyed by the
  element number Z of the attaching atom; H12 = sqrt(h_Nu h_X) g(s), g = exp(-beta max/plain(...)) with beta 0.539 and
  s0_Nu + s0_X. Comment in the code: "Element entries, no group table (design rule)". So the form is per element (atom), combined
  by a geometric mean into the pair; it complies with the design rule.
- Data limit: in the Q0 set each attaching element occurs in exactly one group (C only as CN-, O only as OH-, S only as SH-), so
  these data cannot distinguish an element parameter from a group parameter. Stated in the report, not testable here.
- Element-pair form (one h_ab per pair): the 14 asymmetric TS are 14 different pairs, n = 1 each. Rule n < 3 -> no statement;
  a pair table would have 14 parameters for 14 points and no left-out prediction is possible. Not fitted; reported as
  "not decidable" by construction.

## 2a: EVB under a fixed old b2
- Recompute the full OLD arm of Q27 M2/M3 (plain b2 on 183 structures, stage-1b diabats r023 A/B and coded EVB on 169 structures,
  690 single points) with the flag given explicitly, same arguments as `q27_m2.py`, fresh cache `test_cases/revgfnff_q28/q28_2a_cache.json`,
  run directories `runs_2a/`, 8 worker threads, `-threads 1` each.
- Criterion R: "reproduced" if every energy (and every parsed EVB field) equals the Q27 OLD cache value exactly, and I MAD (n = 14)
  and complex binding MAD (n = 33) give 9.53 and 11.86. Then 2a is a documentation statement: EVB numbers of stage 2 hold only
  with `-gfnff.rev_well_tail_match_skip_h false`. Any difference is reported with its size and blocks the statement.

## 2b: h table recalibrated for the new b2 (element form)
- Data: NEW-arm EVB-instance diabats E_A, E_B and g per structure from the Q27 cache (`q27_m2_cache.json`, same binary; Q27 showed
  the EVB-instance diabats equal standalone diabats). Separated species and references as `q2b_evb.build` via `q27_m2.table`.
- Model: E_EVB = m - sqrt(d^2 + H12^2), H12 = sqrt(h_Nu h_X) g, beta and s0 fixed (code values), g from the code output.
- Free parameters: h_Z for the 6 elements in the 14 asymmetric TS (F, Cl, Br, C, O, S); 6 parameters vs n = 14. h_I, h_N, h_P keep
  their built-in values (no I/N/P in the 14 TS; none of the 33 complexes with reference contains I).
- Fit (C2): minimise sum over the training TS of I^2 (I = (err_fwd + err_rev)/2 vs DLPNO, kcal/mol), h_Z = |p|, plain Nelder-Mead
  (no scipy), starts from (a) built-in table, (b) NEW sym-rule values of Q27, (c) all 40, (d) all 100 kcal/mol; best objective kept.
- LOO: for each of the 14 TS refit on the other 13 (same starts), predict the left-out I. Every element occurs in >= 4 of the 14 TS,
  so each element keeps >= 3 training points.
- Reported, each with n: I MAD and mean, fwd and rev MAD (n = 14) for: OLD built-in (9.53), NEW built-in (14.43), NEW sym-rule
  recalibration (7 parameters from 7 symmetric TS, 0 asymmetric points), C2 in-sample, C2 LOO; Marcus L (4.3, n = 14) as the
  yardstick in every table. Out-of-sample checks of the C2 in-sample table: symmetric TS barrier errors (n = 7, 6 with DLPNO,
  I_I wB97X-3c) and complex binding MAD (n = 33). Fitted h_Z and their LOO spread (min-max over the 14 refits).
- Overfitting (operator rule, fixed): overfitting if LOO-MAD > 1.5 x in-sample MAD, or LOO-MAD >= 14.43 (built-in table under NEW).
- Benefit (added here, fixed before the runs): a recalibration "brings something" only if no overfitting and LOO-MAD is lower than
  the NEW sym-rule recalibration (11.38) by more than 0.5 kcal/mol (Q27 effect rule). Statements relative to OLD built-in (9.53)
  and Marcus L (4.3) are made with the same 0.5 rule; EVB is ahead of Marcus at the TS only if its LOO-MAD < 4.3 - 0.5.
- "Not decidable" if the fit is degenerate (an h_Z running to 0 or > 1000 kcal/mol in the full fit, or LOO h spread > 100 % of the
  full-fit value for some element); then reported as such.
- Code check of the offline model: run the code (NEW, `-gfnff.rev_vb_evb_table` with the C2 in-sample h in Eh, built-in s0) on the
  14 asymmetric TS, the 7 symmetric TS and the 43 complexes (`runs_2b/`). Agreement criterion: max |E_code - E_offline| <= 1e-6 Eh
  (g is printed with 6 decimals). If violated, the code numbers replace the offline ones and the difference is reported.

## Predictions (written before the runs)
- 2a: bitwise reproduction (same binary, same arguments; Q27 OLD already reproduced the Dec 5/6 numbers).
- 2b: in-sample I MAD clearly below 11.38 (6 parameters on 14 points); LOO-MAD above in-sample; expected ratio 1.3-2; LOO-MAD
  above Marcus L 4.3. Complex binding with the C2 table not better than 10.80.

## Not done without asking
New ORCA/DLPNO calculations, rebuilds, source changes (the built-in table stays as is), commits.
