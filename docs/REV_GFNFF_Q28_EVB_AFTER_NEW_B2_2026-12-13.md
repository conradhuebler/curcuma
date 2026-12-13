# RWP-Q Q28: tests 21/22 after the new b2, EVB under a fixed old b2, h table refit (Dec 13, 2026)
AI-generated (Claude Opus), not reviewed. Test-script change by operator decision (Q27 section 4, points 1 and 3); otherwise
measurement and offline fit only, no source change. Pre-registration `test_cases/revgfnff_q28/PREREG.md` (written after the
Part A ctest runs and before every Q28 calculation); scripts `q28_2a.py`, `q28_2b.py`, outputs `q28_2a.out`, `q28_2b.out`,
`q28_2a_summary.json`, `q28_2b_summary.json`, `ctest_21_22.out`, `ctest_cli_gfnff.out` (run directories `runs_*`, the cache
`q28_2a_cache.json` not for commit). Binary `release_m/curcuma` md5 cce56f08 (`binary_md5.txt`), not rebuilt; `release_m` was
re-configured (`cmake .`, no build) so that ctest picks up the edited scripts. OLD = `-gfnff.rev_well_tail_match_skip_h false`
(b2 of Dec 6 - Dec 12), NEW = default preset. Energies kcal/mol (kJ/mol in brackets); I = (err_fwd + err_rev)/2 vs DLPNO-CCSD(T).

**Answer (plain).** Tests 21 and 22 are adapted and pass. The EVB numbers of stage 2 reproduce bitwise once the old b2 is
fixed by the flag, so they hold only under `-gfnff.rev_well_tail_match_skip_h false`. A refit of the element h table on the
new-b2 diabats is overfitting by the pre-registered rule: in-sample I MAD 8.27 (34.6 kJ/mol), leave-one-out 14.44 (60.4),
ratio 1.74 > 1.5, and the LOO value is no better than the stale built-in table (14.43). Every out-of-sample EVB number stays
above Marcus linear additivity (4.3, n = 14). The built-in table is not changed.

## 1. Part A: tests (operator decision, implemented)
- `cli_gfnff_21` runs on the default preset. Check 3 (|E_A - E_B| > 5) is replaced by (3a) "E_A(NEW) > E_A(OLD) and E_B(NEW) ==
  E_B(OLD) bitwise" with two extra OLD single points, and (3b) an INFO line with the gap as a measured value. Result: E_A NEW - OLD
  +20.531 (+85.90 kJ/mol), E_B difference 0; gap -1.959 (NEW) / -22.490 (OLD), as recorded in Q27. Checks 8 (+83.12) and 9
  (+47.86) unchanged in text, pass; all FD gates <= 9.4e-9 Eh/A.
- `cli_gfnff_22` carries `-gfnff.rev_well_tail_match_skip_h false` in every run; comment in the script and note in
  [REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md](REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md) (h table belongs to the old b2, Q27 measured
  I MAD 9.53 -> 14.43, n = 14). Complex check now prints E_A - E_B +64.884, the OLD value of Q27.
- ctest with `CURCUMA=release_m/curcuma`: `cli_gfnff_2[12]` 2/2 passed; `cli_gfnff_` 44/44 passed (`cli_gfnff_10_gpu_eeq_scope_flags`
  skipped, no GPU plugin). The two known failures (`structinv_formic_acid_water_proton_transfer_ts_gfnff`, `cli_simplemd_18`) are
  outside this selection and were not run.

## 2. 2a: EVB under the fixed old b2
- Full OLD arm of Q27 M2/M3 recomputed with the flag, fresh cache: 690 single points (plain b2 183, diabats r023 A/B 2 x 169,
  coded EVB 169), 0 failed, 1704 parsed values, 0 differ from the Q27 OLD cache (exact equality of the parsed numbers).
- I MAD 9.53 (39.9 kJ/mol), fwd 27.63, rev 17.93 (n = 14); complex binding MAD 11.86 (49.6 kJ/mol, n = 33). Criterion R met.
- Statement: stage-2 EVB results hold only under `-gfnff.rev_well_tail_match_skip_h false`. Caveat found: the stage-2 scripts in
  `test_cases/revgfnff_q2b_evb/` (`q2b_diabats.ARGS`) do not carry the flag; rerun today they compute NEW-b2 numbers. Not changed
  (the Q27/Q28 scripts set it per arm, and `q27_m2.py` relies on `ARGS` being flag-free).

## 3. 2b: structure of the h table and refit
- Structure (code, `GFNFF::vbEvbBuild`): one entry (h, s0) per element Z of the attaching atom, H12 = sqrt(h_Nu h_X) g. This is an
  atom/element form and complies with the design rule. Limit of the data: in Q0 each attaching element occurs in one group only
  (C only as CN-, O as OH-, S as SH-), so element and group parameters cannot be told apart here.
- Element-pair form: the 14 asymmetric TS are 14 different pairs, n = 1 each: no statement (n < 3), not fitted.
- Element fit C2: 6 free h (F, Cl, Br, C, O, S; each element in 4-5 of the 14 TS), least squares on I, beta and s0 fixed; NEW-arm
  EVB-instance diabats and g from the Q27 cache. Code check of the offline model with the fitted table via
  `-gfnff.rev_vb_evb_table` on 69 structures: max |E_code - E_offline| 7.2e-8 Eh (criterion 1e-6), code I MAD 8.2742 = offline.

| table on NEW diabats (OLD row for comparison) | free par / fitted on | I MAD (n = 14) | I mean | fwd / rev MAD | complex binding MAD (n = 33) |
|---|---|---|---|---|---|
| built-in, OLD diabats (Q27, 2a) | 7 / 7 sym TS | 9.53 (39.9) | -4.12 | 27.63 / 17.93 | 11.86 (49.6) |
| built-in, NEW | 7 / 7 sym TS (old diabats) | 14.43 (60.4) | +7.42 | 30.15 / 15.52 | 10.80 (45.2) |
| sym-rule recalibration, NEW (Q27) | 7 / 7 sym TS | 11.38 (47.6) | -7.77 | 29.05 / 21.03 | 19.75 (82.6) |
| C2 element fit, in-sample | 6 / 14 asym TS | 8.27 (34.6) | +0.12 | 24.28 / 20.24 | 14.83 (62.0) |
| C2 element fit, leave-one-out | 6 / 13 asym TS each | 14.44 (60.4) | +0.11 | - | - |
| Marcus linear (reference numbers only) | 0 | 4.3 (18.0) | | | |

- Rows 1-3 are out-of-sample for the 14 TS (fitted on symmetric TS only); the comparable C2 number is the LOO value.
- Fitted h (kcal/mol) with the range over the 14 LOO refits: F 96.5 [77.0-112.1], Cl 36.4 [29.6-43.0], Br 52.4 [42.5-70.5],
  C 92.1 [80.4-110.5], O 68.6 [57.6-82.4], S 55.4 [39.0-65.1]; largest relative spread 0.53 (degeneracy rule not met).
- Largest LOO jumps: F_SH +13.2 -> +30.5, SH_CN -8.8 -> -19.9, F_Br -15.6 -> -27.7, OH_F +5.2 -> +14.6.
- Out of sample the C2 table loses the symmetric barriers (Br_Br +24.5, CN_CN -18.4, Cl_Cl +21.5, F_F +21.6; built-in NEW: +12.8,
  +24.5, +12.6, +23.5) and worsens complex binding 10.80 -> 14.83 (n = 33).
- Verdicts (rules of PREREG.md): overfitting met by both arms of the operator rule (LOO/in-sample 1.74 > 1.5; LOO 14.44 >= 14.43,
  the second arm by 0.01 only, the first carries the verdict alone). Benefit rule not met (LOO - 11.38 = +3.06). Against OLD
  built-in +4.91, against Marcus L +10.14.
- Prediction check: in-sample below 11.38 (yes), ratio 1.3-2 (1.74, yes), LOO above 4.3 (yes), binding not better than 10.80 (yes).

## 4. Limits, late decisions
- n = 14 TS, 6 elements, methyl SN2 only, gas phase, single points on r2SCAN-3c geometries, CPU only; LOO on 14 points is itself
  noisy (one TS moves the MAD by up to 1.2).
- Late decision: the code check ran on all 26 TS and 43 complexes of the table (69) instead of the 64 named in PREREG.md (the 5
  asymmetric iodine TS were added by the script); criterion unchanged.
- Counter-question "which measurement would refute overfitting?": LOO-MAD <= 12.4 (1.5 x 8.27) and < 14.43. Not present.
- Not done: element-pair or group forms (data too thin), new references, a refit of beta or s0 (fixed by the code), source change.
