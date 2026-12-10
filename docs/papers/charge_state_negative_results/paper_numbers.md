# Number sources of main.tex (Claude Generated, Dec 10, 2026)

Every number of the paper, where it stands and where it comes from. Abbreviations: Q2A = `docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md`
(line numbers as of Dec 10, 2026), DEC = `docs/REV_GFNFF_REACTANT_ERROR_DECOMPOSITION_2026-12-06.md`, Q1 = `docs/REV_GFNFF_Q1_HOLDOUT_2026-12-05.md`,
CSR = `docs/REV_GFNFF_CHARGE_STATE_REF.md`, EVB1 = `docs/REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md`, EVB2 = `docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md`,
Q5 = `docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md`, FE = `docs/REV_GFNFF_FABLE_REVIEW_ESP_2026-12-10.md`, D = `test_cases/revgfnff_q2b_evb/`.
"computed" = read off the JSON by `scripts/make_figdata.py` (printout `figures/data/check_values.txt`); no new calculation.

| number in the paper | where | source |
|---|---|---|
| 64 ions; 35 anions, 29 cations; per-element counts (Table 1) | abstract, Sec. 2, Table 1 | Q2A F1.4 table (l. 158-167); D/f14_species_table.json (64 entries) |
| 149 (C anion span, n = 7) | abstract, Sec. 3, Fig. 1 | Q2A F1.10 A' table "span err" C 149 (l. 478); computed from f14: 149.1 |
| 7 spans anions C 149, N 115, O 45, P 93, S 23 | Fig. 1 caption, Sec. 3 | Q2A l. 478-482 (149, 115, 45, 93, 23); computed f14 |
| cation spans C 95, N 42, O 76, P 29, S 46 | Fig. 1 caption, Sec. 3 | computed from f14 (94.6, 42.0, 75.7, 28.6, 45.6) |
| role means +954.7 / -998.9 | Fig. 1 caption | computed from f14 (mean err_b2 per role) |
| constant about +830 to +1160 (anions), -950 to -1050 (cations) | Sec. 2 Error | Q2A l. 153-154 |
| 28.5 (anion M0 LOO, n = 31), 24.6 (cation, n = 29) | abstract, Sec. 4, Tables, Fig. 4 | Q2A F1.5 table l. 191, 196; f15 `b2_anion_M0.loo_mad` 28.46, `b2_cation_M0.loo_mad` 24.58 |
| 121 vs 7 (NH2- -> (CH3)2N-), 48 vs 6 (OH- -> CH3O-) | abstract, Sec. 3, 5 | Q2A F1.11 l. 502, 509 (+121, +48; DLPNO +7, +6); f111 `series` 121.39/6.64, 48.41/5.81 |
| factors 18 and 8 | Sec. 5 | computed: 121.4/6.64, 48.4/5.81 |
| cation series: model +66 vs DLPNO +24 (N); last members +66..+75 vs +24..+40 | Sec. 3, Fig. 2 | computed from f14 (fig2_cation_*.dat): N 66.2/24.2, O 72.9/25.3, P 68.6/40.0, S 74.7/29.1 |
| 1.7 to 2.9 times (cation series) | Sec. 5 | computed: 68.6/40.0 = 1.7 ... 72.9/25.3 = 2.9 |
| anion series DLPNO -12 to +7, model +8 to +121 | Fig. 2 caption | computed from f14: DLPNO -11.7 ... +6.6; model +8.3 ... +121.4 |
| sd ratio 1.8 (anions, n = 31), 2.4 (cations, n = 29); cov > 0 in 10 groups | Sec. 3 | Q2A F1.10 A0 l. 469; f111 `sd_ratio` 1.80/2.41; f110 `A0` |
| 554-652 vs 75-83 (model EA of halogens) | Sec. 1 | DEC l. 84-85 |
| -141.5 vs +20.8 (F- + H2O) | Sec. 1 | CSR l. 14-15 |
| 69.1 (reaction MAD, n = 14) | Sec. 1 | Q1 table l. 39 |
| 58.8 vs 10.8 (P vs N, n = 18, 9 groups / 8 independent) | Sec. 1, Box 1 | DEC l. 44, 21-23 |
| nine offsets for eight differences | Sec. 1 | DEC l. 123-124 |
| ORCA 6.1.0, DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO, r2SCAN-3c | Sec. 2 | Q2A l. 101-102, 151-152; `_q0_orca/Q0_P9.md` header |
| 4 halide anions unpredicted; 31 + 29 predictable | Sec. 2 | Q2A l. 191, 196, 404 |
| 1000 to 20000 permutations | Sec. 2 | Q2A l. 209 (1000), 309 (2000), 456 (20000) |
| Coulomb span 66-104, bond 26-71, others <= 7 | Sec. 3, Fig. 3 | Q2A l. 478-484; f110 `aprime_summary` |
| r = +0.73 to +0.93 (bond vs error, C, N, P) | Sec. 3 | Q2A l. 485 |
| halide PA error rel. F: Cl +54, Br +38, I +80 | Sec. 3 | DEC l. 60, 78-80 (+54.4, +37.6, +80.0) |
| spreads 79, 77, 43, 30 (C, N, O, P), S 15; limit 15 | Sec. 4a, Table 2 | Q2A F1.2 l. 107-111 (79.4, 76.6, 43.0, 29.8, 15.0) |
| P spread 30 -> 91 with CSR (n = 2) | Sec. 4a | Q2A l. 111 (29.8 / 90.9) |
| M5 LOO 90.4 (anions), 71.0 (cations) | Sec. 4b | Q2A l. 192, 197; f15 |
| variants: anions 90 to 115, cations 141 to 809 | Sec. 4b | Q2A l. 193-199 (M5h 115.1, M6 90.3, M7 103.5; cations 140.9, 595); M7 cation 808.7 from f15 `b2_cation_M7.loo_mad` (not in the doc table) |
| Table 2: 71 to 809 | Table 2 | as above |
| in-sample 6 to 15 | Sec. 4b | Q2A l. 205 |
| permutation p 0.13 to 0.68, n = 23 to 31 | Sec. 4b, Table 2 | Q2A l. 209-210; f15 `controls.*_perm.p` 0.13, 0.31, 0.44, 0.68 |
| J/2 95 to 170 | Sec. 4b | Q2A l. 214-215 |
| Br -203 -> -9, I -170 -> -20 (I vs wB97X-3c) | Sec. 4c, Table 2 | Q2A l. 41-50, 75-77; CSR l. 163 |
| 82.4 -> 40.1 (n = 14, 6 effective) | Sec. 4c | Q2A l. 35, 38, 52, 77 |
| ±20 criterion for halides | Table 2 | Q1 l. 62-63 |
| 0.23 Eh (145 kcal/mol), opposite signs | Sec. 4c, Table 2 | Q2A l. 79-82 |
| NH4+ N: Löwdin +0.33, Hirshfeld +0.07, MBIS -0.88, IAO -0.70 | Sec. 4d, Fig. 5 | D/f16_ref_charges.json, PBE0 level, `NH4+` site: +0.330, +0.072, -0.881, -0.696 (see note 1) |
| up to 1.2 e between schemes | Fig. 5 caption | computed from f16/f18 (NH4+: 0.330 - (-0.881) = 1.21) |
| 6 schemes x 2 levels x 3 forms = 72; 0 explained, 1 partly; median 1.01-1.03 | Sec. 4d, Table 2 | Q2A l. 307, 323-325 |
| ESP fits r >= 0.99 | Sec. 4d | Q2A l. 424-425 |
| A1 0.82, p 0.0017, n = 31; without carbanions 0.90, p 0.015, n = 28 | Sec. 4d, Table 2 | Q2A l. 460, 466; f110 `tests` |
| A2 1.09, p 0.98; A3 1.08, p 0.91 | Sec. 4d, Table 2 | Q2A l. 461-462 |
| A4 LOO 25.5 (Fig. 4b) | Fig. 4 | Q2A l. 463; f110 `A4_eta.loo` 25.46 |
| ESP (mk6) 23.0, Becke 29.0 (Fig. 4b) | Fig. 4 | Q2A l. 411, 414; f19 `mk6|b2`, `becke|b2` |
| LOEO 30.1 vs 29.4 | Sec. 4d | Q2A l. 431 |
| kappa 0.05 ... 0.8, 10 configurations, 0 pass | Sec. 4e, Table 2 | Q2A l. 500-511 |
| 28.5 -> 35.3; N series 121 -> 96; target 40; best 29.1 | Sec. 4e, Fig. 6 | Q2A l. 502-511; f111 `metrics` |
| sd ratio limit 1.3, M0 limit 0.85 x base | Table 2, Fig. 6 | Q2A l. 497 |
| cations 24.6 -> 17.3 at kappa 0.2 (post hoc) | Sec. 4e | Q2A l. 513 |
| kappa 0.25: water 5.77 -> 27.7, IL16 71.2 -> 110.8 | Sec. 4e | Q2A l. 514 (quoting REV_GFNFF_RULES_OVERVIEW.md; not checked there) |
| 40 parameters, 10 elements, 797 structures, 109 + 688, 64557 single points, 406 reactions, 10 sets | Sec. 4f, Fig. 6 | Q2A l. 526-538 |
| 0 directions, ratio >= 3, dPA >= 20; best non-blind 0.75 at dPA < 0.1 | Sec. 4f, Table 2 | Q2A l. 544 |
| chi_H 26.8 / 36.6; chi_O 6.2 / 79.5 | Sec. 4f | Q2A l. 545; f112_c1_result.json `single` |
| largest single ratio 0.14 (cnf P, dPA 0.1) | Fig. 6 caption | computed from f112 `single` (cnf_eeq:15: 0.106 / 0.0373, ratio 0.142; see note 2) |
| 32 single parameters, 8 elements | Fig. 6 caption | computed (40 minus Br, I) |
| 22-dim null space, >= 25.0, IL16 RMS 103 | Sec. 4f | Q2A l. 547 |
| override defect: chi_O +2 %, 15 kcal/mol, check 1e-6 Eh on 1 structure | Sec. 4f, Box 1 | Q2A l. 529-531 |
| EVB 9.5 to 11.5, Marcus 4.3, n = 14 | Sec. 4g, Table 2, Box 1 | EVB2 l. 393-397, 405; EVB1 l. 108, 113 |
| null 24.8 | Box 1 | EVB1 l. 109, 113; EVB2 l. 409 |
| q2 of P cations 0.065-0.087; slope 10^3-10^4 | Sec. 5 | Q2A l. 215-216 |
| P cation error span 29 | Sec. 5 | computed from f14 (28.6); Q2A l. 216 gives "error ranges of 28-149" |
| about 36 effective tests | Sec. 5 Limits | Q2A l. 326 |
| ionic depth 5.2 -> 7.0 (n = 18) | Box 1 | Q5 l. 94-99 |
| slope window 0.3-1.0 J | Box 1 | Q2A l. 406; FE section 2.3 (l. 76-78) |

Notes
1. Q2A l. 247 writes "NH4+ nitrogen -0.89 / -0.68" for MBIS / IAO. In `f16_ref_charges.json` MBIS is -0.881 (PBE0) / -0.865 (wB97X-V) and IAO
   -0.696 (PBE0) / -0.677 (wB97X-V): the doc mixes levels or rounds -0.881 up. The paper uses the PBE0 values of the JSON (-0.88, -0.70).
2. Q2A l. 545 states "every ratio <= 0.08" for single parameters; the JSON has five non-blind parameters above 0.08 (largest cnf_P 0.142),
   all with PA changes below 3 kcal/mol. The verdict is unaffected; the paper quotes the JSON value.
3. Figure data and these computed values: `figures/data/check_values.txt`.

Added after the first draft (sections F1.13 and F1.14 appeared in Q2A while the paper was written; Q2A now 637 lines):

| number in the paper | where | source |
|---|---|---|
| EEQ-BC: anion M0 28.5 -> 142.9 (n = 31 LOO), cation 24.6 -> 187.4 (n = 29) | abstract list, Sec. 4g, Table 2 | Q2A F1.13 l. 574, 576; `D/f113_eeqbc.out` l. 43, 47 |
| port identical to 4e-16 on 109 structures | Sec. 4g | Q2A l. 561-562 |
| series sign change | Sec. 4g | Q2A l. 579 |
| site-charge change 1.55 vs 1.27 x Hirshfeld (NH2- -> (CH3)2N-, n = 1 pair) | Sec. 4g | Q2A l. 566-567 |
| dipoles: 4 to 15x too small; spans 7-37 vs 23-149; best M0 27.6 vs 28.5, p 0.096, n = 31; 0 of 4 counted tests | Sec. 4h, Table 2 | Q2A F1.14 l. 603, 608, 614-615; `D/f114_polarization.out` l. 20 |
| criterion M0 <= 0.85 x base, sd ratio <= 1.3, p < 0.0125 | Table 2 row (h) | `D/f114_polarization.py` l. 25 (ALPHA = 0.05/4), l. 159 |

4. Criterion of Table 2 row (g): `D/f113_eeqbc.py` l. 388 (ratio <= 0.85, sd_corr <= 1.3, p < 0.025).
