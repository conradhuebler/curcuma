# Number sources of main.tex (Claude Generated, Dec 10, 2026; kJ/mol since Dec 10, 2026)

Every number of the paper, where it stands and where it comes from. Abbreviations: Q2A = `docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md`
(line numbers as of Dec 10, 2026), DEC = `docs/REV_GFNFF_REACTANT_ERROR_DECOMPOSITION_2026-12-06.md`, Q1 = `docs/REV_GFNFF_Q1_HOLDOUT_2026-12-05.md`,
CSR = `docs/REV_GFNFF_CHARGE_STATE_REF.md`, EVB1 = `docs/REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md`, EVB2 = `docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md`,
Q5 = `docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md`, FE = `docs/REV_GFNFF_FABLE_REVIEW_ESP_2026-12-10.md`, D = `test_cases/revgfnff_q2b_evb/`.
"computed" = read off the JSON by `scripts/make_figdata.py` (printout `figures/data/check_values.txt`, both units); no new calculation.

**Units.** All sources hold kcal/mol. The paper uses kJ/mol = kcal/mol x **4.184** (exact). Rounding: 3 significant digits for
|value| >= 10 kJ/mol, otherwise 2 decimals. Converted from the most precise source value (JSON where available, otherwise the value
printed in the document). Not converted: ratios, p, r, n, percentages, charges (e), kappa and other Eh values, Bohr/Angstrom.
Criteria set in kcal/mol in the project notes (15, 20, 40) are named once with their origin (Sec. 3 text, Table 2 caption).
Check: `python3 scripts/check_kj_numbers.py` (100 converted values, each found in main.tex: 100/100).

| number | kcal/mol (source) | kJ/mol (paper) | where | source |
|---|---|---|---|---|
| 64 ions; 35 anions, 29 cations; per-element counts | - | - | abstract, Sec. 2, Table 1 | Q2A F1.4 table (l. 158-167); D/f14_species_table.json (64 entries) |
| anion spans C, N, O, P, S | 149.06, 114.75, 45.42, 92.88, 22.58 | 624, 480, 190, 389, 94.5 | abstract, Sec. 3, Fig. 1, 4h | computed f14; Q2A l. 478-482 (149, 115, 45, 93, 23) |
| cation spans C, N, O, P, S | 94.62, 42.01, 75.71, 28.64, 45.59 | 396, 176, 317, 120, 191 | Fig. 1, Sec. 3, Sec. 5 | computed f14 |
| role means (subtracted) | +954.7 / -998.9 | +3990 / -4180 | Fig. 1 caption | computed f14 |
| constant per role | +830..+1160 / -950..-1050 | +3470..+4850 / -3970..-4390 | Sec. 2 Error | Q2A l. 153-154 |
| M0 LOO anions (n = 31), cations (n = 29) | 28.46, 24.58 | 119, 103 | abstract, Sec. 4, Tables, Figs. 4, 6 | f15 `b2_*_M0.loo_mad`; Q2A l. 191, 196 |
| N series model / DLPNO (NH2- -> (CH3)2N-) | 121.39 / 6.64 | 508 / 27.8 | abstract, Sec. 3, 4e, 5, Fig. 6 | f14, f111 `series`; Q2A l. 502 |
| O series model / DLPNO (OH- -> CH3O-) | 48.41 / 5.81 | 203 / 24.3 | Sec. 3, 5, Fig. 6 | f14, f111; Q2A l. 509 |
| factors 18 and 8 | - | - (ratio) | Sec. 5 | computed: 121.4/6.64, 48.4/5.81 |
| cation series N model / DLPNO | 66.20 / 24.19 | 277 / 101 | Sec. 3 | computed f14 |
| cation series last members: model, DLPNO | 66.2..74.7, 24.2..40.0 | 277..313, 101..167 | Fig. 2 | computed f14 |
| 1.7 to 2.9 times (cation series) | - | - (ratio) | Sec. 5 | computed 68.6/40.0 ... 72.9/25.3 |
| anion series DLPNO / model range | -11.71..+6.64 / +8.34..+121.39 | -49.0..+27.8 / +34.9..+508 | Fig. 2 | computed f14 |
| sd ratio 1.8 / 2.4; cov > 0 in 10 groups | - | - | Sec. 3 | Q2A l. 469; f111 `sd_ratio` |
| model EA halogens / reference | 554-652 / 75-83 | 2320-2730 / 314-347 | Sec. 1 | DEC l. 84-85 |
| F- + H2O model / reference | -141.5 / +20.8 | -592 / +87.0 | Sec. 1 | CSR l. 14-15 |
| reaction MAD (n = 14) | 69.1 | 289 | Sec. 1 | Q1 l. 39 |
| proton-exchange / neutral part (n = 18) | 58.8 / 10.8 | 246 / 45.2 | Sec. 1, Box 1 | DEC l. 44, 21-23 |
| nine offsets, eight differences | - | - | Sec. 1 | DEC l. 123-124 |
| ORCA 6.1.0, DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO, r2SCAN-3c | - | - | Sec. 2 | Q2A l. 101-102, 151-152 |
| 4 halide anions unpredicted; 31 + 29 | - | - | Sec. 2 | Q2A l. 191, 196, 404 |
| 1000 to 20000 permutations | - | - | Sec. 2 | Q2A l. 209, 309, 456 |
| **criterion** spread / LOO-MAD limit | 15 | 62.8 | Sec. 3 (origin named), 4a, Table 2 | Q2A F1.2 l. 103 ("spread <= 15") |
| Coulomb span min..max, bond span min..max | 65.64..104.19, 25.83..71.26 | 275..436, 108..298 | Sec. 3, Fig. 3 | f110 `aprime_summary`; Q2A l. 478-484 |
| other terms at or below | 7 | 29.3 | Sec. 3 | Q2A l. 484 (f110 max 6.5) |
| r = +0.73 to +0.93 | - | - | Sec. 3 | Q2A l. 485 |
| halide PA error rel. F: Cl, Br, I | +54.4, +37.6, +80.0 | +228, +157, +335 | Sec. 3 | DEC l. 60, 78-80 |
| F1.2 spreads C, N, O, P; S | 79.4, 76.6, 43.0, 29.8; 15.0 | 332, 320, 180, 125; 62.8 | Sec. 4a | Q2A l. 107-111 |
| P spread with CSR (n = 2) | 29.8 -> 90.9 | 125 -> 380 | Sec. 4a | Q2A l. 111 |
| M5 LOO anions / cations | 90.40 / 71.00 | 378 / 297 | Sec. 4b, Table 2 | f15; Q2A l. 192, 197 |
| variants: anions, cations | 90.3..115.1, 140.9..808.7 | 378..482, 589..3380 | Sec. 4b, Table 2 | Q2A l. 193-199; f15 (M7 cation 808.7 not in the doc table) |
| in-sample MAD | 6-15 | 25.1-62.8 | Sec. 4b | Q2A l. 205 |
| permutation p 0.13 to 0.68, n = 23 to 31 | - | - | Sec. 4b, Table 2 | Q2A l. 209-210; f15 `controls` |
| J/2 (per e^2) | 95-170 | 397-711 | Sec. 4b | Q2A l. 214-215 |
| Br, I MCA error rel. F (T0 -> T3; I vs wB97X-3c) | -203 -> -9, -170 -> -20 | -849 -> -37.7, -711 -> -83.7 | Sec. 4c, Table 2 | Q2A l. 41-50, 75-77 |
| **criterion** halide reaction errors within | +-20 | +-83.7 | Table 2 (origin in caption) | Q1 l. 62-63 |
| SN2 error, CSR without Br/I -> closure (n = 14, 6 eff.) | 82.4 -> 40.1 | 345 -> 168 | Sec. 4c | Q2A l. 35, 38, 52, 77 |
| polyatomic offset 0.23 Eh | 145 | 607 | Sec. 4c, Table 2 | Q2A l. 79-82 |
| NH4+ N: Loewdin +0.33, Hirshfeld +0.07, MBIS -0.88, IAO -0.70; up to 1.2 e | - | - (e) | Sec. 4d, Fig. 5 | D/f16, PBE0 (note 1) |
| 72 tests; 0 explained, 1 partly; median 1.01-1.03; r >= 0.99 | - | - | Sec. 4d, Table 2 | Q2A l. 307, 323-325, 424-425 |
| A1 0.82 p 0.0017 n 31; 0.90 p 0.015 n 28; A2 1.09 p 0.98; A3 1.08 p 0.91 | - | - | Sec. 4d, Table 2 | Q2A l. 460-466; f110 `tests` |
| Fig. 4b LOO: ESP, Becke, A1, A2, A3, A4 | 22.95, 28.99, 21.04, 31.14, 30.67, 25.46 | plotted only | Fig. 4 | f19, f110 (check_values.txt) |
| LOEO MAD with / without slope | 30.1 / 29.4 | 126 / 123 | Sec. 4d | Q2A l. 431 |
| kappa 0.05 ... 0.8 Eh, 10 configurations, 0 pass | - | - | Sec. 4e, Table 2 | Q2A l. 500-511 |
| anion M0 at kappa 0, 0.8; best (kappa 0.05) | 28.46, 35.34; 29.06 | 119, 148; 122 | Sec. 4e, Table 2, Fig. 6 | f111 `metrics` |
| N series at kappa 0.8 | 95.76 | 401 | Sec. 4e | f111 |
| **criterion** N series target | 40 | 167 | Sec. 4e, Table 2 (origin in caption), Fig. 6 | Q2A l. 497 |
| criterion M0 <= 0.85 x base, sd ratio <= 1.3 | - | 0.85 x 119 = 101 (Fig. 6 line) | Table 2, Fig. 6 | Q2A l. 497 |
| cations kappa 0.2 (post hoc) | 24.58 -> 17.30 | 103 -> 72.4 | Sec. 4e | f111; Q2A l. 513 |
| kappa 0.25: water, IL16 | 5.77 -> 27.7, 71.2 -> 110.8 | 24.1 -> 116, 298 -> 464 | Sec. 4e | Q2A l. 514 (quoting REV_GFNFF_RULES_OVERVIEW.md; not checked there) |
| 40 parameters, 797 structures, 64557 single points, 406 reactions, 10 sets | - | - | Sec. 4f, Fig. 6 | Q2A l. 526-538 |
| **criterion** PA change at least | 20 | 83.7 | Sec. 4f, Table 2 (origin in caption) | Q2A l. 544 |
| best non-blind ratio 0.75 at dPA below | 0.1 | 0.42 | Sec. 4f | Q2A l. 544 |
| chi_H PA / neutral; chi_O PA / neutral | 26.83 / 36.58; 6.16 / 79.48 | 112 / 153; 25.8 / 333 | Sec. 4f | f112 `single`; Q2A l. 545 |
| largest single ratio 0.14 (cnf P) at dPA | 0.106 | 0.44 | Fig. 6 caption | f112 `single` (note 2) |
| 22-dim null space: best anion M0, IL16 RMS | 25.0, 103 | 105, 431 | Sec. 4f | Q2A l. 547 |
| override defect (chi_O +2 %) | 15.1 | 63.2 | Sec. 4f, Box 1 | Q2A F1.12 correction table (before/after Eh, 15.1 kcal/mol) |
| override fix: 180 cases to 8.5e-9 Eh; 3 of 40 Jacobian columns | - | - (Eh) | Sec. 4f, Sec. 5, Box 1 | Q2A F1.12 correction (l. ~566-575); commit a4bbd63e |
| EEQ-BC anion / cation M0 | 28.5 -> 142.9 / 24.6 -> 187.4 | 119 -> 598 / 103 -> 784 | Sec. 4g, Table 2 | D/f113_eeqbc.out l. 43, 47 |
| port to 4e-16; series sign change; 1.55 vs 1.27 x Hirshfeld | - | - | Sec. 4g | Q2A l. 561-567, 579 |
| dipole spans / error spans | 7-37 / 22.58-149.06 | 29.3-155 / 94.5-624 | Sec. 4h | Q2A F1.14 l. 603-608 |
| dipoles best M0 (p 0.096, n = 31) | 27.6 | 115 | Sec. 4h, Table 2 | D/f114_polarization.out l. 20 |
| criterion p < 0.0125 (h), p < 0.025 (g) | - | - | Table 2 | f114 .py l. 25; f113 .py l. 388 |
| EVB I MAD (stage 2 .. offline), n = 14 | 9.53 .. 11.48 | 39.9 .. 48.0 | Sec. 4i, Table 2, Box 1 | EVB2 l. 57-58, 392-393 |
| Marcus L I MAD (n = 14) | 4.3 | 18.0 | Sec. 4i, Table 2, Box 1 | EVB2 l. 396 |
| EVB null | 24.8 | 104 | Box 1 | EVB2 l. 394; EVB1 l. 109 |
| P cation q2 0.065-0.087 e; slope | 10^3-10^4 per e | 4x10^3-4x10^4 per e | Sec. 5 | Q2A l. 215-216 |
| about 36 effective tests | - | - | Sec. 5 Limits | Q2A l. 326 |
| ionic depth: inconsistent / consistent (n = 18) | 5.2 / 7.01 | 21.8 / 29.3 | Box 1 | Q5 l. 95-99 |
| slope window 0.3-1.0 J | - | - | Box 1 | Q2A l. 406; FE section 2.3 |

Notes
1. Q2A l. 247 writes "NH4+ nitrogen -0.89 / -0.68" for MBIS / IAO. In `f16_ref_charges.json` MBIS is -0.881 (PBE0) / -0.865 (wB97X-V) and IAO
   -0.696 (PBE0) / -0.677 (wB97X-V): the doc mixes levels or rounds -0.881 up. The paper uses the PBE0 values of the JSON (-0.88, -0.70).
2. Q2A l. 545 originally stated "every ratio <= 0.08"; the JSON has five non-blind parameters above 0.08 (largest cnf_P 0.142), all with PA
   changes below 3 kcal/mol. Corrected in Q2A on Dec 11; the paper quotes the JSON value.
3. Figure data, figure constants (`figures/data/constants.tex`: M0 line 119.08, limit 0.85 x M0 = 101.22, N-series limit 167.36, DLPNO
   shifts 27.79 and 24.33 kJ/mol) and every computed value in both units: `figures/data/check_values.txt`.
4. Bibliography: `refs.bib` (BibTeX, `unsrtnat`). External entries were checked by web search on Dec 10, 2026; a `note` field names what
   is from memory only (orca6 authorship, r2scan3c author list, mortier1986 first names, loewdin end page/DOI, gmtkn55 first names,
   tightpno fifth author).
