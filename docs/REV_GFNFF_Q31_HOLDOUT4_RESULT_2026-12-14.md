# Q31 hold-out 4 result: Coulomb-damped V1a PA (H-a) on 38 new anions (Dec 14, 2026)

AI-generated, machine-run, not reviewed by a human. Executes [docs/REV_GFNFF_Q30_HOLDOUT4_PREREG_2026-12-13.md](REV_GFNFF_Q30_HOLDOUT4_PREREG_2026-12-13.md)
(option a of its section 0); the PREREG was not changed. Units kcal/mol, kJ/mol in brackets (x 4.184). Every number carries n.
Evaluation: `test_cases/revgfnff_q30/evaluate_h4.py` -> `evaluate_h4.out` / `.json`, term table `holdout4_terms.csv`. All arms use the constants frozen in PREREG section 1 (`power.json`).

## Result

**H-a does not pass on hold-out 4. Verdict by PREREG section 4: refuted** (n = 38 evaluable of 38, N 10 / O 10 / P 9 / S 9).

| quantity | value | rule | state |
|---|---|---|---|
| MAD H-a | 16.32 (68.3) | | n = 38 |
| MAD K (element constant on the PA) | 9.77 (40.9) | | n = 38 |
| MAD M0 (default b2) | 20.12 (84.2) | | n = 38 |
| R1 = MAD(H-a)/MAD(K) | 1.671, 95 % [1.223, 2.247] (5000 paired draws, seed 20261213) | C1 <= 0.85; C2 upper < 1.00 | C1 not met, C2 not met |
| R2 = MAD(H-a)/MAD(M0) | 0.811, 95 % [0.683, 0.990] | C3 <= 0.60 | not met |
| C4 element guard, MAD_Z(H-a)/MAD_Z(K) | N 1.58 (n 10), O 1.55 (10), P 1.74 (9), S 2.10 (9) | each <= 1.10 | tripped in all four |
| refuted rule | R1 >= 0.95 and lower limit 1.223 > 0.85 | | met |

Descriptive arms (MAD, n = 38): H-b 0.3 16.65, H-b 0.5 16.11, V1a alone 16.16, A (bond removed, Coulomb x 0.4) 10.01, D (bond kept, Coulomb x 0.4, default arm) 20.53.
Ratios to K: A 1.025, V1a 1.655, D 2.102, M0 2.060. The Coulomb damping on the V1a arm changes nothing (V1a 16.16 vs H-a 16.32): the damping does not help here.
With constants from the 35 training anions only (Q29 setting): R1 1.420 [1.000, 1.936], R2 0.700; MAD H-a 16.79, K 11.82, M0 23.96.
H-a beats K in 14 of 38 species.

The report-only rule did not apply (38 >= 30 evaluable, each element >= 6).

## Reported, not counted

- Per element (MAD H-a / K / M0; R1; bias H-a): N 21.26 / 13.46 / 34.80, 1.58, -11.98 (n 10); O 19.55 / 12.62 / 17.03, 1.55, +3.60 (n 10); P 10.60 / 6.09 / 13.75, 1.74, +4.00 (n 9); S 12.96 / 6.18 / 13.61, 2.10, -2.60 (n 9). R2 per element: N 0.61, O 1.15, P 0.77, S 0.95.
- Per class with n >= 3 (MAD H-a / K, R1): aromatic 26.91 / 16.71, 1.61 (7); ether 42.44 / 7.57, 5.61 (4); phosphine 10.77 / 5.95, 1.81 (4); thioether 9.41 / 4.22, 2.23 (4); allyl 3.29 / 6.55, 0.50 (4); benzyl 7.58 / 4.65, 1.63 (4). n < 3 listed in `evaluate_h4.out` only.
- Spearman rho(H-a prediction, PA_DLPNO): pooled +0.50 (n = 38); within element N -0.22, O +0.01, P +0.42, S -0.18.
- Five largest |err(H-a)|: N9 pyrrolide -60.2, O4 CH3OCH2CH2O- +52.9, N5 +40.6, P5 +39.9, N1 anilide -39.4. The four ether anions (N5, O4, P5, S4) all lie at +36 to +53, class bias +42.4 (n = 4). Without the ether class (n = 34, post hoc, not counted) R1 would be 1.321, R2 0.805; without ether and the O-O / S-S species (n = 32) R1 1.219. Still above 0.85, so the ethers do not decide the verdict. The ether class sits at one sign and one size, which is not what conformer noise (PREREG section 7 item 6) would give; its cause is not analysed here.
- The aromatic class (n = 7) is biased -26.9 under H-a (the damping and V1a do not reach the delocalised anions).

## DLPNO reference safety (as hold-out 3)

- 76/76 DLPNO jobs ORCA normal termination, coupled-cluster iterations converged in all, 0 SCF warnings. T1 diagnostic max 0.0199, median 0.0113 (n = 76); no pair above the 0.03 flag.
- 76/76 Opt+Freq ok; 5 structures had one imaginary mode (anions N3, N8, P5, P8 and acid O8), re-optimised once along the mode (displacement 0.25 A as in P12b): 0 imaginary modes after; the re-optimised structures entered the evaluation. The saddle DLPNO jobs were not run (driver started with the Opt+Freq phase first).
- Connectivity (1.25 x covalent radii) equal to the xtb start for all 76; acids O6, O7, S6 still syn after r2SCAN-3c. No pair excluded.
- Cross-check, not used: r2SCAN-3c PA minus DLPNO PA, median -1.34, sd 1.68, max |.| 5.15 kcal/mol (n = 38).
- DLPNO PA per element (mean, sd, n; convention E(HA) - E(A-)): N -391.01, 16.13, 10; O -374.55, 14.67, 10; P -367.62, 7.71, 9; S -352.90, 6.27, 9; the frozen constants (89 anions) are N -397.59, O -373.96, P -373.48, S -349.63.
- Gates (Q29): max |sum of term rows - E| 2.4e-8 Eh, max |PA - sum dT| 1.4e-5 kcal/mol over 152 single points; binary `release_m/curcuma` md5 af2ddea1, 152 runs, return code 0.

## Cost and run

- Actual: summed ORCA job wall 96.3 core-hours (Opt+Freq 2.7, DLPNO 93.7 including one failed job of 0.96), against 60.5 predicted (range 45-81). Largest job 3.72 h (P2 anion), predicted 1.6 h. Driver wall about 13 h against 8 h predicted. The cost model underestimates the large P/S and aromatic species.
- Layout: jobs in `_q0_orca/jobs/H14_*`, `H14b_*` (re-optimisations), `X_dlpno_H14*` (not for commit); driver `_q0_orca/run_q0.py` (unchanged), generators `test_cases/revgfnff_q30/make_orca_jobs.py`, `make_reopt.py`, model runner `run_model.py` (`runs_def/`, `runs_v1a/`, not for commit), status `status.txt`.

## Late decisions (deviations from the PREREG text or its implied procedure)

1. Phase order: Opt+Freq phase first (`--only '^H14_'`), then DLPNO, so that saddle DLPNO jobs were not run. A first driver start with both phases was stopped after 90 s (no job finished, no result kept).
2. Re-optimisation of the five imaginary-mode structures: PREREG section 3 says "re-optimised once along the mode (F1.4)"; the displacement amplitude 0.25 A (as `gen/make_inputs_p12b.py` of hold-out 2) is from the existing script, not from the PREREG.
3. Memory: the driver ran in a cgroup scope with MemoryMax 32G (hold-out 3 used 24G for 8 jobs); `X_dlpno_H14_P3_HA` was OOM-killed by the kernel at that limit (job RSS up to about 4.8 GB at `%maxcore 2800`). The limit of the running scope was raised to 100G (`systemctl --user set-property`), the failed job was rerun unchanged (same input, same maxcore, one retry) and finished. The PREREG has no rule for infrastructure failures; the failed run is kept as `jobs/X_dlpno_H14_P3_HA_oomfail_1`. The machine had 150 GB free.
4. The model runs (152 single points, 2 workers, seconds each) ran while ORCA used 7 of the 8 cores; the 8-core limit held for ORCA, one or two extra single-core processes for a few minutes.
5. Scripting error in my first evaluation: the dihedral for the syn check had the wrong sign convention (acids O6, O7, S6 appeared "anti"); corrected before the final run, all three acids are syn. No data choice.
6. The evaluation script labels C2 "met" from the upper bootstrap limit < 1.00 and applies the refuted rule as written (R1 >= 0.95 or lower limit > 0.85). Bootstrap, seeds and the 89-anion constants are the registered ones.

## Meaning (PREREG section 6)

Refuted: the post-hoc Coulomb-damped variant was a property of the 54 anions. Close the line "Coulomb damping of the anion PA" (review A step 2 and S2 for anions); keep the CSR constants and the V1a opt-in; no hold-out-4 data used to refit a factor. Hold-out 4 counts as used.
The PREREG's own expectation was "refuted" (P about 0.5-0.6); the effect is larger than that: even the sign of the Q29 advantage (R1 0.64) is reversed (1.67, n = 38).

## Not tested / limits

C and halide sites, cations, a second conformer per structure, and any energy-term implementation of the damping (H-a is a diagnostic on term differences). Statements with n < 3 per class are descriptive. Human production testing is not claimed.
