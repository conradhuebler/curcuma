# Q29 pre-registration: term table of the 54 hold-out anions (Dec 13, 2026)

Written before any curcuma run and before any evaluation of the hold-out term data. AI-generated, not reviewed by a human.
Units: kcal/mol, kJ/mol in brackets (x 4.184). Every number carries n.

Sources: review A = `docs/REV_GFNFF_FABLE_REVIEW_POTENTIAL_A_2026-12-13.md`, review B = `docs/REV_GFNFF_FABLE_REVIEW_POTENTIAL_B_2026-12-13.md`,
F1.19 / F1.10 = `docs/REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md`. Data: `test_cases/revgfnff_q2b_evb/` (`f14_species_table.json`,
`f110_esp_followup.json`, `f115_holdout_eval.json` (14), `f117_holdout2_eval.json` (20), `f124_holdout3_eval.json` (20)).
Reference = DLPNO-CCSD(T) PA as stored (`pa_dlpno`). Convention: PA = E(HA) - E(A-) (negative for the reference), dT_t = T_t(HA) - T_t(A-)
(as `f110_esp_followup.json`), err = PA_model - PA_DLPNO. A positive dT_t raises the model PA.

## 1. Criterion taken over from review A (verbatim)

Review A, section 3, last bullet ("Welche Messung wuerde es widerlegen?"):
"Termtabellen der 54 Hold-out-Anionen (108 Einzelpunkte mit `-verbosity 2`): Liegt dort 'Bindung entfernt, Coulomb x 0,4' nicht unter
0,85 x 'nur Elementkonstante', ist Schritt 2 eine Eigenheit der 64 Spezies."
Review A, section 5, rank 1: "Termtabellen der 54 Hold-out-Anionen, Auswertung 'Bindung entfernt, Coulomb x 0,4'
(Kriterium vorab: <= 0,85 x Elementkonstante auf die PA und <= 0,6 x M0)".
Review A, section 5, dependency: "Abhaengigkeit: 2 und 3 nur, wenn 1 besteht."
Review B, section 5, rank 0 (context only, not the criterion here): "Verhaeltnis ueber 0,85 an n = 54, oder O/C ohne Gewinn" (B's own term is
the bond-factor k_b from the parent state, not run here).

## 2. Definitions (added = "ergaenzt")

- D1 (ergaenzt) Term groups from the Energy-Decomposition rows of `-sp ... -verbosity 2`: Bond; AngTors = Angle + Dihedral + Inversion + sTors;
  Coulomb = row "Coulomb" (EEQ pair + linear + hardness self term; the rows sum to the total energy, gate 1e-6 Eh, so no term is hidden);
  Disp = Dispersion + ATM (3-body) + BATM; Rep = Repulsion (bonded) + Repulsion (nonbond); HBXB = H-bonds + X-bonds; Rest = OverCoord.
  Three-term view for the verdict: Bond, Coulomb, Other (= everything else).
- D2 "Bindung entfernt, Coulomb x 0,4" (review A, fixed, not fitted): err' = err - dT_Bond - 0.6 dT_Coulomb (so Bond contributes 0 and Coulomb 0.4 x).
  Prediction error after the element constant: err' - c_Z, c_Z = mean err' over the TRAINING anions of that element.
- D3 M0 (review A/B): err - c_Z with c_Z = mean err over the training anions of the element (constant on the error, model response slope 1).
- D4 "nur Elementkonstante" (review A): predicted PA = mean DLPNO PA of the training anions of that element (model ignored).
- D5 (ergaenzt) Training = the 35 anions of `f14_species_table.json` (C 7, N 6, O 7, P 6, S 5, halides F, Cl, Br, I 1 each), i.e. the species that
  are in none of the hold-outs. Hold-out elements are C, N, O, P, S only (checked in the JSON element field); no halide is in a hold-out, so the
  halide rows of the task cannot be filled (n = 0) and are reported as such.
- D6 (ergaenzt) Model basis = the binary `release_m/curcuma` (md5 af2ddea1..., preset b2 new = default `-method revgfnff`), both arms
  (default; V1a = `-gfnff.rev_anion_hyb_protonated true -gfnff.rev_anion_hyb_elements N,P`) on the 217 structures (109 training structures of
  the 64 species incl. cations, 108 hold-out). Geometries = r2SCAN-3c geometries of `_q0_orca/jobs/<job>/result.json` (`job_A`, `job_HA`,
  `ion_job`, `neutral_job` of the JSONs), charge -1 / 0, fresh directory per run, `-gfnff.cache_topology false`, `-threads 1`, max 4 runs in parallel.
  The training constants are recomputed under the SAME binary (not taken from the old-b2 JSON); the old-b2 stored data (md5 a8c2bedf) serve only
  for the reproduction of the review numbers (section 3).
- D7 Primary statistic: MAD over the pooled 54 hold-out species, constants from the 35 training anions. Also per hold-out (14/20/20), per element.
- D8 Ratios R1 = MAD(D2) / MAD(D4), R2 = MAD(D2) / MAD(D3). Paired bootstrap over species, 5000 draws, seed 20261213, 95 % interval.

## 3. Reproduction of review numbers (stored old-b2 data; before the new runs are looked at)

(a) A: LOO "Bindung entfernt, Coulomb x 0,4 fest" anions 28.5 -> 14.3 (n = 31), cations 24.6 -> 7.3 (n = 29); LOO = per element, c_Z from the other
members; elements with at least 2 members. (b) A/B: one factor lambda = 0.288 on the whole PA, hold-out ratio 0.47/0.60/0.71 (n = 14/20/20),
lambda and constants from the 35 training anions (PA_pred = rm_Z + lambda (PA_model - mm_Z)). (c) "Elementkonstante" MAD hold-out 3: A 8.4, B 3.8,
V1a 11.8/12.6, b2 17.0/18.0. Variants, all four reported: (i) constants from the training alone (35), (ii) constants from the 69 tuning anions
(35 + hold-out 1 + hold-out 2; this is what review A and `f124_holdout3_eval.py` call "69"), (iii) constants from hold-out 3 itself, in-sample,
(iv) leave-one-out within hold-out 3 (per element). Classification: (i), (ii) are out-of-sample for hold-out 3 (hold-out 3 is in neither set);
(iii) is in-sample; (iv) is leave-one-out inside the set (the constant is drawn from the same distribution, not from an independent set).

## 4. Verdict rules (fixed now, from D7/D8)

- Main verdict (hold-out, new b2, default arm): passed = R1 <= 0.85 AND R2 <= 0.6 (point estimates, n = 54). Not passed = R1 > 0.85 or R2 > 0.6.
  Not decidable (ergaenzt) = both point estimates pass but the upper 95 % limit of R1 or R2 exceeds its threshold.
- V1a arm: same rule, reported next to the main verdict, not counted.
- Per term (hold-out, within-element centred, pooled over C/N/O/P/S, element rows with n >= 4 shown): r(dT_t, PA_DLPNO), sd(dT_t), sd(PA_DLPNO),
  optimal scale b_t = cov/var(dT_t) (review A: Coulomb fitted factors 0.45/0.37, i.e. a spread factor 2.2-2.7), spread ratio sd(dT_t)/sd(PA_DLPNO).
  Review A's term claims, operationalised (ergaenzt): (T1) Bond carries no correct signal: r(Bond) < +0.30; (T2) Coulomb carries the signal but too
  strongly: r(Coulomb) >= +0.50 and b_Coulomb in [0.25, 0.60]. A claim failing on the hold-out is reported as not confirmed.
- Late decisions are named as such in the report; thresholds above are not changed after the data are seen.
