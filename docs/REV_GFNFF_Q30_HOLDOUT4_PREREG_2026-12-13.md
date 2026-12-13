# Q30 fourth hold-out pre-registration: Coulomb-damped V1a proton affinity of new anions (Dec 13, 2026)

AI-generated, written before any reference job of this set; not reviewed by a human. No ORCA job and no curcuma run was made for it.
To be committed by the operator before the first ORCA job; the criteria in section 4 must not change after reference data exist.
Units kcal/mol, kJ/mol in brackets (x 4.184); every number carries n. Convention as F1.4: anion PA = E(HA) - E(A-), electronic, gas phase, no ZPE;
err = PA_model - PA_DLPNO; dT_t = T_t(HA) - T_t(A-) per energy-term group (Q29 D1).
Sources: [Q29](REV_GFNFF_Q29_HOLDOUT_TERM_TABLE_2026-12-13.md) (post-hoc hypothesis), reviews
[A](REV_GFNFF_FABLE_REVIEW_POTENTIAL_A_2026-12-13.md) / [B](REV_GFNFF_FABLE_REVIEW_POTENTIAL_B_2026-12-13.md), pattern
[hold-out 3 PREREG](REV_GFNFF_V1_HOLDOUT3_PREREG_2026-12-15.md). Scripts and data: `test_cases/revgfnff_q30/` (`power.py` / `.out` / `.json`,
`np_design.py` / `.out`, `build_structures.py`, `build.out`, `species.json`, `cost_fit.py` / `.out` / `.json`; `structures/` not for commit).

## 0. Read first (operator decision before the commit)

- The hypothesis comes from looking at six variants on the 54 hold-out anions (Q29 section 3). Its effect R1 = 0.64 holds only with constants from
  the 35 training anions. This design takes the constants from all 89 existing anions. On existing data the same setup, leave-one-set-out, gives
  R1 = 0.894 (n = 85; per set 0.81 / 0.73 / 1.45 / 1.04). That fails C1 (<= 0.85) even though the factor was chosen on these data.
- Power (section 5): **assuming** the Q29 effect is real, 80 % power for C1-C3 needs n about 50 in the composition of the 54. With the
  registered composition N 10 / O 10 / P 9 / S 9 the expected R1 is 0.81 and P(pass) <= 0.18 (n = 38). On the leave-one-set-out basis P(pass) is
  0.015-0.04, the same as under "no effect" (0.02-0.04). Expected outcome: **refuted** (P about 0.5-0.6) or not decidable.
- Options for the operator: (a) run as registered, about 60 core hours; this closes or keeps the line on new data. (b) Do not run: close the
  line on the leave-one-set-out number above, without new reference data. (c) N+P-only design (section 5, not registered, post hoc tailored).
  Nothing in section 4 was tuned to make a pass more likely.

## 1. Hypotheses (fixed, no fit)

| arm | definition (quantity q; prediction error = q - c_Z) | role |
|---|---|---|
| **H-a** | V1a arm (`-gfnff.rev_anion_hyb_protonated true -gfnff.rev_anion_hyb_elements N,P`), bond kept, Coulomb x 0.4: q = err - 0.6 dT_Coulomb | primary, counted |
| H-b | as H-a with Coulomb x 0.3 (q = err - 0.7 dT_Coulomb) and x 0.5 (q = err - 0.5 dT_Coulomb) | descriptive only |
| M0 | default `-method revgfnff` (preset b2 new), q = err | comparison (C3) |
| V1a | V1a arm, q = err | descriptive |
| K | element constant on the PA, model ignored: prediction = mean DLPNO PA of the element | comparison (C1, C2, C4) |
| A | default arm, bond removed, Coulomb x 0.4 (review A step 2): q = err - dT_Bond - 0.6 dT_Coulomb | carried as refuted (Q29: R1 1.18, n = 54) |
| D | default arm, bond kept, Coulomb x 0.4 | descriptive; separates V1a from the damping |

- The factor 0.4 is fixed as found post hoc in Q29. It was picked from the 54 hold-out anions after six variants, so hold-out 4 is the first test
  that did not take part in the choice. On the 31 training anions the same variant gives LOO 21.89 against the constant's 22.20 (Q29).
- No group parameter: H-a has one global number (0.4) and the per-element constants. It is a diagnostic on the PA term differences, not an energy
  term (section 6).
- **Constants (frozen now):** c_Z(arm) = mean q over the 89 existing anions with that site element: 35 training (`f14_species_table.json`, role
  anion) + 14 hold-out 1 + 20 hold-out 2 + 20 hold-out 3. The task named "69 tuning + 54 hold-out = 123 species". The two sets share 34 species
  (hold-outs 1 and 2), so there are 89 distinct anions. No hold-out-4 number enters any constant. Data: new-b2 single points of Q29
  (`test_cases/revgfnff_q29/evaluate.json`, binary `release_m/curcuma` md5 af2ddea1, r2SCAN-3c geometries). Values from `power.out` section 1:

| arm | c_N (n 27) | c_O (n 14) | c_P (n 22) | c_S (n 11) |
|---|---|---|---|---|
| H-a | +564.78 | +572.78 | +555.80 | +547.94 |
| H-b 0.3 / 0.5 | +495.14 / +634.43 | +501.80 / +643.75 | +487.89 / +623.72 | +478.95 / +616.92 |
| M0 | +1019.59 | +998.63 | +969.59 | +961.83 |
| V1a | +982.66 | +998.63 | +963.28 | +961.83 |
| K (mean DLPNO PA) | -397.59 | -373.96 | -373.48 | -349.63 |
| A | +682.44 | +665.47 | +648.35 | +627.38 |
| D | +601.81 | +572.78 | +562.12 | +547.94 |

- Existing species: 118 (64 ions of `f14_species_table.json` = 35 anions + 29 cations, plus 54 hold-out anions). The "108" in the task is the number
  of hold-out single points per arm in Q29.
- Binary rule: the hold-out-4 single points use md5 af2ddea1. If the operator requires another binary, it must reproduce the Q29 rows of the
  118 species first (H-a MAD 10.30 on the 54 with training constants). If it does not, all constants are recomputed under the 89-anion rule above,
  before any hold-out-4 single point is read.

## 2. Species (rule first, then the list)

Selection rule, written before the list:
1. Disjoint from the 118 existing species and from every cation (labels checked against `f14_species_table.json`, `f115_holdout_eval.json`, `f117_holdout2_eval.json`, `f124_holdout3_eval.json`).
2. Site element N, O, P or S, at least 9 per element (element guard C4 needs >= 6 evaluable).
3. At least 6 species per substituent class that differs from the hold-out-3 alkylamides: aromatic, benzyl, allyl, ether, thioether,
   phosphine substituents, carboxylate / amidate / acyl.
4. At most 9 heavy atoms (limit 15), closed shell, charge -1 / 0, multiplicity 1.
5. No fluorine and no silicon (both confounds of F1.17). No species that needs an ECP basis. No species that loses its site proton to an
   OH/NH group in its own substituent (no amino alcohols, no diamines).
6. Four reserve species of hold-out 3 that were registered but never computed are reused (O8, O9, S7, S8). Their model side was seen on xtb
   geometries in F1.23; no reference exists.

| id | anion | site | class | SMILES A- | SMILES HA | n_heavy | atoms A-/HA |
|---|---|---|---|---|---|---|---|
| N1 | C6H5NH- (anilide) | N | aromatic | `[NH-]c1ccccc1` | `Nc1ccccc1` | 7 | 13/14 |
| N2 | C6H5N(CH3)- | N | aromatic | `C[N-]c1ccccc1` | `CNc1ccccc1` | 8 | 16/17 |
| N3 | C6H5CH2NH- | N | benzyl | `[NH-]Cc1ccccc1` | `NCc1ccccc1` | 8 | 16/17 |
| N4 | CH2=CHCH2NH- | N | allyl | `[NH-]CC=C` | `NCC=C` | 4 | 10/11 |
| N5 | CH3OCH2CH2NH- | N | ether | `COCC[NH-]` | `COCCN` | 5 | 13/14 |
| N6 | CH3SCH2CH2NH- | N | thioether | `CSCC[NH-]` | `CSCCN` | 5 | 13/14 |
| N7 | (CH3)2PCH2CH2NH- | N | phosphine | `CP(C)CC[NH-]` | `CP(C)CCN` | 6 | 17/18 |
| N8 | CH3C(O)NH- (acetamidate) | N | amidate | `CC(=O)[NH-]` | `CC(N)=O` | 4 | 8/9 |
| N9 | C4H4N- (pyrrolide) | N | aromatic | `c1cc[n-]c1` | `c1cc[nH]c1` | 5 | 9/10 |
| N10 | c-C5H9NH- | N | alkyl ring | `[NH-]C1CCCC1` | `NC1CCCC1` | 6 | 16/17 |
| O1 | 4-CH3C6H4O- (p-cresolate) | O | aromatic | `Cc1ccc([O-])cc1` | `Cc1ccc(O)cc1` | 8 | 15/16 |
| O2 | C6H5CH2O- | O | benzyl | `[O-]Cc1ccccc1` | `OCc1ccccc1` | 8 | 15/16 |
| O3 | CH2=CHCH2O- | O | allyl | `[O-]CC=C` | `OCC=C` | 4 | 9/10 |
| O4 | CH3OCH2CH2O- | O | ether | `COCC[O-]` | `COCCO` | 5 | 12/13 |
| O5 | CH3SCH2CH2O- | O | thioether | `CSCC[O-]` | `CSCCO` | 5 | 12/13 |
| O6 | CH3CH2COO- (propanoate) | O | carboxylate | `CCC(=O)[O-]` | `CCC(=O)O` | 5 | 10/11 |
| O7 | C6H5COO- (benzoate) | O | carboxylate | `[O-]C(=O)c1ccccc1` | `OC(=O)c1ccccc1` | 9 | 14/15 |
| O8 | CH3OO- (reserve H3) | O | hetero O-O | `CO[O-]` | `COO` | 3 | 6/7 |
| O9 | n-C3H7O- (reserve H3) | O | alkyl | `CCC[O-]` | `CCCO` | 4 | 11/12 |
| O10 | (CH3)2PCH2CH2O- | O | phosphine | `CP(C)CC[O-]` | `CP(C)CCO` | 6 | 16/17 |
| P1 | C6H5PH- | P | aromatic | `[PH-]c1ccccc1` | `Pc1ccccc1` | 7 | 13/14 |
| P2 | C6H5P(CH3)- | P | aromatic | `C[P-]c1ccccc1` | `CPc1ccccc1` | 8 | 16/17 |
| P3 | C6H5CH2PH- | P | benzyl | `[PH-]Cc1ccccc1` | `PCc1ccccc1` | 8 | 16/17 |
| P4 | CH2=CHCH2PH- | P | allyl | `[PH-]CC=C` | `PCC=C` | 4 | 10/11 |
| P5 | CH3OCH2CH2PH- | P | ether | `COCC[PH-]` | `COCCP` | 5 | 13/14 |
| P6 | CH3SCH2CH2PH- | P | thioether | `CSCC[PH-]` | `CSCCP` | 5 | 13/14 |
| P7 | (CH3)2PCH2CH2PH- | P | phosphine | `CP(C)CC[PH-]` | `CP(C)CCP` | 6 | 17/18 |
| P8 | CH3C(O)PH- (acetylphosphide) | P | acyl | `CC(=O)[PH-]` | `CC(P)=O` | 4 | 8/9 |
| P9 | c-C5H9PH- | P | alkyl ring | `[PH-]C1CCCC1` | `PC1CCCC1` | 6 | 16/17 |
| S1 | C6H5S- (thiophenolate) | S | aromatic | `[S-]c1ccccc1` | `Sc1ccccc1` | 7 | 12/13 |
| S2 | C6H5CH2S- | S | benzyl | `[S-]Cc1ccccc1` | `SCc1ccccc1` | 8 | 15/16 |
| S3 | CH2=CHCH2S- | S | allyl | `[S-]CC=C` | `SCC=C` | 4 | 9/10 |
| S4 | CH3OCH2CH2S- | S | ether | `COCC[S-]` | `COCCS` | 5 | 12/13 |
| S5 | CH3SCH2CH2S- | S | thioether | `CSCC[S-]` | `CSCCS` | 5 | 12/13 |
| S6 | CH3C(O)S- (thioacetate) | S | thiocarboxylate | `CC(=O)[S-]` | `CC(S)=O` | 4 | 7/8 |
| S7 | CH3SS- (reserve H3) | S | hetero S-S | `CS[S-]` | `CSS` | 3 | 6/7 |
| S8 | n-C3H7S- (reserve H3) | S | alkyl | `CCC[S-]` | `CCCS` | 4 | 11/12 |
| S9 | (CH3)2PCH2CH2S- | S | phosphine | `CP(C)CC[S-]` | `CP(C)CCS` | 6 | 16/17 |

- Count: 38 anions (76 structures). Site elements N 10, O 10, P 9, S 9. Classes: aromatic 7; benzyl, allyl, ether, thioether and phosphine 4 each; carboxylate 2; alkyl or alkyl ring 4;
  one each of amidate, acyl, thiocarboxylate, O-O, S-S. Of the 38, 34 are outside the hold-out-3 alkyl/ring class. Heavy atoms over all anions: C 157, N 10, O 20, P 13, S 14.
- Statements with n < 3 per class (amidate, acyl, thiocarboxylate, O-O, S-S, carboxylate) are listed only. Class results are descriptive in any case.
- Not covered: C and halide sites. No statement on C (n = 11 in the constants) or on halides (n = 1 each).
- Geometries, done (`build.out`): Open Babel `--gen3d` from SMILES, then xtb 6.7.1 GFN2 `--opt tight`, gas phase, as in hold-out 3. 76/76 converged.
  For each structure the connectivity (1.25 x covalent radii) stays the same from start to minimum, and A- and HA have the same heavy-atom graph (38/38).
  The acids O6, O7, S6 came out of Open Babel/xtb as the anti conformer (H-X-C=O 180 degrees). The registered rule is the syn conformer: the
  acid H is turned by 180 degrees and xtb re-optimised, giving dihedrals of 0.0 / 0.1 / 0.0 degrees. Final geometries: r2SCAN-3c Opt+Freq from these starts (section 3).
- Cations: not part of hold-out 4. No cation hold-out exists, and H-a is defined for anions only. A cation hold-out needs its own pre-registration (review A rank 4, about 50 core hours).

## 3. ORCA setup and cost (estimate, not measured)

- Protocol as hold-out 3 (`_q0_orca/jobs/H13_*`, `X_dlpno_H13_*`, ORCA 6.1.0, driver `_q0_orca/run_q0.py`). Opt+Freq: `! r2SCAN-3c TightSCF Opt Freq Hirshfeld`, `%pal nprocs 1`, `%maxcore 3000`.
  Single point: `! DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF`, `%pal nprocs 1`, `%maxcore 2800` (`Q0_MAXCORE_CC=2800`).
  A minimum with an imaginary mode is re-optimised once along the mode (F1.4).
- Cost model (`cost_fit.py`, 111 DLPNO and 111 Opt+Freq jobs of hold-outs 1-3, all 1 core): DLPNO core seconds = exp(-10.708) Nbf^2.99, scatter factor 1.34.
  Opt+Freq core seconds = exp(-10.709) Nbf^2.52. Nbf is the ORCA count: H 23, C/N/O 52, P/S 75, reproduced exactly on 111/111 logs. Measured: hold-out 3 took 49.8
  core hours for 20 species (DLPNO 47.7, Opt+Freq 2.0, largest job 2.94 h). Hold-out 2 took 23.2.
- Hold-out 4, 38 species, 152 jobs plus re-optimisations: **60.5 core hours** (DLPNO 57.6, Opt+Freq 2.9). Range 45-81 from the fit scatter.
  Largest job 1.6 h (P2/P3 HA, Nbf 646). Per element: N 16.3, O 14.4, P 17.8, S 11.9.
- Wall time with at most 8 single-core jobs at once (8 x 2800 MB = 22.4 GB): about 8 h. Opt+Freq phase about 0.5 h, then DLPNO about 7.5 h, largest jobs first.
  The N+P subset alone (option c) costs 34 core hours, about 4.5 h.

## 4. Criteria (fixed now; not to be changed after reference data exist)

Evaluable species: anion and acid both have Opt+Freq ok, 0 imaginary modes after the final optimisation, DLPNO ok, and r2SCAN-3c connectivity equal to the
xtb start. For O6, O7 and S6 the acid must also still be syn (|H-X-C=O| < 90 degrees). A failing pair is excluded and listed, never replaced.
Model side: `-sp -verbosity 2` on the r2SCAN-3c geometries, both arms (default; V1a flags of section 1), md5 af2ddea1, `-gfnff.cache_topology false`,
`-threads 1`, a fresh directory per run. Gates as in Q29: term rows sum to the total within 1e-6 Eh, PA = sum dT. Residuals use the frozen constants of section 1.

Counted (H-a only; R1 = MAD(H-a)/MAD(K), R2 = MAD(H-a)/MAD(M0), pooled over all evaluable species):
- **C1** R1 <= 0.85.
- **C2** upper limit of the 95 % paired percentile bootstrap of R1 < 1.00 (species with replacement, one index vector for all arms, 5000 draws, seed 20261213).
- **C3** R2 <= 0.60.
- **C4** element guard: no site element with >= 6 evaluable species has MAD_Z(H-a) > 1.10 x MAD_Z(K).

Verdict: **passed** when C1-C4 all hold. **Refuted** when R1 >= 0.95 or the lower 95 % limit of R1 is > 0.85. Otherwise **not decidable**.
With fewer than 30 evaluable species (80 % of 38), or fewer than 6 in any site element: report only, no verdict.
Multiplicity: one primary hypothesis whose criteria are a conjunction (an intersection-union test, so no Bonferroni correction; M_eff = 1). H-b, V1a, D and A are descriptive.

Reported, not counted:
- MAD of every arm.
- R1 and R2 with constants from the 35 training anions only (the Q29 setting).
- Per element and per class: MAD, R1, bias.
- Spearman rho(prediction, PA_DLPNO), pooled and within element.
- The species ranking by |err(H-a)| - |err(K)| and the five largest H-a errors.
- R2 interval.
- Per-species term table (`dT` groups, as Q29 `holdout_terms.csv`).

## 5. Power (simulation, `power.py`, seed 20261213, 2000 simulated sets x 1000 inner bootstrap draws)

Basis 1 = the Q29 setting: residuals of the 54 hold-out anions with constants from the 35 training anions (observed R1 0.638, n = 54; N/O/P/S only 0.621, n = 50;
per element N 0.51 (21), O 1.94 (7), P 0.27 (16), S 0.66 (6)). Basis 2 = leave-one-set-out: each of the four sets is predicted with constants from the other three
(pooled R1 0.894, n = 85; N/O/P/S 0.956, n = 74; per element N 0.85, O 1.42, P 0.81, S 0.71). Paired draws with replacement. The null swaps the H-a and K residual
of a drawn species with probability 0.5.

| basis | composition | n | pop. R1 | P(pass C1-C4) | P(pass C1-C3) | P(refuted) | null: P(pass C1-C4) |
|---|---|---|---|---|---|---|---|
| 1 | as the 54 (N-, P-heavy) | 30 / 38 / 50 / 76 | 0.62 | 0.60 / 0.53 / 0.32 / 0.07 | 0.67 / 0.76 / 0.84 / 0.96 | 0.02 / 0.01 / 0.01 / 0.00 | 0.03 / 0.03 / 0.01 / 0.02 |
| 1 | registered N10 O10 P9 S9 | 20 / 38 / 76 | 0.81 | 0.14 / 0.04 / 0.01 | 0.14 / 0.18 / 0.34 | 0.20 / 0.15 / 0.06 | 0.04 / 0.02 / 0.02 |
| 2 | as the pool | 38 / 76 | 0.96 | 0.04 / 0.02 | 0.04 / 0.04 | 0.51 / 0.52 | 0.04 / 0.02 |
| 2 | registered N10 O10 P9 S9 | 38 / 76 | 0.99 | 0.02 / 0.01 | 0.02 / 0.01 | 0.60 / 0.63 | 0.02 / 0.02 |
| 2 | N+P only (`np_design.out`) | 19 / 38 | median 0.84 | 0.13 / 0.12 | - | 0.34 / 0.30 | 0.05 / 0.03 |

- Answer to the task: an effect of R1 = 0.64 at the observed scatter reaches 80 % power for C1-C3 at n of about 50 (0.84; 0.76 at n = 38), in the composition of the 54.
  C4 caps the power at 0.60 (n = 30) and lowers it as n grows. The reason is that O (n = 7, H-a/K 1.94) trips the guard more often in larger samples.
- The registered composition gives O and S the weight the task asks for. There, H-a's expected advantage shrinks to R1 0.81 even under basis 1.
- Basis 2 is the design's own constant source (all earlier anions). Under it the pass probability equals the false-pass rate. The test is sharp against "no effect"
  (false pass 0.01-0.04, refuted 0.6) and weak against "the Q29 effect is real".
- The choice n = 38 is a compromise between the task minimum (N, O, P, S each >= 6 after exclusions) and cost. More species would lower the chance of passing
  (C4), not raise it.

## 6. What the results mean (decision tree, fixed now)

| result | meaning | next step |
|---|---|---|
| passed | the Coulomb-damped V1a PA carries to 38 new anions, O included | build one opt-in switch: Coulomb response of a charged EEQ fragment damped with one global factor (0.4, Q < 0), combined with the existing V1a opt-in. One new number, element-form constants of the existing CSR table, no group parameter. The energy form (review A S2, mu/eta of the fragment) must reproduce the diagnostic and pass the FD gradient gate. Then the scorecard follow-up (below) decides about a default |
| refuted | the post-hoc variant was a property of the 54 anions | close the line "Coulomb damping of the anion PA" (review A step 2 and S2 for anions). Keep CSR constants + V1a opt-in. Hold-out 4 data are not used to refit a factor |
| not decidable | no conclusion | no build and no more ORCA without a new operator decision. Name what is missing (O or S n, interval width). Hold-out 4 counts as used; any later test needs new species |
| < 30 evaluable | - | report only |

Scorecard follow-up (a separate next step, not part of this hold-out): a Coulomb damping of charged fragments acts on IL16, AHB21, CHB6, the 7
proton-transfer scans, G21EA/G21IP and the SN2 sentinels (Q0). Only a built switch can be scored there. The rule of hold-out 3 applies: each sentinel set
not worse than +1.0 kcal/mol against b2, neutral and cationic structures bitwise equal to off.

## 7. Open points, assumptions, risks

1. **Post-hoc factor and variant** (largest risk): chosen on the 54 after six variants. Leave-one-set-out on existing data already misses C1 (0.894, n = 85).
   The likely outcome is "refuted", which costs about 60 core hours (option b in section 0).
2. **Composition and constant source decide the effect**: the Q29 0.64 needs training-only constants and an N/P-heavy sample. H-a is worse than K for O
   (1.94 Q29, 1.42 leave-one-set-out), so C4 is likely to trip on O.
3. H-a is a diagnostic on term differences, not an energy term. A pass does not give a force field: review A puts the realistic gain of the S2 form at 18-20 rather than 14 (estimate).
4. V1a weakens the N-C bond in react MD (Q24/Q25: N-C <= 1.7 A in 25/30 and 23/30 seeds against 30/30 for b2; the bond term carries 100 % of the difference). The Q26 cluster ratio is 0.92. This hold-out does not test that.
5. Coulomb damping touches IL16, AHB21, PT scans and other charged sets that are not in the hold-out (scorecard follow-up, section 6).
6. One conformer per structure, from Open Babel. The flexible ether, thioether and phosphine chains (N5-N7, O4, O5, O10, P5-P7, S4, S5, S9) can reach
   several kcal/mol of conformer noise. The intramolecular X-H...Y contacts in the HA are taken as found. The acids follow the syn rule.
7. Allyl and benzyl amides/phosphides are not the most stable isomer: allylic or benzylic C-H is more acidic than N-H. Optimisation keeps the N/P site
   because there is no barrier-free path; the connectivity gate catches a shift. Acetamidate, thioacetate and acetylphosphide are delocalised, and
   their site is set by the registered proton position.
8. V1a fires at saturated N/P sites only. At aromatic and amidate N/P (N1, N2, N8, N9, P1, P2, P8) the H-a arm equals "default + Coulomb x 0.4".
   That is intended, but it dilutes any V1a part of the effect.
9. Cost model scatter is a factor 1.34. DLPNO TightPNO, the missing ZPE and gas phase are part of the target, as in F1.4.

## 8. Operator decision

(empty; to be filled by the operator before the first ORCA job: option a / b / c of section 0; no criterion of section 4 may change after this entry.)
