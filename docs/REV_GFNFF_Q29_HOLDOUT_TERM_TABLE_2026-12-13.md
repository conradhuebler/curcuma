# Q29: energy-term table of the 54 hold-out anions and the term-resolved damping criterion (Dec 13, 2026)

AI-generated, machine-evaluated, not reviewed by a human. Measurement only: no source change, no commit. Units kcal/mol, kJ/mol in brackets (x 4.184); every
number carries n. Pre-registration: `test_cases/revgfnff_q29/PREREG.md` (written before any run). Scripts and data: `test_cases/revgfnff_q29/`
(`run_terms.py`, `evaluate.py`, `evaluate.out`, `evaluate.json`, `holdout_terms.csv`; run directories `runs_def`, `runs_v1a` not for commit).
Sources: review A `REV_GFNFF_FABLE_REVIEW_POTENTIAL_A_2026-12-13.md`, review B `..._B_...`, F1.19/F1.10 in `REV_GFNFF_Q2A_ATOMIC_CLOSURE_2026-12-05.md`.
PA = E(HA) - E(A-); dT_t = T_t(HA) - T_t(A-); err = PA_model - PA_DLPNO.

## 1. Answer in plain words

- The term-resolved damping ("Bond removed, Coulomb x 0.4") does NOT pass the criterion of review A on the 54 hold-out anions. Pooled n = 54, constants
  from the 35 training anions: MAD 19.00 (79.5) for the damping, 16.15 (67.6) for "element constant on the PA, model ignored", 27.58 (115.4) for the plain
  model with an element constant (M0). R1 = damping / constant = 1.176 (95 % 0.998-1.393; threshold <= 0.85), R2 = damping / M0 =
  0.689 (95 % 0.568-0.858; threshold <= 0.6). Both fail. The damping is better than M0 (0.69) but not better than ignoring the model.
- The term claims of review A do not transfer either: on the hold-out the bond term correlates +0.44 with the reference (training -0.15), the Coulomb term
  +0.39 (training +0.70), and the Coulomb scale factor is 0.25 (training 0.45). The pattern depends on the hold-out set and on the element (section 4).
- Why A and B give different constants for hold-out 3: A uses constants from the 69 tuning anions (35 training + hold-out 1 + hold-out 2), i.e. a constant
  from other species (MAD 8.4); B uses leave-one-out inside hold-out 3 itself (MAD 3.8), i.e. the constant is drawn from the 19 other alkylamides/phosphides.
  Same data, different constant source. Constants from the 35 training anions alone give 16.3; in-sample 3.4 (section 2).

## 2. Reproduction of the review numbers (stored old-b2 data, md5 a8c2bedf; the new-b2 rerun gives the same values)

| number (review) | reproduced | n | status |
|---|---|---|---|
| A: LOO "Bond removed, Coulomb x 0.4 fixed", anions 28.5 -> 14.3 | M0 28.46 (119.1) -> 14.30 (59.8) | 31 | LOO inside the training set, factor chosen after seeing the data (A says so itself): in-sample |
| A: same, cations 24.6 -> 7.3 | 24.58 (102.9) -> 7.33 (30.7) | 29 | in-sample, no cation hold-out exists |
| A: "element constant on the PA" 22.2 / 15.2 | 22.20 (92.9) / 15.23 (63.7) | 31 / 29 | LOO |
| A: within-element r(Bond) -0.15/-0.09, r(Coulomb) +0.70/+0.80 | -0.15/-0.09, +0.70/+0.80 | 31 / 29 | in-sample |
| A: Coulomb fitted factors 0.45 / 0.37 ("2.2-2.7 too large") | scale b 0.45 / 0.37 = 1/b 2.2 / 2.7; sd ratio Coulomb/DLPNO only 1.55 / 2.17 | 31 / 29 | in-sample; the "2.2-2.7" is 1/b, not the ratio of standard deviations |
| A/B: one factor lambda 0.288 on the whole PA | 0.288 | 31 | fitted on training |
| A/B: hold-out ratio MAD(lambda)/MAD(1) 0.47 / 0.60 / 0.71 | 0.469 / 0.602 / 0.706 (32.71 -> 15.35, 26.29 -> 15.82, 25.30 -> 17.85) | 14 / 20 / 20 | true hold-out (constants and lambda from the 35 training anions only) |

Hold-out 3 (n = 20: N 12, P 8), MAD in kcal/mol (kJ/mol), four constant sources, old-b2 stored data:

| constant source | PA only, model ignored | M0 (b2 error) | V1a error | class |
|---|---|---|---|---|
| (i) 35 training anions only | 16.28 (68.1) | 25.30 (105.9) | n/a | out-of-sample |
| (ii) 69 tuning anions (35 + hold-out 1 + 2) | 8.44 (35.3) | 18.00 (75.3) | 12.64 (52.9) (constants frozen in the pre-registration) | out-of-sample for hold-out 3 (hold-out 1 and 2 were already used) |
| (iii) hold-out 3 itself | 3.41 (14.3) | 15.52 (64.9) | 10.69 (44.7) | in-sample |
| (iv) leave-one-out inside hold-out 3 | 3.81 (15.9) | 17.04 (71.3) | 11.77 (49.2) | LOO inside the set, not independent: needs the reference PA of the class |

Review A's 8.4 / 12.6 / 18.0 are column (ii); review B's 3.8 / 11.8 / 17.0 are column (iv). The cause of the gap 8.4 versus 3.8 is the mean reference PA:
N hold-out 3 -402.99 (n = 12, sd 3.60), 35 training -382.51 (n = 6, sd 31.28), 69 tuning -393.27 (n = 15, sd 21.56); P -375.70 (n = 8), -367.57 (n = 6),
-372.20 (n = 14). The 20 alkylamides/phosphides have a nearly uniform reference PA that differs from the training N/P mean by 20.5 (N) and 8.1 (P)
kcal/mol. Only (iv) and (iii) know this class. The ratio V1a/b2 of 0.702 itself (n = 20) is a true hold-out with constants frozen beforehand; the
statement "a constant hits hold-out 3 at 3.8" is not a prediction.

## 3. Criterion (review A, step 1) on the 54 hold-out anions, new b2 (md5 af2ddea1, 108 single points per arm, 217 structures x 2 arms, 0 failed runs)

Gates: the energy rows sum to the total energy within 5.0e-9 Eh (434 runs); PA = sum of dT within 6.1e-6 kcal/mol; the binary md5 is unchanged after the runs.
New b2 against the stored old-b2 PA: median +0.00, max 0.33 on the 54 hold-out anions, max 0.00 on the 35 training anions; the reproduction in section 2
therefore holds unchanged for the new b2.

Criterion verbatim (review A): "Liegt dort 'Bindung entfernt, Coulomb x 0,4' nicht unter 0,85 x 'nur Elementkonstante', ist Schritt 2 eine Eigenheit der 64 Spezies"
and "(Kriterium vorab: <= 0,85 x Elementkonstante auf die PA und <= 0,6 x M0)".

| arm | MAD M0 | MAD constant (PA) | MAD damping | R1 = damping/constant [95 %] | R2 = damping/M0 [95 %] | verdict |
|---|---|---|---|---|---|---|
| default (new b2), n = 54 | 27.58 (115.4) | 16.15 (67.6) | 19.00 (79.5) | 1.176 [0.998, 1.393] | 0.689 [0.568, 0.858] | not passed (R1 and R2 above threshold) |
| V1a (`rev_anion_hyb_protonated`, N,P), n = 54 | 19.47 (81.5) | 16.15 (67.6) | 19.35 (80.9) | 1.198 [1.015, 1.420] | 0.993 [0.766, 1.351] | not passed |

By set and element (default arm; R1 / R2): hold-out 1 n = 14 0.84 / 0.54; hold-out 2 n = 20 1.43 / 0.68; hold-out 3 n = 20 1.29 / 0.83; C n = 4 0.50 / 0.27;
N n = 21 1.06 / 0.66; O n = 7 1.49 / 0.57; P n = 16 1.84 / 1.09; S n = 6 1.42 / 1.38. Only hold-out 1 (delocalised and carbon anions, reference sd 21.2) reaches
R1 <= 0.85 (borderline, n = 14) and R2 <= 0.6; hold-outs 2 and 3 have reference sd 8.1 and 5.2, where a constant is hard to beat (review A says so). This sub-division
was not registered and does not change the verdict. Training anions, new b2, LOO (n = 31): M0 28.46, constant 22.20, damping 14.30 (identical to the old b2).
Bootstrap resamples the 54 species; the uncertainty of the training constants is not included.

Not counted, additional variants on the 54 (constants from training; three variants were written into the script before the first look but are not in the
pre-registration; one fitted factor): default arm: Bond removed Coulomb x 1 28.13 (117.7); Bond kept Coulomb x 0.4 17.04 (71.3); Bond x 0.4 and Coulomb x 0.4
16.68 (69.8); Coulomb factor fitted on training (0.47, Bond removed) 19.83 (83.0). V1a arm: 28.43 (119.0); 10.30 (43.1); 12.80 (53.5); 20.22 (84.6).
The V1a arm with "Bond kept, Coulomb x 0.4" (10.30, ratio to the constant 0.64) is the only variant clearly below the constant. It was found after looking at six
variants on the hold-out, and on the 31 training anions the same variant gives 21.89 (91.6) against the constant 22.20 (LOO): treat it as a hypothesis, not a result.

## 4. Terms on the hold-out (default arm, within-element centred, n = 54 unless stated)

Term groups: AngTors = Angle + Dihedral + Inversion + sTors; Coulomb = the Coulomb row (EEQ pair, linear and hardness self term); Disp = Dispersion + ATM + BATM;
Rep = both repulsion rows; HBXB = H-bonds + X-bonds; Rest = OverCoord. Pooled over elements; r = Pearson with the reference PA; b = cov/var(dT);
sd ratio = sd(dT) / sd(reference PA).

| group | sd(dT) | sd(DLPNO) | sd ratio | r (54) | b | training r (n = 31, new b2) | training b |
|---|---|---|---|---|---|---|---|
| Bond | 17.13 | 10.79 | 1.59 | +0.44 | +0.27 | -0.15 | -0.16 |
| Coulomb | 16.68 | 10.79 | 1.55 | +0.39 | +0.25 | +0.70 | +0.45 |
| AngTors | 1.21 | 10.79 | 0.11 | +0.09 | +0.77 | +0.42 | +6.08 |
| Disp | 0.55 | 10.79 | 0.05 | -0.35 | -6.90 | -0.38 | -38.0 |
| Rep | 1.41 | 10.79 | 0.13 | -0.54 | -4.10 | -0.27 | -2.99 |
| HBXB, Rest | 0.00 | 10.79 | 0.00 | not evaluable | | | |
| Other (all but Bond, Coulomb) | 1.90 | 10.79 | 0.18 | -0.44 | -2.51 | +0.01 | +0.10 |

By hold-out set (r Bond / r Coulomb / sd ratio Coulomb): hold-out 1 n = 14 +0.76 / +0.78 / 1.10; hold-out 2 n = 20 +0.16 / +0.06 / 2.17; hold-out 3 n = 20 +0.66 / -0.19 / 2.37.
By element (r Bond / r Coulomb / sd ratio Bond / sd ratio Coulomb): C n = 4 +0.81 / +0.98 / 0.61 / 0.86; N n = 21 +0.31 / +0.32 / 3.51 / 2.57;
O n = 7 -0.02 / +0.73 / 2.75 / 2.68; P n = 16 +0.85 / -0.73 / 1.64 / 1.57; S n = 6 +0.84 / +0.19 / 1.22 / 2.60. Halides F, Cl, Br, I: n = 0 in the hold-outs, not
evaluable. In P the bond (r +0.85) and the Coulomb term (r -0.73) cancel: the model PA has sd 3.9 against term sds 12.0 and 11.6. Elements with n = 4 to 7 carry
little weight. All 54 rows: `holdout_terms.csv`.

Review A's term claims, as registered: T1 "Bond carries no correct signal, r(Bond) < +0.30": r = +0.44 (n = 54), not confirmed (per set +0.76/+0.16/+0.66,
so the bond term does carry some of the reference variation here, mainly in P, S, C). T2 "Coulomb correct but too strong, r >= +0.50 and b in [0.25, 0.60]":
r = +0.39, b = 0.25 (1/b = 4.0), not confirmed; b per set 0.71 / 0.03 / -0.08, i.e. not a stable factor. The over-response of the Coulomb term itself
(sd ratio 1.6 to 2.7 by element, except C 0.86) is confirmed; whether its direction is right is not.

## 5. Reading and limits

- Verdict: not passed. By review A's own dependency (steps 2 and 3, S1 and S2, only if step 1 passes) the registered path stops here; the cheaper stand "CSR constants +
  V1a for N/P" remains. The decision is the operator's.
- The criterion compares with the constant per element, which on hold-outs 2 and 3 (reference sd 8.1 and 5.2) is a strong competitor because the reference PA barely varies
  there; the 54 anions contain 21 N and 16 P of this type. Anions with a strongly varying reference (hold-out 1, n = 14) came closest (R1 0.84).
- Not shown: any cation hold-out (none exists); halide anions; non-r2SCAN-3c geometries; gas phase, one conformer, no ZPE.
- Late decisions, named: (1) tables of section 7 of `evaluate.out` (per-element all groups, CSV, V1a post hoc LOO) added after the first look, descriptive only; (2) the four
  extra variants in section 3 are not in the pre-registration; (3) per-set and per-element ratios are descriptive; (4) the training constants were recomputed under the new binary (PREREG D6),
  which turned out to be identical to the stored ones for the 35 anions; (5) "not decidable" was defined for the case that the point estimates pass; it did not occur.
- Status: AI-generated, machine-evaluated; human review pending. No label above is a validation.
