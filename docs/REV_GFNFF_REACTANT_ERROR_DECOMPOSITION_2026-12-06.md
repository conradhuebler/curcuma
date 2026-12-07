# RWP-Q: decomposition of the SN2 reaction-energy error of the separated species (Dec 6, 2026)

🤖 AI-generated, ⚙️ machine-measured, human review pending. No source change. Script
`test_cases/revgfnff_q2b_evb/reactant_decomposition.py`; output `_decomp/reactant_decomposition.out`, numbers
`_decomp/reactant_decomposition.json`, run cache `_decomp/cache.json` (untracked). Binary `release_m/curcuma` (CPU, md5
`4f685d2daa2a`, HEAD `4fd58866`). Reference data `_q0_orca/` (Q0, P5-P7). All energies kcal/mol; MAD / median |.| / max |.| (n).

## Question and exact split

Stage 2b of Q2b ([REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md](REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md)) found that the
separated species alone put a floor of 18.8 under the forward-barrier MAD (b2 + CSR, n = 18 asymmetric TS). Which model
quantity sets it? With fwd = I + R/2 (I intrinsic, R reaction error), the floor is mean |R|/2. The reaction
R(X,Y): X- + CH3Y -> Y- + CH3X splits exactly into

- P(X,Y): X- + HY -> Y- + HX (proton exchange; only the anion/charge-state energy differs) and
- N(X,Y): CH3Y + HX -> HY + CH3X (neutral metathesis; C-X against H-X bond energy).

Per group: PA(X) = E(HX) - E(X-), MCA(X) = E(CH3X) - E(X-), D(X) = MCA - PA = E(CH3X) - E(HX); R = MCA(X) - MCA(Y),
P = PA(X) - PA(Y), N = D(X) - D(Y). PA and MCA lack E(H+) and E(CH3+), D lacks the free-atom energies (0 in curcuma):
each per-group error is defined only up to one constant (gauge F = 0 below, as in Q1/Q2a); pair errors are gauge free.
Sign: PA here is minus the proton affinity (task definition). 9 groups (F, Cl, Br, I, OH, SH, CN, NH2, PH2) give
8 independent values per quantity; the 18 pairs (Q18 = 14 asymmetric DLPNO TS of Q1 + 4 iodine TS of P6) and the 36
possible pairs are differences of these 8.

## Data and checks

- New ORCA jobs (P7, `_q0_orca/gen/make_inputs_p7.py`, backup `manifest_before_p7.json`; old 785 entries unchanged):
  r2SCAN-3c Opt+Freq of HF, HCl, HBr, HI, H2O, H2S, HCN, NH3, PH3 (all n_imag 0) and DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO
  single points on them (HI with the P6 iodine block aug-cc-pVTZ-PP + SK-MCDHF-RSC ECP); 18/18 ok, 4 cores, ~0.1 core-h.
  The P7 r2SCAN-3c energies of HF, HCl, H2O equal the existing B2 minima to < 1e-8 Eh.
- Geometry of every DLPNO input = r2SCAN-3c geometry (max 5e-7 A, n = 27). curcuma: `-sp`, fresh directory, 27 species x 7
  variants = 189 runs, 0 failed; sum of printed terms + CSR offset = SP energy within 5e-9 Eh; Coulomb split
  (E_lin = -sum q x, E_hard = 1/2 sum A_ii q^2, E_pair) from the last Phase-2 EEQ system = printed Coulomb within 1.3e-6 Eh (n = 189).
- Reproduction: b2 MCA errors rel. F equal Q1 (Cl +61, Br +51, OH +156, SH +140, CN +70); b2 + CSR equals Q2a T3
  (Cl +6, Br -9, OH -24, SH -37, CN -87); b2 + CSR Q18 median |R| 26.5, max 92.7, mean |R|/2 = 18.85 (stage 2b: 26.5, 92.7, 18.8).
- Variants: `b2` (`-method revgfnff`), `b2_csr` (+ `rev_charge_state_ref true`, built-in table = T3), `gfnff`, `b0`, `sqe`
  (`rev_charge_model sqe`), diagnostics `b2_ionic0` (`rev_well_strength_ionic 0`) and `b2_ionicH` (`rev_well_strength_ionic_h true`).
  `sqe` equals `b2` on all 27 species (single fragments; as in Q1).

## Result 1: P carries the reaction error, N is small

| variant | set | R | P (proton exchange) | N (neutral metathesis) | corr(P,N) |
|---|---|---|---|---|---|
| b2 | Q18 | 66.0 / 65.5 / 156 (18) | 58.8 / 56.3 / 138 (18) | 10.8 / 10.7 / 23.8 (18) | +0.70 |
| b2_csr | Q18 | 37.7 / 26.5 / 93 (18) | 47.8 / 41.1 / 111 (18) | 10.8 / 10.7 / 23.8 (18) | -0.81 |
| b2_csr | all 36 | 49.5 / 32.2 / 137 (36) | 57.8 / 46.9 / 152 (36) | 9.8 / 7.5 / 26.8 (36) | -0.18 |
| gfnff | Q18 | 62.3 / 55.9 / 146 (18) | 60.0 / 56.9 / 139 (18) | 6.3 / 6.0 / 13.9 (18) | +0.40 |
| b0 | Q18 | 80.0 / 66.6 / 179 (18) | 76.8 / 70.9 / 177 (18) | 27.4 / 25.4 / 59.8 (18) | -0.07 |
| b2_ionic0 (diag.) | Q18 | 62.2 / 58.9 / 146 (18) | 58.8 / 56.3 / 138 (18) | 6.6 / 6.3 / 14.4 (18) | +0.49 |
| b2_ionicH (diag.) | Q18 | 66.0 / 65.5 / 156 (18) | 67.6 / 70.3 / 164 (18) | 5.2 / 5.2 / 11.1 (18) | -0.42 |

Q14 (without I) gives the same picture (b2_csr R 40.1, P 50.6, N 11.3). With b2 + CSR, P is larger than R: CSR
over-corrects the anions and N cancels part of it (corr -0.81). Floor of the forward MAD at I = 0 if P were zero:
N MAD/2 = 5.4 (b2), 3.2 (gfnff), 3.3 (b2_ionic0), 2.6 (b2_ionicH), n = 18, instead of 18.8.

## Result 2: per-group errors (curcuma - DLPNO, gauge F = 0; 9 groups, 8 independent)

| variant | qty | F | Cl | Br | I | OH | SH | CN | NH2 | PH2 |
|---|---|---|---|---|---|---|---|---|---|---|
| b2 | PA | 0 | +54.4 | +37.6 | +80.0 | +138.2 | +118.4 | +46.0 | +107.4 | +102.4 |
| b2_csr | PA | 0 | -1.1 | -22.1 | -24.2 | -41.6 | -58.5 | -110.6 | -54.3 | -152.0 |
| b2 = b2_csr | D | 0 | +6.9 | +13.4 | +18.1 | +18.0 | +21.3 | +23.8 | +26.8 | +20.5 |
| gfnff | D | 0 | -6.5 | -1.6 | +1.8 | +6.4 | +5.0 | +7.4 | +12.3 | +5.1 |
| b2_ionic0 | D | 0 | -6.5 | -1.6 | +1.9 | +8.0 | +5.0 | +7.4 | +12.4 | +5.2 |

Mean-gauge residuals (constant fitted, the model's effective E(H+)): b2_csr PA, 8 groups without PH2: MAD 27.2
(F +39, Cl +38, Br +17, I +15, OH -3, SH -19, CN -72, NH2 -15); D: b2 MAD 6.5 (F -17 ... NH2 +10), gfnff 4.4, n = 9.
PH2 has no anion entry in the CSR table (P absent): its CSR PA error is -152 rel. F (-100 mean gauge); no Q18 pair contains PH2.

## Result 3: halogens - the atomic electron affinity carries the PA error

Free atoms have E = 0 in curcuma, so E(HX) - E(X-) = -BDE(H-X) - IE(H) + EA(X), i.e. error(PA) = error(EA) - error(BDE).
Reference EA: Q0 atom table, CCSD(T)/aug-cc-pVQZ (F 77.9, Cl 83.2, Br 80.7), I r2SCAN/def2-QZVPPD integer occupation (75.1;
mixed levels with DLPNO, uncertainty a few kcal/mol). n = 1 per halogen, gauge F.

| variant | X | EA err | BDE(H-X) err | BDE(C-X) err | PA err | MCA err | D err |
|---|---|---|---|---|---|---|---|
| b2 | Cl | +49.1 | -5.3 | -12.2 | +54.4 | +61.3 | +6.9 |
| b2 | Br | +56.5 | +18.9 | +5.5 | +37.6 | +51.0 | +13.4 |
| b2 | I | +101.0 | +21.0 | +2.9 | +80.0 | +98.1 | +18.1 |
| b2_csr | Cl / Br / I | -6.4 / -3.2 / -3.2 | as b2 | as b2 | -1.1 / -22.1 / -24.2 | +5.9 / -8.7 / -6.1 | as b2 |
| b2_ionic0 | Cl / Br / I | as b2 | as b2 | +1.1 / +20.5 / +19.1 | as b2 | +47.9 / +36.0 / +81.9 | -6.5 / -1.6 / +1.9 |

Without CSR the halide PA error is 90-126 % EA error (the model EA is the EEQ self-energy of the free ion, 554-652 against
75-83). CSR T3 removes the EA part (|EA err| <= 6.4); what is left for Br/I (-22, -24) is H-Br/H-I over-bound relative to
H-F by 19-21 (n = 1 each).

## Result 4: model terms

- PA (b2, rel. F): the variation comes from the Coulomb hardness term of the anion, E_hard: +70 (Br) to +222 (NH2);
  Pearson r with the PA error +0.87 (n = 9); E_lin and E_pair partly compensate (r -0.56, -0.52). Bond +15 to +32, CN -66
  (H-C instead of a bond to a heavy atom), dispersion |.| <= 0.1, angle <= 2, repulsion -2 to -10. Dispersion and
  inter-species Coulomb play no role (isolated species). With CSR the CSR column (-55 to -254) replaces most of E_hard.
- D (neutral, b2 rel. F): the bond term differs between variants; the Coulomb pieces of the polar groups (F, OH, NH2)
  are each 35-76 in magnitude but cancel to <= 10 within D. b2 against gfnff changes only the bond term of CH3X
  (HX unchanged): CH3F -16.5, CH3OH -4.9, CH3Cl -3.1, CH3NH2 -2.1, CH3Br -1.5. These equal the Pauling ionic depth of the
  b1s/b2 strength well, 8 (chi_C - chi_X)^2 = 16.4 (F), 6.3 (O), 3.0 (Cl), 1.9 (N), 1.3 (Br) (Pauling chi from memory; the
  b2 - b2_ionic0 D differences reproduce them to 0.1), applied to C-X but not to H-X (`rev_well_strength_ionic_h` false).
  This asymmetry is what makes N worse in b2 (10.8) than in gfnff (6.3, n = 18).

## Findings (with counter-question)

1. **The separated-species error is the anion charge-state energy (P), not the neutral bonding (N).** Q18: P MAD 58.8 /
   47.8 (b2 / b2_csr) against N 10.8; all 36 pairs: P 53.7 / 57.8 against N 9.8. Refuted if a second set of anions of the
   same elements shows N errors of the size of P; not measured (no such data).
2. **For the halides the P error is the free-atom EA error of the model** (Cl +49, Br +57, I +101 rel. F, n = 1 each);
   it is atomic and element specific, and CSR T3 already removes it (residual |EA err| <= 6.4). Refuted if the EA reference
   (mixed CCSD(T)/r2SCAN levels) is off by > 10 for I; not checked at DLPNO level (no DLPNO atoms).
3. **For OH, SH, CN, NH2, PH2 the P error with CSR is still -42 to -152 rel. F** (mean-gauge MAD 27, n = 8 without PH2;
   CN -72, halides +15 to +39). The present anion entries (fitted on APA7/BH76RC at an older base, ridge-shrunk) do not
   reproduce the DLPNO PAs; P has no entry. No EA/BDE split exists for these groups here (no DLPNO radicals).
4. **N in b2 is set by the Pauling ionic well depth applied to C-X but not H-X**: b2 N MAD 10.8 -> 6.6 with ionic 0
   and 5.2 with ionic on X-H (n = 18); the F group alone moves by 16.4. Refuted if `rev_well_strength_ionic` off leaves
   the F D error unchanged: measured, it does not (F: -16.5 -> -3.3 mean gauge). Caveat: the ionic depth was chosen for
   W4-11 atomisation energies and is off on X-H because of proton-transfer barriers (PARAM help: +1 to +40 MAD on PX13,
   WCPT18, PArel, TAUT15); neither trade-off is measured here.
5. **Remaining neutral pattern** (gfnff/b2_ionic0, mean gauge): Cl -10, NH2 +9 to +11, rest within +-5 (n = 9); NH2 carries
   the largest D error in every variant except b0.

## What the data cannot separate

- One anion per element: F, Cl, Br, I, O (OH-), S (SH-), P (PH2-) each occur in exactly one anion, N in NH2- and CN-,
  C only in CN-. A per-element anion offset (CSR form) has 9 free values for 8 gauge-free PA differences: it fits this set
  exactly for any element-specific or group-specific cause. Element vs group (valence state) is not separable here.
- D: the attached atom is F, Cl, Br, I, O, S, N, P and C(sp) - one group per attached element; a C-X/H-X pair correction
  per element likewise fits exactly and cannot be tested on these data.
- EA vs H-X bond energy for the polyatomic groups (no DLPNO radicals); Q2a found the atomic closure wrong by ~145 for
  OH/NH2/CH3, so the element offset of a polyatomic anion is not the atom's.

## Element-specific correction (sketch only, not built)

- **Anion charge-state offset per element (the existing CSR form)**, refit on the b2 base with a P entry, the halides kept
  on the atomic closure (T3). Size of the needed change, b2_csr mean gauge: halides about -15 to -39, CN about +72, P about
  +100 kcal/mol per unit charge. Gain if exact: forward floor 18.8 -> 5.4 (b2) or ~3 (with the N fix), n = 18. The refit
  must be tested out of sample: second anion per element (CH3O-, HCOO-, CH3S-, CH3NH-, HC2-, CH3PH-, CH3- with their neutrals
  and methyl compounds, ~20 DLPNO single points, the P7 cost scale says < 1 core-h). Without that test a refit on these 9
  groups is a group table in disguise.
- **Neutral N**: make the Pauling ionic depth consistent between C-X and H-X (either 0 on both, or on both with the
  proton-transfer sets as guard). Element-pair quantity (chi of both atoms), design-rule compatible. Gain on N: 10.8 -> 5-7.

## Limits

Gas phase, electronic energies, no ZPE; single points on r2SCAN-3c geometries for curcuma and DLPNO; reference
DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO (no CBS, no T1/D1 diagnostics); iodine with aug-cc-pVTZ-PP/ECP (P6 keyword, not validated);
EA references at other levels (mixing error not measured); 9 groups, one geometry each; HCN is the C-protonated isomer
(the C-bonded one as in CH3CN); `sqe` charges are not the SQE solution (Q1). Not measured: TS, complexes, solvated species.
