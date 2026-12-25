# H3: `rev_tm_x_depth 46.5` on oxidative additions outside MOR41, reference native GFN2. Dec 25, 2026

AI-generated measurement, machine-run, no human review. No source change, no ORCA, no network, no commit. Pre-registration
`test_cases/revgfnff_h3/PREREG.md` (written before any geometry or energy existed, one clarification before the first run: an intact H2
sigma complex with H-H < 1.0 A counts as invalid). Scripts, start and optimised geometries, tables: `test_cases/revgfnff_h3/`
(`build.py`, `run.py`, `analyze.py`, `analyze.out`, `extra_stats.txt`, `reactions_result.json`, `species.json`, `g/`; `bin/curcuma` is an ignored
copy of `release_m4/curcuma`, md5 f4198c96). Lever 3 (B3) of [REV_GFNFF_FABLE_RESTPOTENTIAL_2026-12-25.md](REV_GFNFF_FABLE_RESTPOTENTIAL_2026-12-25.md).
Everything below is a gain against native GFN2, not against the truth: GFN2 is only an approximation for transition-metal energetics, and
a singlet is forced for Fe, Co, Ni.

## Answer in plain words
Rule met, with two limits that matter. On 15 constructed oxidative additions outside MOR41 (6 with a 3d metal, 9 with 4d/5d) the switch
lowers the MAD against GFN2 from 99.9 to 48.4 kcal/mol (ratio 0.485, rule: <= 0.6; leave-one-out range 0.45 - 0.52) and the mean signed error
goes from +99.9 to +6.9 (rule: within +-20). Over-correction of the 3d cases did not occur (mean +22.9, refutation would be < -30). But the
gain is a pure bias shift: every reaction moves by exactly 93.0 kcal/mol (2 D_X, 19 of 19), so the spread of the errors is unchanged
(standard deviation 56.5 before and after). What remains is a substrate pattern the constant cannot fix: after the switch H2 additions stay
at +65.8 (n = 6), CH3Cl at -34.1 (n = 5), Cl2 at -38.6 (n = 3). The mean lands near zero by cancellation between them. In MOR41 the H2
residual after the switch was +29 and +34; here it is larger.

## Setup (as registered)
- 19 reactions A-B + M(L)n -> M(A)(B)(L)n, neutral singlets, charge 0, spin 0; primary R1-R15 (4d/5d: Rh, Ir x2, Pd x2, Pt x2, Os, Ru; 3d: Ni x3,
  Fe x2, Co), reserves R16-R19 (not needed for n >= 12, reported in the secondary rows). Ligands NH3, PH3, CO, Cl; substrates H2, CH3-Cl, Cl2, H-Cl.
  Overlap with MOR41: no reaction has a MOR41 ligand set together with a MOR41 substrate; metals Rh, Ir, Pd, Pt, Ru, Fe, Co, Ni occur in MOR41
  with other ligands (PMe3, Cp, COD, N donors) and substrates; nearest neighbours are the CO/PH3 sets (Fe(CO)4, Ni(CO)3 in MOR41).
- Geometries: constructed from templates (`build.py`), every species (19 complexes, 19 products, 4 substrates = 42) optimised once with native
  `-method gfn2 -opt`, no re-start. Energies: native GFN2 `-sp` (reference) and b2 `-method revgfnff` without (arm B) and with
  `-gfnff.rev_tm_x_depth 46.5` (arm T), all single points on those GFN2 geometries, 1 thread. Error = dE(arm) - dE(GFN2), kcal/mol.
- Reference geometries: all 42 optimisations converged (last gradient norm <= 1.0e-4 Eh/Bohr, at most 134 steps), no SCF error, no failed
  run, no topology change: 19 of 19 products keep the coordination number 6 (ML4 + A,B) or 4 (ML2 + A,B) with A and B bonded to M and not to
  each other. Borderline: R10 (Ni(PH3)2 + H2) ends with H-H 1.63 A (dihydride, above the 1.0 A line, but a soft case); in R5 (1.97), R16 (1.87)
  and R12/R13 (1.9-2.0) the H...H distance is also short. Start geometries are constructed, not searched: other isomers (trans-L2 for Pd/Pt,
  other see-saw orientations) were not tried.
- Warnings: informational only (no torsion, `hb_qassist` notice of the b2 preset). Os (Z 76), Ir (77), Pt (78) ran on both arms without
  error or warning (checked on 4 products at verbosity 1; no source or sanitizer check of the element-indexed tables, run-based only).

## Result (kcal/mol, n = reactions)
| group | n | MAD B | MAD T | gain | mean err B | mean err T | paired d(MAD) [95 % bootstrap] |
|---|---:|---:|---:|---:|---:|---:|---|
| all valid (R1-R15) | 15 | 99.86 | 48.43 | 0.51 | +99.86 | +6.86 | -51.4 [-76.8, -24.1] |
| 3d (Ni, Fe, Co) | 6 | 115.86 | 47.35 | 0.59 | +115.86 | +22.86 | -68.5 [-93.0, -23.3] |
| 4d/5d | 9 | 89.19 | 49.16 | 0.45 | +89.19 | -3.81 | -40.0 [-72.3, -7.9] |
| all 19 (with reserves) | 19 | 104.63 | 48.10 | 0.54 | +104.63 | +11.63 | -56.5 [-78.0, -33.2] |

Bootstrap: 10000 resamples of reactions, seed 1; paired d = abs(err T) - abs(err B). Median abs error 93.6 -> 47.7, maximum 189.9 -> 96.9
(R12). Per substrate (n = 6 / 5 / 3 / 1), mean error B -> T: H2 +158.8 -> +65.8, CH3Cl +58.9 -> -34.1, Cl2 +54.4 -> -38.6, HCl +87.3 -> -5.7.
A perfect constant (mean of arm B, 99.9 = 1.07 x 93) would leave a MAD of 48.8: the switch's D_X = 46.5 is already at that optimum for this set
(the MOR41-fitted constant transfers to the set mean without refit; it does not fix the spread).
Single reactions (GFN2 ref, err B, err T): R1 Rh+H2 -31.1, +175.0, +82.0; R5 Pt+H2 -43.5, +130.6, +37.6; R7 Os+H2 -58.4, +158.4, +65.4;
R12 Fe+H2 -48.6, +189.9, +96.9; R4 Pd+CH3Cl -33.6, +28.4, -64.6; R11 Ni+CH3Cl -19.0, +25.2, -67.8; R6 Pt+Cl2 -60.3, +52.7, -40.3 (all rows:
`analyze.out`).

## Verdict by the registered rule
- n_valid 15 >= 12, valid 3d 6 >= 4: criterion reach complete.
- MAD_T / MAD_B = 0.485 <= 0.6: met. Mean error T +6.9 within +-20: met. Refutation (3d mean < -30, gain < 20 %): neither (3d +22.9, gain 51 %).
- Verdict: **rule met**.

## Reading, and what is not shown
- The 3d reactions move by the same 93.0 as the heavy metals: the switch is metal-blind. MOR41 contains no 3d oxidative addition (0 of 9
  moved), so this is the first measurement of that case. My pre-registered expectation of an over-correction of 3d (probability ~40 %)
  did not occur; the 3d errors stay positive (+22.9, H2 on Fe/Co/Ni +48 to +97), i.e. under-correction. The 4d/5d expectation (mean into +-20)
  came true (-3.8), but by the cancellation described above.
- Because every reaction receives the same shift, the MAD gain here is equivalent to removing the bias of arm B; any constant of 1.07 x 93 would
  do the same. It supports the switch as a correction of the mean error of this reaction class; it does not show that the X/L classification
  predicts anything beyond "adds two X-type bonds" (all 19 additions have exactly two). Reactions where the count of X bonds differs
  (X2 ligands, additions that keep H-H) were not tested; the blind spot of the MOR41 analysis (reactions 4, 40, 41) stays.
- n: 15 (3d 6, 4d/5d 9; per substrate 6/5/3/1), one construction per reaction, one geometry per species, one GFN2 reference; the
  reference is GFN2 (small ligands NH3, PH3, CO, Cl, no DLPNO), the MOR41 gain of the switch is against DLPNO. The two comparisons agree in
  direction (b2 is too weak for oxidative additions) but the reference differs; b2's absolute error here (+100) is larger than on MOR41 (+47).
- Not tested: MD, other metals (Mn, Cr, Cu, Ag, Au, Z >= 72 beyond Os/Ir/Pt), charged or open-shell complexes, larger ligands, GPU.
  Human production testing of `rev_tm_x_depth` is pending; the switch stays opt-in.

## Cost
42 optimisations (16 s CPU in total, 1 thread each) and 3 x 38 single points, run 16-way parallel: under 1 minute wall, well under 1 core hour.
Run directories deleted after the run; kept: small tables and geometries (test_cases/revgfnff_h3, 46 MB of which 45 MB is the ignored binary copy `bin/`).
