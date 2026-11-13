# Sugar conformers: ring puckering and anomeric torsion in rev-gfnff (O1, Nov 13, 2026)

AI-generated, machine-measured, NOT human-tested. Entry #33 of [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md); follows the
diagnosis in [REV_GFNFF_SUGAR_HB.md](REV_GFNFF_SUGAR_HB.md) (#25). Set: [SUGAR_REFERENCE_SET.md](SUGAR_REFERENCE_SET.md)
(345 DLPNO-CCSD(T) methyl-glycoside conformers, train 174 / test 171). Binary: branch `feature/sugar-ring-torsion` on
15fd8249; base energies reproduce the Nov 11 table exactly (train 2.03 / 1.95 / 0.69, test 2.21 / 2.27 / 0.41; 345/345
energies equal to cd0f2313 to the last digit).

## 1. Diagnosis before construction

Term split of the ring-class differences (model minus 4C1 mean of the same anomer, per-sugar centred components,
kcal/mol; n = 58 beta 1C4 / 46 beta 4C1, 35 alpha B/S / 102 alpha 4C1, 101 beta B/S / 46 beta 4C1):

| term | beta 1C4 - 4C1 | alpha B/S - 4C1 | beta B/S - 4C1 |
|---|---|---|---|
| Bond | +3.36 | +2.12 | +1.91 |
| Angle | +4.40 | +0.39 | +1.99 |
| Dihedral | +2.10 | +5.21 | +5.68 |
| Repulsion (non-bonded) | -3.21 | +1.30 | -2.12 |
| Coulomb | -4.29 | -2.86 | -3.18 |
| H-bonds | -1.68 | -0.34 | -0.83 |
| Dispersion | -1.08 | -0.27 | -0.54 |
| Repulsion (bonded) | -1.42 | -0.49 | -0.56 |
| BATM | +0.45 | -0.43 | +0.31 |
| **model total** | **-1.54** | **+4.51** | **+2.60** |
| DLPNO | +3.32 / +3.53 (Glu / Gal) | +2.84 / +2.48 | +3.56 / +3.68 |

- The 1C4 over-stabilisation (-4.9 against DLPNO) is carried by Coulomb, non-bonded repulsion, H-bond term and
  dispersion of the all-axial chair (1,3-diaxial O...O/O-H...O contacts); the torsion term works AGAINST it (+2.1).
- alpha B/S is too unstable (+1.9) and beta B/S too stable (-1.0) relative to 4C1: opposite signs, not one torsion.
- Torsion descriptors (OLS of the centred error on the model's own torsion sum, n = 345): a gauche term on all six
  O-C-C-O quartets (sum of 1 + cos 2 phi) explains SD 2.33 -> 2.27 (coefficient -0.36 +- 0.09 kcal/mol), nothing
  within the B/S class (+0.16 +- 0.10, n = 101 beta; -0.07 +- 0.33, n = 35 alpha) and with the wrong sign in aGal
  (+0.64 +- 0.22, n = 76); the ring-class dummies alone give 1.86. An O-C-O-C anomeric descriptor explains 2.33 -> 2.25
  with a POSITIVE coefficient (+0.80 +- 0.16): the model already favours gauche O-C-O-C (alpha, endo) too much
  (alpha - beta 4C1 offset -1.4 kcal/mol, n = 46/25 and 56/21, section 7 of REV_GFNFF_SUGAR_HB.md), so an anomeric
  gauche term has the wrong sign for the data.
- Exo-anomeric rotamer inside beta 4C1 (centred error, phi(O5-C1-O1-CMe)): bGlu g+ -0.37 (n = 12) / g- +3.89 (13);
  bGal g+ -0.34 (6) / g- +2.77 (13) / t +3.67 (2); alpha sugars g+ and t within 0.1 of each other. g+ and g- are both
  gauche, so no function of this torsion alone can separate them; the split is a 1,3 interaction of the methyl with
  C2/O2 against H1 (repulsion, BATM, Coulomb per the earlier term split).
- gfn2 (native) shares the pattern (1C4 -3.1, B/S -2.6 relative to 4C1): compact, contact-rich conformers are
  over-stabilised by the non-bonded terms of both models.

## 2. What was built (opt-in, default off, revgfnff only)

`-gfnff.rev_tors_occo_gauche V` and `-gfnff.rev_tors_anomeric V` (kcal/mol, `GFNFF::generateTorsionsNative` STEP 7C):
each adds an ordinary torsion entry n = 2, phi0 = 90 deg to the quartets O-C(sp3)-C(sp3)-O (ring and acyclic) resp.
O-C-O-R around an acetal carbon, so the unchanged kernel gives V (1 + cos 2 phi) x damping (gauche costs 0.5 V,
anti and syn 2 V at equilibrium geometries; V is divided once by the reference's three-distance damping evaluated at
ideal distances, about 0.003, so the constant is in kcal/mol of the effective barrier). Nothing is generated at
V = 0; gfnff ignores both (warning). The parameter cache fingerprint carries the values. Two parameters, fit source
below.

## 3. Sugar set (fit and cross-validation)

The energy is linear in each V, so one run at V = 1 per term gives exact derivative columns; every statistic below
is evaluated with those (eval of `scripts/sugar_confs_eval.py` re-implemented in the scratchpad `fit_sugar.py`).
Fit = least squares of the per-sugar centred error on the train half (174), i.e. the ranking error only, no isomer
offsets. Switches off: 345/345 revgfnff and 345/345 gfnff energies bit-identical to the base binary.

| variant | k_occo | k_anom | train MAD / SD within sugar / rho (n = 174) | test (n = 171) | 1C4 / 4C1 / B/S centred mean (n = 61/148/136) | rho per sugar aGlu bGlu aGal bGal |
|---|---|---|---|---|---|---|
| off | 0 | 0 | 2.03 / 1.95 / 0.69 | 2.21 / 2.27 / 0.41 | -2.93 / +0.27 / +1.02 | 0.74 0.38 0.78 0.39 |
| occo fitted | +0.22 | 0 | 2.11 / 1.94 / 0.70 | 2.26 / 2.25 / 0.39 | -2.67 / +0.26 / +0.92 | 0.74 0.39 0.77 0.41 |
| anom fitted | 0 | -0.47 | 2.14 / 1.92 / 0.71 | 2.20 / 2.18 / 0.46 | -2.71 / 0.00 / +1.21 | 0.70 0.45 0.77 0.50 |
| both fitted | +0.25 | -0.49 | 2.23 / 1.92 / 0.72 | 2.30 / 2.14 / 0.44 | -2.40 / -0.03 / +1.11 | 0.71 0.47 0.76 0.52 |
| gfnff | - | - | 2.18 / 2.09 / 0.67 | 2.29 / 2.33 / 0.39 | -3.09 / +0.31 / +1.05 | |

Leave-one-sugar-out (fit on three sugars, SD within the held-out sugar, off in brackets): occo aGlu 1.79 (1.75),
bGlu 2.78 (2.81), aGal 1.93 (1.79), bGal 2.40 (2.44); anom 1.91 (1.75), 2.67 (2.81), 1.91 (1.79), 2.24 (2.44); both
1.97 (1.75), 2.64 (2.81), 2.07 (1.79), 2.16 (2.44). The fitted constants vary by a factor 2 to 3 between folds.

Reading: the gauche term buys 0.02 kcal/mol of test SD and costs 0.05 MAD; the anomeric term comes out NEGATIVE
(anti O-C-O-R favoured, i.e. against the anomeric effect it was built for), buys 0.09 test SD and 0.05 rho, and makes
both alpha sugars worse in cross-validation. Neither moves the 1C4 class by more than 0.5 of its 2.9 kcal/mol error.

## 4. Model compounds (r2SCAN-3c TightOpt, independent fit source)

Library ensembles `methoxytetrahydropyran-r2scan3c-frames6`, `dimethoxycyclohexane-r2scan3c-frames2`, `dimethoxyethane-occo-scan-r2scan3c-frames7` (`test_cases/structures/ensembles/`, energies and torsions in
`test_cases/reference_data/anomeric_models/anomeric_models_r2scan3c.json`); starting structures cut out of the DLPNO
glucoside chairs (OH -> H, CH2OH -> H, O5 -> CH2 or OH -> OMe), ORCA 6.0.0 r2SCAN-3c TightOpt. Relative energies in
kcal/mol at the r2SCAN-3c geometries; d/dk = change per unit constant (the term's derivative column).

| conformer | r2SCAN-3c | revgfnff | gfnff | d/dk occo | d/dk anom |
|---|---|---|---|---|---|
| 1,2-dimethoxyethane O-C-C-O 150 / 120 / 90 / 60 / 30 / 0 deg (rel. 180) | 1.04 / 2.13 / 0.57 / 0.52 / 4.86 / 8.14 | 1.18 / 2.39 / 1.45 / 1.18 / 3.96 / 6.01 | 1.23 / 2.48 / 1.47 / 1.11 / 3.94 / 6.04 | -0.65 / -1.77 / -2.28 / -1.75 / -0.85 / -0.54 | 0 |
| trans-1,2-dimethoxycyclohexane diequatorial (rel. diaxial) | 1.11 | 1.56 | 1.47 | -1.84 | 0 |
| 2-MeO-THP axial, OMe t (+160) / -97 (rel. axial exo +61) | 3.79 / 8.32 | 4.07 / 7.03 | 4.01 / 7.07 | 0 | +1.65 / -0.91 |
| 2-MeO-THP equatorial, OMe g- (-65, exo-anomeric) / g+ (+65) / t (-156) | 1.41 / 3.77 / 5.48 | 3.77 / 3.02 / 9.31 | 3.61 / 2.94 / 9.16 | 0 | +2.02 / +1.92 / +4.36 |

- Gauche effect: the reference prefers anti O-C-C-O in both compounds (gas phase); revgfnff over-prefers it by 0.66
  (DME 60 deg) and 0.45 kcal/mol (ring), i.e. k_occo 0.24 to 0.38 from the model compounds, the same size as the
  sugar fit (+0.22). At that size the sugar set moves by 0.02 SD: the 1C4 error is not a gauche-effect error. The DME
  syn barrier (0 deg) is 2.1 kcal/mol too low and the term lowers it further.
- Anomeric effect: 2-MeO-THP reproduces the sugar errors with no hydroxyl present. (i) Equatorial g- (the exo-anomeric
  rotamer, phi -65) is 2.36 kcal/mol BELOW g+ in the reference and 0.75 ABOVE it in revgfnff: 3.1 kcal/mol, the bGlu /
  bGal rotamer error of section 1 (+3.1 to +4.3). Term split (g- minus g+): non-bonded repulsion +1.30, dihedral +1.05,
  BATM +0.45, Coulomb -0.38, angle -1.56. (ii) The axial/equatorial balance is 2.4 kcal/mol too axial (eq g- minus ax
  g+: BATM +2.42, Coulomb +1.29, non-bonded repulsion +0.68, angle -0.73), the direction of the alpha - beta offset of
  the sugar set (-1.4). (iii) The equatorial t rotamer is 4.6 too high (BATM +2.05, Coulomb +1.88, dihedral +1.92,
  non-bonded repulsion +1.53). The anomeric 2-fold term cannot separate g+ from g- (d/dk equal, 1.92 / 2.02) and would
  need k = -0.9 to fix (ii) and (iii), i.e. the sign of the sugar fit: revgfnff already over-does the gauche O-C-O-C
  preference, and what is wrong is in the three-body (BATM) and 1,3/1,4 non-bonded terms around the acetal carbon.

## 5. Gates and guards

- FD gate (Richardson 4-point, h = 1e-3 A, each energy in its own directory, 27-atom bGlu 4C1, both terms at the fitted
  values): max |FD - analytic| 5.9e-6 Eh/A, rms 3.0e-6; the same structure with the switches off gives 6.3e-6 / 2.8e-6,
  so the terms add nothing above the FD floor of the base model. Permutation (seeded shuffle): dE 0.0 Eh, max |dgrad|
  1.3e-10 Eh/A, on and off.
- Bitwise with the switches off against the 15fd8249 binary: 345 + 345 sugar energies (revgfnff, gfnff) and 384 guard
  energies (SCONF, BUT14DIOL, S22, WATER27, PCONF21; both methods) all equal to the last digit.
- GMTKN55 guards (reaction MAD, kcal/mol; revgfnff off -> both fitted / occo +0.22 / anom -0.47; gfnff in brackets):
  SCONF 1.781 -> 1.903 / 1.863 / 1.808 (2.237), UPU23 2.841 -> 2.796 / 2.802 / 2.841 (2.954); BUT14DIOL 1.414,
  Amino20x4 1.712, ACONF 0.200, PCONF21 1.799, ICONF 3.059, MCONF 0.575, S66 0.823, S22 1.012, WATER27 8.989 (neutral
  14: 5.7739), HAL59 7.613, PNICO23 2.500 are unchanged at every value (no O-C-C-O / acetal quartet). The anomeric term
  at +1 would improve SCONF to 1.724, which contradicts the sugar fit's sign.
- Not run: ctest (only the `curcuma` target was built), GPU (the entries go through the ordinary torsion list, so the
  CUDA/ROCm torsion kernels would see them; not verified), optimisations or MD with the terms.

## 6. Verdict and what is missing

Neither term carries (operator rule A/B: a change must beat gfnff and must not worsen the sugar ranking; both fitted
terms worsen the train MAD, the anomeric one has the wrong sign and the alpha sugars lose in cross-validation). They
stay as opt-in investigation switches with default 0. The diagnosis moved the problem: the 1C4 class error and the
exo-anomeric rotamer error are 1,3/1,4 non-bonded errors (Coulomb, non-bonded repulsion, BATM three-body dispersion)
of the acetal and all-axial units, reproduced in a 20-atom model compound with a clean r2SCAN-3c reference. Missing
measurements before the next attempt: (a) r2SCAN-3c or DLPNO relaxed scans of the OMe rotation in both anomers of
2-MeO-THP (only minima were computed here), (b) 1,3-dimethoxycyclohexane and cyclohexane-1,3-diol ax/eq to separate the
1,3-diaxial O...O interaction from the H-bond term, (c) a per-pair dump of BATM, repulsion and Coulomb for the
acetal unit (the term split above is per molecule), (d) whether the BATM term, which carries 2.4 of the 2.4 kcal/mol
ax/eq error, is right for the reference gfnff at all (xtb 6.7.1 / pprcht on the 15 frames).
