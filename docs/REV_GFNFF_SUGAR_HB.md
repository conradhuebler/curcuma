# Sugar conformers and intramolecular hydrogen bonds in rev-gfnff: diagnosis (Nov 11, 2026)

🤖 AI-generated, ⚙️ machine-measured, no human production testing. Entry #25 of [REV_GFNFF_TODO.md](REV_GFNFF_TODO.md).
Stage 1 (diagnosis, no code) of the plan in the vault note `Projekte/curcuma rev-gfnff Zucker und intramolekulare H-Brücken`.
**Result: stage 2 (a hydrogen-bond correction) was NOT started**: the errors of the sugar set are not reducible to a few
hydrogen-bond parameters (section 5).

## 1. Data and protocol

- Set: [SUGAR_REFERENCE_SET.md](SUGAR_REFERENCE_SET.md), 345 structures (train 174 / test 171), DLPNO-CCSD(T) at
  DSD-PBEP86-D3/def2-QZVPP geometries. The diagnosis uses all 345 (both halves pooled; per-half numbers in section 5).
- Single points with the frozen binary of cd0f2313 (md5 db0240b5..., revgfnff = well table v3 + `hb_coop_term`):
  `revgfnff`, `revgfnff -gfnff.rev_well_table v2`, `gfnff`, `gfn2` (native), diagnostic variants `-gfnff.hb_scale 0 / 0.5`
  and `-gfnff.hb_coop_term off`; term tables at verbosity 2. Same for the 19 SCONF structures (GMTKN55).
- r2SCAN-3c (ORCA 6.0.0, TightSCF) on a stratified subset of 72 structures (18 per sugar; sugar x ring x H-bond count x
  chain direction; 40 train / 32 test) at the DLPNO geometries; the SCONF r2SCAN-3c energies of Nov 10 were reused.
- Classes per structure: Cremer-Pople puckering of the pyranose ring (4C1: theta < 30 deg, 1C4: > 150, else boat/skew B/S),
  CH2OH rotamer omega(O5-C5-C6-O6) (gg/gt/tg), OMe torsion phi(O5-C1-O1-CMe) (g+/g-/t), hydroxyl chain direction
  (cw = O2>O3, O3>O4, O4>O6; ccw = reverse), H-bond list O-H...O with H...O < 2.6 A and angle > 100 deg (loose) or
  < 2.4 A and > 120 deg (strict), topological O...O distance of each bond (3 bonds = 1,2-diol 5-ring, 4 = 6-ring, 5 = 7-ring).
- Error of a structure = (E_model - E_DLPNO) centred per sugar (removes the isomer offset); scripts and all tables in the
  session scratchpad `sugar1/` (`run_terms.py`, `classify.py`, `ana.py`, `ana_r2.py`, `ana*.out`, `terms_*.json`,
  `r2scan_energies.json`, `features.json`).

## 2. Which class carries the error (revgfnff; gfnff within 0.2 of every number)

| class | n | revgfnff | gfn2 | note |
|---|---|---|---|---|
| ring 1C4 | 61 | **-2.93 +- 1.66** | -1.55 | too stable; beta sugars only (58 of 61): -3.06 |
| ring 4C1 | 148 | +0.27 +- 2.10 | +1.56 | the global minima are 4C1 |
| ring B/S | 136 | +1.02 +- 1.65 | -1.00 | too unstable; alpha sugars +1.40 (n = 35) |
| OMe g- within beta 4C1 (exo-anomeric) | 13 vs 12 (bGlu), 13 vs 8 (bGal) | **+4.26 / +2.10** vs the other rotamers | +1.67 / +0.15 | DLPNO prefers g- by 1.9 / 0.8 kcal/mol, the model prefers g+ |
| strict H-bonds 0 / 1 / 2 / 3 | 114 / 126 / 78 / 27 | +0.58 / +0.25 / -0.50 / -2.18 | +1.44 / -0.18 / -1.24 / -1.67 | confounded with 1C4 (see regression) |
| loose H-bonds 2 / 3 / 4 | 41 / 200 / 101 | -0.42 / +0.06 / +0.09 | | the earlier "H-bond-rich too little stabilised" used this count |
| CH2OH gg / gt / tg | 121 / 115 / 109 | -0.02 / -0.24 / +0.27 | | no signal |
| chain cw / ccw / none | 137 / 134 / 56 | +0.29 / +0.37 / -1.44 | | "none" = mostly 1C4 |

Ring flip per sugar (mean E(class) - mean E(4C1), kcal/mol): bGlu 1C4 DLPNO +3.32, revgfnff -1.84, gfn2 -2.12 (n = 33/25);
bGal 1C4 +3.53 / -1.15 / -2.00 (25/21); aGlu B/S +2.84 / +4.38 / +0.55 (17/46); aGal B/S +2.48 / +4.64 / +0.92 (18/56).
Spearman within 4C1 only: alpha 0.55 / 0.68 (n = 46 / 56), beta 0.10 / 0.19 (n = 25 / 21; gfn2 0.63 / 0.66): the beta rank
error (test rho 0.41) is the 1C4 over-stabilisation (-5 kcal/mol on the flip) plus the OMe rotamer inside 4C1.

Regression of the centred error on counts (kcal/mol per unit, n = 345, revgfnff): ring classes alone (1C4 -3.79, B/S +0.37)
reduce the error SD 2.33 -> 1.82; H-bond types alone (5-ring +0.32, 6-ring -0.48, 7-ring -0.84 per bond) only to 2.19; with
the ring in the model the H-bond coefficients shrink to +0.10 / -0.10 / -0.30 per bond. gfn2: ring (1C4 -4.37, B/S -3.42)
2.12 -> 1.39.

## 3. Term split and reference check

- 1C4 minus 4C1 (mean centred term, revgfnff, n = 61 / 148): Coulomb -1.51, non-bonded repulsion -1.16, dihedral -1.24,
  H-bond term -0.79, dispersion -0.49, bonded repulsion -0.69 against angle +2.11 and bond +1.40 (sum -2.9). The H-bond term
  is a quarter of it. The GFN-FF H-bond term itself gives per bond type +0.11 (5-ring), -0.13 (6-ring), -1.28 kcal/mol
  (7-ring), i.e. the 1,2-diol contacts of the hydroxyl chains are energetically inert in the term.
- Exo-anomeric error in beta 4C1 (bGlu, g- minus others, n = 13 / 12): non-bonded repulsion +1.37, dihedral +1.06, BATM
  +0.88, Coulomb +0.53, angle -1.32, bond -0.62, H-bond term +0.01.
- Anomeric offset alpha - beta (uncentred model error, exo-anomeric 4C1 only, alpha g+ vs beta g-): Glu -3.42 (n = 36 / 13),
  Gal -2.17 (48 / 13); gfn2 -2.68 / -1.06; r2SCAN-3c on its subset -0.28 / -0.01 (n = 10 / 5, 10 / 4). Terms (Glu): non-bonded
  repulsion -2.10, BATM -1.90, Coulomb -1.24, bonded repulsion -0.73 against bond +1.42, angle +0.79; H-bond term -0.04.
  The two global minima alone (n = 1 each) give -2.4 / -2.8; restricted to full-chain 4C1 structures -0.68 / +0.09
  (n = 15 / 15, 11 / 7): the "anomeric" number depends on which 4C1 rotamers are compared (OMe confound).
- r2SCAN-3c against DLPNO (72 structures): centred SD 0.38, MAD 0.30, max 1.23 kcal/mol; Spearman per sugar 0.95 to
  0.98; class means within +-0.1 (1C4 +0.04, 4C1 +0.03, B/S -0.04); ring flips within 0.6 (bGlu 1C4 +3.40 vs +3.69).
  The reference is usable; the model errors against r2SCAN-3c equal those against DLPNO (1C4 -2.78 vs -2.74, n = 11).
- gfn2 (native): per-half MAD 2.84 / 2.87, rho 0.42 / 0.22 (worse than revgfnff by the B/S and 4C1 offsets), but within
  4C1 SD 1.0 to 1.5 against 1.4 to 2.6 for revgfnff.

## 4. SCONF (same decomposition) and the apparent contradiction

- C1 -> C2..C15 (3-OH molecule, n = 14): revgfnff MAD 0.99, mean +0.84 (C1 too stable); r2SCAN-3c 0.27 / +0.26. C1 carries
  two strict bonds (1.94 A / 160 deg, 2.05 / 133; 7- and 6-ring), C3..C15 one or none. Term split C1 -> C7..C15: H-bond
  term +2.1 to +2.4, Coulomb +1.7 to +3.9, bonded repulsion +1.5, BATM +1.3 to +4.3 against bond -2.0 to -2.8.
- G1 -> G3 / G4 (5-OH molecule): -8.07 / -7.27 (gfnff -8.7 / -8.2, gfn2 -6.6 / -7.2, r2SCAN-3c -0.8 / -0.9). G3 / G4 have
  three strict bonds (1.78 to 2.03 A, 137 to 162 deg), G1 none. Terms: bond +5.3 / +5.9, angle +3.7 / +6.3 against
  non-bonded repulsion -4.3 / -3.2, Coulomb -3.3 / -4.3, H-bond term -1.4 / -3.3, BATM -2.6 / -0.8.
- Contradiction resolved: both sets say the same when the bond criterion is strict. Structures with short, near-linear
  intramolecular O-H...O bonds (6- and 7-ring, H...O < 2.1 A) are too stable (sugar strict-3 class -2.18, n = 27; SCONF C1
  +0.84, G3 / G4 -7 to -8); the loose count (2.6 A / 100 deg) is dominated by 1,2-diol contacts (737 of 1101 bonds, mean
  2.31 A / 110 deg), which the H-bond term scores at about zero, so "4 loose contacts" says nothing about the H-bond energy.
  The sugar v3 - v2 shift follows the sum of O-H lengths with the SCONF slope (-38.4 kcal/mol per A, r = -1.00, n = 345):
  v3 removes the same compensation here (strict-3 class -1.66 -> -2.18, 1C4 -2.66 -> -2.93).

## 5. Can a hydrogen-bond parameter fix it (hypotheses with numbers)

| hypothesis | for | against |
|---|---|---|
| H1: the H-bond term over-stabilises short intramolecular bonds | strict-3 class -2.18 (n = 27); SCONF C1 / G3 / G4 | with the ring class in the regression the H-bond coefficients are <= 0.3 kcal/mol per bond (n = 345); the term is 1/4 of the 1C4 error and 1/6 to 1/3 of G3 / G4 |
| H2: cooperativity term (`hb_coop_term`) | - | off changes the set by <= 0.06 MAD (train 2.03 -> 1.97, test 2.21 -> 2.20); the strength weighting makes it inert for alcohols |
| H3: ring puckering (1C4 / B/S) is a torsion/ring-strain error, not H-bonds | 1C4 -3.8 per structure (n = 61), B/S +0.4 to +1.4; gfn2 shares the 1C4 sign; ring alone explains SD 2.33 -> 1.82 | the 1C4 terms are split over Coulomb, repulsion, dihedral and H-bond; no single term |
| H4: the exo-anomeric effect (hyperconjugation) is missing | beta 4C1 OMe rotamer error +4.3 / +2.1 (n = 13/12, 13/8); alpha-beta offset -3.4 / -2.2 (n = 36/13, 48/13) with H-bond term -0.04 | gfn2 (which has the electronic structure) still shows +1.7 / -2.7, so part is geometry/dispersion |

Dose-response of the whole H-bond term (upper bound of any H-bond scaling; intermolecular sets would be destroyed, water
needs s = 1; per-half official statistics MAD / SD within sugar / rho):

| variant | train (n = 174) | test (n = 171) | SCONF MAD (n = 17) | C1 mean / G3 / G4 |
|---|---|---|---|---|
| revgfnff (HEAD) | 2.03 / 1.95 / 0.69 | 2.21 / 2.27 / 0.41 | 1.78 | +0.84 / -8.1 / -7.3 |
| `hb_scale 0.5` | 1.75 / 1.84 / 0.74 | 2.09 / 2.26 / 0.45 | 1.31 | -0.06 / -7.4 / -5.6 |
| `hb_scale 0` | 1.56 / 1.80 / 0.77 | 2.03 / 2.28 / 0.49 | 1.52 | -0.96 / -6.7 / -4.0 |
| gfnff | 2.18 / 2.09 / 0.67 | 2.29 / 2.33 / 0.39 | 2.24 | +1.32 / -8.7 / -8.2 |

Reading: even removing the term leaves 1C4 at -2.15 (n = 61) and G3 / G4 at -4 to -7; the test SD within sugar does not move
(2.27 -> 2.28), the MAD gain is the shift of the H-bond-rich global minima. A minimal H-bond form would have to be an
intramolecular-only scale (about 0.5; a new structure dependency: same molecule / topological distance) and would touch
BUT14DIOL, PCONF21, Amino20x4 (all intramolecular, not measured). Conclusion: no clear few-parameter H-bond cause; the
dominant errors are ring puckering and the exo-anomeric rotamer (torsion / electrostatics), shared by gfnff and in part gfn2.

## 6. Not measured

Optimised geometries and MD with any model; the effect of an intramolecular H-bond scale on the matrix beyond the conformer sets
(the conformer sets are measured in section 7); the Coulomb part split into charge response and fixed-charge term; a torsion-term diagnosis of the
C-O-C-O (anomeric) and ring torsions against scans; whether the 1C4 error is the same for glucose without the methoxy group.

## 7. Checks by the orchestrator (Nov 11, 2026; n as stated; scripts in the vault `_artefacts/.../zucker_datencheck/`)

- **Reproduced exactly:** Cremer-Pople classes from the DLPNO geometries (all four DLPNO-lowest structures have theta 2 to 5 deg,
  i.e. 4C1): centred error of revgfnff 1C4 -2.93 +- 1.66 (n = 61), 4C1 +0.27 (148), B/S +1.02 (136), SD 2.33 -> 1.86 after
  removing the class means (this document: 1.82, a regression with ring classes); gfnff has the same pattern within 0.2
  (-3.09 / +0.31 / +1.05). The beta ring flip against 4C1 is -5.2 (bGlu) / -4.7 (bGal) kcal/mol (n = 33 / 25 against 25 / 21).
- **Not reproduced:** the size of the exo-anomeric OMe rotamer effect (+4.3 / +2.1). With phi(O5-C1-O1-CMe) split into
  g+ (0 to 120 deg), g- (-120 to 0) and t, the centred means inside beta 4C1 are bGlu +1.21 / +2.43 / +1.56 (n = 7 / 11 / 7)
  and bGal +2.55 / +1.77 / +1.42 (n = 8 / 7 / 6): differences of at most 1.2 kcal/mol, opposite sign in the two sugars. The
  rotamer definition of section 1 may differ from mine; treat the exo-anomeric size as unconfirmed.
- **Anomeric offset depends on the definition:** alpha - beta in 4C1 as the difference of mean errors (reference = DLPNO-lowest
  bGlu structure, all 4C1 structures, n = 46 / 25 and 56 / 21): -1.4 (Glu) and -1.4 (Gal) for revgfnff, -1.5 / -1.1 for gfnff;
  at the global minima (n = 1 each) -2.4 / -2.8; for the exo-anomeric subsets -3.4 / -2.2 (section 3).
- **Upper bound of an intramolecular H-bond scaling** (global `-gfnff.hb_scale`; the conformer sets are single molecules, so it
  scales intramolecular bridges only; HEAD binary, MAD in kcal/mol, n = 1 per structure; scale 1.0 / 0.85 / 0.7 / 0.5, gfnff):
  SCONF 1.78 / 1.61 / 1.46 / 1.31 (2.24); BUT14DIOL 1.41 / 1.62 / 1.83 / 2.13 (1.15); PCONF21 1.80 / 1.82 / 1.87 / 1.95
  (1.65); Amino20x4 1.71 / 1.68 / 1.66 / 1.64 (1.59); aggregate of the 285 conformers 1.543 / 1.571 / 1.606 / 1.665 (1.465).
  SCONF gains and BUT14DIOL loses by the same order, and 0.7 breaks the conformer target (<= 1.6): no single intramolecular scale
  passes. Whether a ring-size dependent scale (5/6-ring bridges weaker, 7-ring bridges unchanged) separates SCONF from BUT14DIOL
  was not tested (bridge ring size of BUT14DIOL not classified).
