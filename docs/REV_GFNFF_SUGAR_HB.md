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

## 8. O2, steps A and B: ring-size classes of the intramolecular bridges and the separating effect (Nov 11, 2026, no code)

🤖 AI-measured. Per-triple HB energies from `CURCUMA_HB_DUMP=1` (HEAD binary cd0f2313, revgfnff, single points at the
dataset geometries; sum of the triples equals the H-bond term, checked on SCONF C1 to 1e-5 kcal/mol). Class of a bridge =
topological donor...acceptor distance in bonds (3 = 5-ring, 4 = 6-ring, 5 = 7-ring, >= 6 = larger); "strict" = H...B < 2.4 A
and angle > 120 deg; case-1 (C-H) triples and intermolecular bridges excluded. Scripts: scratchpad `hbclass/` (`run.py`,
`ana.py`, `emul.py`, `hb_rev.json`, `ana_rev.out`, `emul.out`).

- Inventory of strict bridges (count, mean H-bond term per bridge, kcal/mol): sugar set 5-ring 22 (-0.02), 6-ring 230 (-0.34),
  7-ring 111 (-1.38); SCONF 6-ring 8 (-0.30), 7-ring 8 (-1.56); **BUT14DIOL 7-ring only, 6 (-1.26)**; ICONF 6-ring 9 (-0.74);
  PCONF21 7-ring N-H...O=C 9 (-0.89), O-H...O=C 5 (-2.64), >= 8-ring N-H...O=C 8 (-0.82); Amino20x4 7-ring N-H...O=C 55 (-0.83),
  >= 8-ring 15 (-1.1 to -3.0), 6-ring 10 (-0.2 to -0.6); UPU23 mostly C-H...O and 7-ring O-H...O (-0.26); ACONF/MCONF none.
  The GFN-FF term is already strongly ring-size dependent: 5-ring bridges are inert, 6-ring bridges give a quarter of a 7-ring
  bridge. The over-stabilised structures (SCONF C1: 7-ring -2.16 plus 6-ring -0.20; G3: 6/7/6-ring; G4: 7/6/7-ring; sugar
  strict-3 class) carry their term energy in the 7-ring class, the same class as BUT14DIOL.
- Regression of the reaction error on the per-class H-bond energy differences (c; the scale that would zero the error is
  1 - c; +- standard error): BUT14DIOL 7-ring c = -0.87 +- 0.08 (n = 64; wants 7-ring bridges 1.9x STRONGER); SCONF 7-ring
  c = +0.78 +- 0.22 (n = 17; wants 0.2x), 6-ring c = +7.7 +- 1.0 (the 6-ring term is too small to carry its error: a scale
  cannot fix it); sugar 7-ring c = +1.00 +- 0.15 (train, n = 174) but +0.25 +- 0.26 (test, n = 171), 6-ring +1.9 +- 0.4 /
  +3.2 +- 0.6; PCONF21 7-ring+ c = +1.32 +- 0.58 (n = 18); Amino20x4 7-ring+ +0.05 +- 0.19 (n = 80). SCONF and BUT14DIOL
  demand opposite scales of the SAME class (7-ring O-H...O); no ring-size border separates them. The class border and these
  readings are "in the sample" (chosen on SCONF/BUT14DIOL).
- Exact emulation of a two-class scale (E' = E + (s_k - 1) E_HB,k per triple, no build; reproduces the orchestrator's
  `hb_scale 0.5` within 0.02 on SCONF/BUT14DIOL/Amino20x4, PCONF21 differs because the emulation leaves C-H...O triples at 1):

| s_small (ring <= 6) / s_large (>= 7) | sugar train MAD/SD/rho (n = 174) | test (n = 171) | rho per sugar | SCONF | BUT14DIOL | PCONF21 | Amino20x4 | ICONF |
|---|---|---|---|---|---|---|---|---|
| 1 / 1 (HEAD) | 2.03 / 1.95 / 0.69 | 2.21 / 2.27 / 0.41 | 0.74 0.38 0.78 0.39 | 1.78 | 1.41 | 1.80 | 1.71 | 3.06 |
| 0.5 / 1 | 1.93 / 1.93 / 0.70 | 2.17 / 2.24 / 0.42 | 0.74 0.41 0.77 0.40 | 1.68 | 1.41 | 1.82 | 1.73 | 3.08 |
| 0 / 1 | 1.85 / 1.91 / 0.72 | 2.13 / 2.22 / 0.44 | 0.75 0.45 0.77 0.40 | 1.58 | 1.41 | 1.84 | 1.74 | 3.11 |
| 1 / 0.5 | 1.84 / 1.86 / 0.73 | 2.14 / 2.31 / 0.43 | 0.74 0.37 0.78 0.41 | 1.37 | 2.13 | 1.80 | 1.63 | 3.06 |
| 1 / 1.5 | 2.24 / 2.09 / 0.64 | 2.32 / 2.28 / 0.37 | 0.73 0.37 0.77 0.39 | 2.53 | 0.89 | 2.01 | 1.87 | 3.06 |
| 0.5 / 0.5 | 1.75 / 1.83 / 0.74 | 2.10 / 2.27 / 0.44 | 0.75 0.41 0.78 0.41 | 1.29 | 2.13 | 1.82 | 1.64 | 3.08 |

  (UPU23 2.84, MCONF 0.57, ACONF 0.20 unchanged in every row except s_large != 1: UPU23 2.70 to 2.98. Lowest-conformer gap
  per sugar unchanged, 1.6 / 4.7 to 5.1 / 1.6 / 5.5 kcal/mol.)
- Reading: the large-ring scale is the lever with weight but is blocked (SCONF down 0.4 = BUT14DIOL up 0.7 at 0.5); the
  small-ring scale is free of BUT14DIOL but weak: switching the 5/6-ring bridges off (s_small = 0) gives SCONF -0.20, sugar
  MAD -0.18 (train) / -0.08 (test), rho +0.03 / +0.03, SD within sugar -0.04 / -0.05, PCONF21 +0.04, Amino20x4 +0.03,
  ICONF +0.05 (n = 17), BUT14DIOL unchanged, everything else bitwise. The emulation does not include the cooperativity term's
  pairs (unchanged by construction) nor the HB-CN modulation of the X-H bond term (not scaled by hb_scale either).

## 9. C2: Coulomb and repulsion of the short intramolecular contacts, and the switch `coulomb_14_oo_scale` (Nov 11, 2026)

🤖 AI-generated, ⚙️ machine-tested, branch `feature/rev-sugar-hb`, **default 1.0 = bit-identical to HEAD**; no default change.
Scripts and data: scratchpad `c2/` (`run_pairs.py`, `ana_pairs.py`, `emul_pairs.py`, `ana_charges.py`, `pairs_rev.json`,
`orca_charges.json`, `emul_pairs.out`, `emul_oo.out`, `sugar_eval/`), `guard12/` (conformer sets), `guard13/` (matrix),
`guard14/` (barriers, isomerisations, reactions), ORCA jobs in `c2/orca_jobs/`.

### 9.1 Stage 1: pairwise diagnosis (no code change in the energy)

- Tool: per-pair dump of the D4 dispersion, bonded and non-bonded repulsion and Coulomb pair energies and of the per-atom
  EEQ self terms (`PAIRE kind i j E`, `SELFE`), switched by `CURCUMA_PAIR_DUMP=1` **in a build with
  `-DCURCUMA_PAIR_DUMP_ENABLED`** only: a print statement inside the pair loops moved the last bit of the energy of
  methanol and caffeine (4 of 36 runs) even when never executed, so the default build carries no dump code
  (`CURCUMA_PAIR_DUMP_PRINT` macro, `ff_workspace_gfnff.cpp`). Classes: topological distance 1-2 ... 1-7+ and element pair.
  Class sums reproduce the term table of every structure to 1e-6 kcal/mol.
- (a) The Coulomb pair classes are large and cancel: SCONF C1 minus mean(C3..C15): Coulomb term -1.89 = fixed-charge pairs
  -11.60 + EN -3.79 + self +13.50; bGlu 1C4 minus 4C1 (n = 33 / 25): Coulomb -3.85 = pairs -14.94 + EN -7.70 + self +18.79,
  non-bonded repulsion -3.17, bonded repulsion -1.74, dispersion -1.15; per class (Coulomb, kcal/mol) 1-2 -7.3, 1-3 -3.6,
  **1-4 -15.3, 1-5 +38.3, 1-6 -13.2**, 1-7+ -13.8; the 1-4 O..O class alone -8.55 (bGal -7.95; G3/G4 - G1 -9.67; C1 - C3..C15
  +3.03). Every per-class energy is an order of magnitude above the error, so a scale on one class acts through a cancellation.
- (b) Charges and dipoles (r2SCAN-3c Hirshfeld / CHELPG / SCF dipole on the 72 sugar structures and SCONF C1, C3, C13, G1,
  G3, G4; n = 78): revgfnff point-charge dipole 0.93 of the reference (mean 2.35 vs 2.85 D, corr 0.87; gfnff identical;
  gfn2 0.77, corr 0.98); mean O charge EEQ -0.448, CHELPG -0.504, Hirshfeld -0.211, gfn2 Mulliken -0.409; rms per-atom
  deviation EEQ vs CHELPG 0.110 e. The over-stabilised classes are **not** more polar in the model: dipole excess model -
  reference 1C4 -0.41 vs 4C1 -0.42, strict >= 2 -0.45 vs strict 0 -0.34 D; qO identical within 0.01 e; correlation of the
  centred model error with the dipole excess -0.16 (n = 72). The charges are not the cause.
- (c) Exact fixed-charge emulation (E' = E + (s - 1) E_class) of a scale on one intramolecular class, s = 0.9 / 0.75 / 0.5
  (`emul_pairs.out`, 131 rows): Coulomb 1-4 (all pairs) improves the sugar ranking strongly (test rho 0.41 -> 0.53 at 0.9)
  but PCONF21 +0.25; Coulomb 1-5 or 1-6+ destroy the set (MAD 4 to 13); repulsion classes move little (<= 0.1) except
  BUT14DIOL (repn 1-4 at 0.5: 1.41 -> 0.99); dispersion <= 0.1. **Only the 1-4 O..O Coulomb class** (O-X-Y-O, 6 pairs per
  methyl glycoside, +127 kcal/mol per structure, SD 4.6 over conformers) improves the sugars without touching BUT14DIOL,
  PCONF21, Amino20x4, ICONF, MCONF, ACONF (no such pairs): emulated at 0.9 train 1.78 / 1.87 / 0.74, test 1.96 / 2.15 / 0.48,
  SCONF 1.83, UPU23 2.84 -> 3.02. The class choice is "in the sample" (made on the sugar halves and the GMTKN55 probes).
- (d) OMe rotamer definition: phi = dihedral(O5, C1, O1, CMe), O5 = ring oxygen, C1 = ring carbon bonded to O5 and to the
  exocyclic O that carries the CH3; praxeolitic atan2 formula (IUPAC sign); classes on (phi + 360) mod 360: g+ [0, 120),
  t [120, 240), g- [240, 360); error centred over the 4C1 structures of the sugar. With it bGlu 4C1 has 13 g- (phi -65 to
  -73 deg) and 12 g+ (+47 to +73), no t; bGal 13 g- / 6 g+ / 2 t (-142 deg). Per-structure values: scratchpad
  `c2/exo_def.out`. The orchestrator's 7 / 11 / 7 split therefore uses another dihedral; the result stands under this definition.

### 9.2 Stage 2: the switch (1 parameter)

`-gfnff.coulomb_14_oo_scale s` (PARAM, Coulomb category, default 1.0): every oxygen pair at bond-graph distance 3 (3-step BFS
over the neighbour lists, `GFNFF::coulomb14OOPairs`) gets q_i q_j erf(g r)/r times s in the workspace kernel
(`calcCoulombImpl<VIRIAL, SCALED>`, the `SCALED = false` instantiation is the former kernel verbatim) **and** the same
factor on its entry of the Phase-2 EEQ matrix (`EEQSolver::setScaledPairs`, applied after the tiled assembly in
`calculateFinalCharges` and in `buildCorrectedEEQMatrix` for the geometric mode), so the charges minimise the evaluated
functional and the fixed-charge gradient is complete. The pairs are set before any Phase-2 solve, also on a topology-cache
hit (which skips Phase 1; the first version missed that path and gave an inconsistent energy on cache hits). Phase 1,
self energy, TERM 1b, HB and everything intermolecular untouched; refused (only when the class is populated) with a
periodic cell, `rev_charge_model sqe` and an implicit solvent; CPU only (GPU falls back). The charge response is small for
energies (sugar MAD within 0.01 of the fixed-charge emulation) but the FD gate needs it: with the kernel scaled and the
matrix not, max |g_an - g_FD| was 6.0e-3 Eh/A.

Acceptance (CPU, final build e834f3ad): switch absent / 1.0 bitwise to HEAD cd0f2313 on the 9 structures x gfnff/revgfnff x
1/4 threads (36/36, energy and `-dump_gradient` md5); water bitwise at s = 0.9 vs 1.0 (dimer, H2O20, all 27 WATER27
structures incl. ions, the 432 box with its cell: 66/66, revgfnff and gfnff), so the liquid structure is unchanged by
construction; FD gradient (central differences in Angstrom, `# energy` header) at s = 0.9: methyl glucopyranoside revgfnff
1.1e-8 and gfnff 8.3e-9, SCONF C1 at 0.8 8.7e-9, at 0.85 gfnff 6.3e-9 Eh/A (reference off 1.1e-8; the unit test's
Richardson gate 4e-11); permutation: |E(shuffled) - E| 2.6e-10 Eh at s = 0.9 and 2.6e-10 at s = 1.0 (the EEQ order
sensitivity, not the switch); ctest `gfnff_coulomb_14_oo_scale` (13 checks: bitwise reference, no-class systems bitwise at
0.9, energy lowering 14.7 kcal/mol on the registry sugar, FD gate gfnff and revgfnff, permutation). FD virial in a cell: not
possible, the switch is refused with a cell when the class is populated (the Ewald EEQ matrix does not carry the factor).

### 9.3 Measurements with the switch (n = 1 per structure; sugar: train 174 / test 171; kcal/mol)

| s | train MAD / SD / rho | test MAD / SD / rho | rho aGlu bGlu aGal bGal | SD per sugar | lowest gap | SCONF | UPU23 | conf. aggregate (285) |
|---|---|---|---|---|---|---|---|---|
| 1.0 (HEAD) | 2.03 / 1.95 / 0.69 | 2.21 / 2.27 / 0.41 | 0.74 0.38 0.78 0.39 | 1.75 2.81 1.79 2.44 | 1.6 5.1 1.6 5.5 | 1.78 | 2.84 | 1.543 |
| 0.95 | 1.89 / 1.90 / 0.72 | 2.07 / 2.20 / 0.45 | 0.75 0.42 0.79 0.44 | 1.77 2.69 1.74 2.36 | 1.6 4.7 1.6 5.5 | 1.80 | 2.93 | 1.552 |
| 0.9 | 1.77 / 1.87 / 0.75 | 1.94 / 2.14 / 0.49 | 0.76 0.47 0.81 0.47 | 1.82 2.57 1.72 2.28 | 1.6 4.7 1.6 5.5 | 1.84 | 3.03 | 1.562 |
| 0.85 | 1.69 / 1.87 / 0.77 | 1.84 / 2.09 / 0.53 | 0.77 0.52 0.82 0.52 | 1.90 2.47 1.72 2.22 | 1.6 4.7 1.6 3.1 | 1.90 | 3.13 | 1.574 |
| 0.8 | 1.71 / 1.91 / 0.79 | 1.80 / 2.06 / 0.57 | 0.78 0.56 0.83 0.54 | 2.02 2.40 1.75 2.19 | 1.5 4.7 1.6 3.1 | n.m. | n.m. | n.m. |
| 0.75 | 1.89 / 2.01 / 0.80 | 1.87 / 2.07 / 0.61 | 0.78 0.60 0.83 0.57 | 2.18 2.37 1.84 2.22 | 1.5 4.7 1.1 3.1 | - | - | - |

(gfnff: SCONF 2.24, UPU23 2.95, aggregate 1.465. SCONF, UPU23 and the aggregate were re-measured by the orchestrator on copies in fresh directories, see 9.6; the values of the first version of this table for these three columns were wrong; n.m. = not re-measured.) ACONF, Amino20x4, BUT14DIOL, ICONF, MCONF, PCONF21 are unchanged to
3 decimals at every s (no 1-4 O..O pair). NCI (261), charged NCI (43), IDISP (6): unchanged to 3 decimals at 0.95 and 0.9
(4.157 / 40.896 / 20.716). Barriers (190) 52.558 -> 52.557, isomerisations (102) 39.473 -> 39.481, closed-shell reactions
(301) 222.016 -> 221.994 at 0.9 (BHROT27 1.887 -> 1.881, ISO34 35.23 -> 35.30, PArel 40.29 -> 40.22, FH51 42.54 -> 42.45,
MB16-43 372.75 -> 372.70; all others identical). Train-half choice: MAD minimum at s = 0.85 (0.8 to 0.85 within 0.02); the
swap (choice on test: minimum 0.8) gives train 1.71 at that s: the sugar optimum is stable between the halves.
UPU23 per reaction: 20 of 23 errors are negative at HEAD (products too stable, -1.2 to -7.0) and the scale makes 18 of them
more negative (ribose 2'/3'-OH and phosphate-ester pairs, 8 pairs per structure of which 3 involve a P-bound oxygen, anion).

### 9.4 Reading against the acceptance rules

- Sugar: ranking improves monotonically with 1 - s (pooled and per sugar), MAD improves on both halves down to s = 0.8;
  the aGlu SD rises +0.02 (0.95), +0.07 (0.9), +0.15 (0.85) against the +0.05 limit; lowest gap unchanged or better.
- SCONF does NOT improve (clean re-measurement, n = 17): 1.78 -> 1.80 / 1.84 / 1.90 at s = 0.95 / 0.9 / 0.85 (gfnff 2.24: rule A margin kept); the GMTKN55 conformer
  aggregate (n = 285) 1.543 -> 1.552 / 1.562 / 1.574 (<= 1.6, within the +0.05 rule for n >= 100); matrix, barriers and reactions unchanged within rounding.
- **UPU23** (clean re-measurement, n = 23): 2.84 -> 2.93 (+0.09 at 0.95), 3.03 (+0.19 at 0.9), 3.13 (+0.29 at 0.85); rule A (<= 2.90, gfnff 2.95) fails at
  every s, rule B (<= 3.04) passes at 0.95 and at 0.9 (margin 0.013) and fails at 0.85. s = 0.95 meets every condition (aGlu SD +0.02);
  s = 0.9 meets rule B but the aGlu SD rises +0.07 against the +0.05 limit. The switch stays opt-in at 1.0, the options are reported.
- Physics: the class energy is the fixed-charge repulsion of vicinal oxygens (O-C-C-O, +12 to +20 kcal/mol per pair at the
  EEQ charges), which the gauche/anti torsion balance of the sugar ring sees in full; a classical 1-4 scaling of 0.8 to 0.9 is
  the usual remedy for exactly this term, and here it corrects the 1C4 ring flip and the beta ranking, but the anionic
  ribose-phosphate conformers of UPU23 already lean the other way, so the same scale pushes them further.

### 9.5 Orchestrator re-measurement (Nov 11, 2026)

- The GMTKN55 conformer numbers of the first version of 9.3 (SCONF 1.72 / 1.44 / 1.62 / 1.86, UPU23 3.04 / 3.37 / 3.57 / 3.41 for s = 0.95 ... 0.8)
  were not monotonic in s and not reproducible: the measurement harness ran `curcuma -sp` on the dataset files in place, and GFN-FF
  writes its `<name>.topo.json` next to the input, i.e. into the shared dataset directory (2035 such files, all of Nov 11), so a run with
  one value of the scale read the cache of another value. Re-measured with a copy of each structure in a fresh directory (both builds,
  v1 5311e3fc and the final build e834f3ad, agree to all printed digits): SCONF 1.78 / 1.80 / 1.84 / 1.90 and UPU23 2.84 / 2.93 / 3.03 / 3.13 for
  s = 1.0 / 0.95 / 0.9 / 0.85, conformer aggregate 1.543 / 1.552 / 1.562 / 1.574. Unchanged (3 decimals): NCI 4.157, charged NCI 40.896, IDISP 20.716, barriers 52.558,
  isomerisations 39.473 -> 39.477, closed-shell reactions 222.016 -> 221.993.
- Sugar set: reproduced exactly (own directory per frame): s = 0.9 train 1.77 / 1.87 / 0.75, test 1.94 / 2.14 / 0.49; s = 0.95 train 1.89 / 1.90 / 0.72, test 2.07 / 2.20 / 0.45.
- FD gradient on a sugar molecule (27 atoms, 81 components, unique directory per energy): 3.2e-10 Eh/A at s = 1.0 and at 0.9 for the final build and v1. With the
  topology cache reused between the displaced geometries the v1 build shows 1.2e-3 Eh/A at s = 0.9 (energy +1.6e-3 Eh after a run with another scale in the
  same directory); the final build is consistent in that path too (0.0 difference).

### 9.6 Not measured

Optimised geometries or MD with the switch; the matrix and reaction sets at s < 0.9; a per-element or charge-dependent
variant of the class (e.g. excluding oxygens bonded to P, which would be fitted to UPU23); the liquid with the switch (bitwise
identical to HEAD by construction, so not run); GPU; the periodic cell (refused).
