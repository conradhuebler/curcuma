# RWP-Q Q39: where the metal errors of revgfnff b2 sit, Dec 19, 2026

AI-generated evaluation, machine-run, no human review. No source change, no ORCA. Data: the Q37 energies
(`test_cases/revgfnff_q37/energies_{A,B,C,D}.json`, A gfnff, B b2, C b1s, D b0; binary copy `curcuma_b2`, md5 477e49a0 verified)
plus new `-sp -verbosity 2` runs of that binary (1 thread, 4 parallel) for the top-10 reactions per set. Scripts and small
results: `test_cases/revgfnff_q39/` (`analyze_q39.py`, `extra_q39.py`, `terms_q39.py`, `terms_table.py`, `mb16_overcoord.py`,
`s30l_q39.py`; tables `results_q39.md`, `results_q39_extra.md`, `terms_table.md`, `s30l_terms.txt`, `metal_reactions.csv`).
Errors are calc - ref in kcal/mol (1 kcal/mol = 4.184 kJ/mol; multiply by 4.184 for kJ/mol); n = reactions unless stated.
"Metal" is the Q37 definition (any structure of the reaction holds an element of the list in `analyze_q37.py`).

## Answer in plain words
The GMTKN55 metal MAD (gfnff 255.5, b2 211.6, n = 105) is not a transition-metal problem. All 105 reactions hold main-group
metals (Li, Be, Na, Mg, Al, K, Pb, Bi); no transition metal occurs in GMTKN55. 7 of the 105 reactions are ionisation energies of
bare atoms or ions (G21IP n = 5, DIPCS10 n = 2) and 41 are the artificial 16-atom clusters of MB16-43. Without the ionisation
energies the MADs are 197.1 (gfnff) and 150.0 (b2) (n = 98); additionally without MB16-43 they are 48.3 and 42.9 (n = 57).
Of the b2 - gfnff gain of -43.9 kcal/mol (n = 105), MB16-43 supplies -40.95 and CHB6 -2.8.
The transition-metal errors are in MOR41 (n = 41): gfnff MAD 62.6, b2 56.2; 36 of 41 reactions are under-bound by a median
+46.9 kcal/mol, spread over every metal, and b2 does not touch them (31 of 41 change by < 5 kcal/mol). There is no
single reaction or reference problem to blame there and no lever in b2's current switches; there is one testable hypothesis
(per element-pair metal-ligand bond depth), with a weak data basis. The one b2-specific metal defect is an over-coordination
outlier in a single MB16-43 structure (below).

## 1. GMTKN55 metal reactions (n = 105)
| arm | n | MAD | MD | median abs | max abs | share of sum abs in top 10 |
|---|---:|---:|---:|---:|---:|---:|
| gfnff | 105 | 255.5 | -87.5 | 83.1 | 1910.5 | 0.40 |
| b2 | 105 | 211.6 | -0.5 | 79.4 | 1910.5 | 0.49 |
| b1s | 105 | 211.7 | -9.6 | 82.5 | 1910.5 | 0.49 |
| b0 | 105 | 223.3 | +81.6 | 79.4 | 1910.5 | 0.46 |

(10 reactions are 9.5 % of the set.) Top 10 by |error| (b2): DIPCS10 mg -> mg2+ (+1910.5), MB16-43#22 (-1860.0; gfnff -280.6),
DIPCS10 be (+1663.5), G21IP mg (+882.6), MB16-43#29 (-812.2), G21IP li (+810.9), al (+778.3), be (+771.8), na (+694.3), MB16-43#23
(-665.4). Seven of the ten (all G21IP and DIPCS10) have identical errors in all four arms. Full lists: `results_q39.md`.

By subset (metal reactions; MAD gfnff / b2, n): MB16-43 403.9 / 299.0 (41), G21IP 787.6 / 787.6 (5), DIPCS10 1787.0 / 1787.0 (2),
W4-11 112.8 / 112.8 (9), ALK8 59.1 / 61.2 (8), AL2X6 59.0 / 58.7 (6), ALKBDE10 34.8 / 34.8 (9), CHB6 51.4 / 2.4 (6),
HEAVY28 0.9 / 0.9 (14). MB16-43 carries 62 % of the gfnff error sum, G21IP 15 %, DIPCS10 13 %.
By element (reactions holding the element, overlapping, n >= 3; gfnff / b2 MAD): Al 306.1 / 199.2 (44), Li 290.8 / 199.9 (25),
Mg 503.9 / 479.7 (18), Na 291.7 / 205.1 (12), Be 370.2 / 345.6 (9), Bi 1.1 / 1.1 (8), Pb 5.6 / 5.6 (8), K 26.0 / 7.6 (3).
The per-element MADs mirror the subset mix (the same MB16-43 and ionisation reactions are counted under several elements);
Bi and Pb (HEAVY28) are fine and the per-element table is not independent evidence. By class: neutral closed shell
n = 34 59.0 / 101.4 (b2 worse, see 3), charged n = 14 565.8 / 544.8, open shell n = 62 336.1 / 243.2.
Sign: gfnff over-binds in 80 of 105 (b2 67); the large positive errors are the ionisation energies.

Where b2 differs from gfnff (n = 105): 57 reactions shift by < 5, 41 by > 50 (median +0.1, quartiles 0.0 / +165.9).
|error| improves by > 10 in 34, worsens by > 10 in 12, within 10 in 59; sum of improvements -7526, of worsenings +2916 kcal/mol.
The shift is almost entirely the Bond term (table in 3).

### MOR41 (n = 41, all transition metal or Al; closed-shell singlets per `docs/MOR41_VALIDATION.md`)
| arm | n | MAD | MD | median abs | max abs | top-10 share |
|---|---:|---:|---:|---:|---:|---:|
| gfnff | 41 | 62.6 | +56.4 | 49.8 | 278.9 | 0.51 |
| b2 | 41 | 56.2 | +46.6 | 48.3 | 154.1 | 0.48 |
| b1s | 41 | 57.0 | +48.4 | 48.2 | 188.9 | 0.48 |
| b0 | 41 | 58.5 | +54.2 | 54.2 | 200.8 | 0.49 |

Under-binding: err > 0 in 37 (gfnff) and 36 (b2) of 41. Subtracting the median error leaves MAD 42.5 / 38.7, so about 30 % of the
MAD is a common offset, the rest scatters. Top 10 (b2): #4 Co +154.1 (gfnff +278.9), #9 Rh +127.2, #8 Ir +121.7, #10 Rh +117.0, #39 Rh +112.6,
#34 Ru +110.5, #35 Ru +97.6, #5 Mn -92.1, #19 Ir +89.1, #33 Ru +87.0. b2 - gfnff: 31 of 41 within +-5, 4 with |shift| > 50 (#4 -124.8, #6 Cr -76.9,
#7 W -73.6; #5 Mn -22.1); improved by > 10: 6, worsened by > 10: 3, within 10: 32 (n = 41). By element (n reactions holding the element; gfnff / b2 MD):
Ru (10) +37.3 / +38.4, Ir (6) +81.2 / +82.2, Rh (6) +74.0 / +70.5, Cr (3) +58.9 / +33.0, Ni (3) +18.6 / -16.2, Pt (3) +45.4 / +45.4, Mo (3) +65.4 / +65.9.
By period (reactions, overlapping): 3d (10) MD +53.5 / +20.7, 4d (21) +49.2 / +48.9, 5d (10) +74.4 / +67.6. By partner molecule: H2 addition (n = 4) MD +127.7 / +90.3,
CO (5) +47.8 / +18.5, COD exchange (7) +27.7 / +22.5, C2H4 (3) +44.4 / +44.2 (small classes, `results_q39_extra.md`). Oxidation state is not recorded in the
test set; every MOR41 structure is neutral (charge 0), no oxidation-state split was derived.

### S30L-CI (n = 30, 2 with a metal: Na in complexes 29 and 30)
Association-energy error gfnff / b2 / b1s / b0: complex 29 +133.0 / +74.9 / +91.0 / +113.6; complex 30 -8.8 / -11.9 / -11.8 / -5.8
(`s30l_terms.txt`). In complex 29 the interaction Bond term (AB - A - B) is +104.3 (gfnff) and +45.9 (b2) kcal/mol; all other terms agree to
< 1 kcal/mol except H-bond cooperativity +1.6 and nonbonded repulsion -1.3. The error therefore sits in the bond/topology partition of the Na complex; n = 1, no
further conclusion. Complex 30 is unchanged.

## 2. Is the error a reference or port problem?
- MOR41: curcuma gfnff reproduces pprcht/gfnff with per-structure MAD 0.47 (`docs/MOR41_VALIDATION.md`), so the +56 kcal/mol is the force field's own error against DLPNO-CCSD(T),
  not a port bug. Structures are closed-shell singlets; no spin problem. Whether the DLPNO reference itself is off by tens of kcal/mol for these oxidative additions was not tested.
- G21IP and DIPCS10 (n = 7): the reference is an ionisation energy of a free atom or ion. The terms show only a Coulomb difference (gfnff and b2 identical, e.g. mg: 2432.6 kcal/mol
  Coulomb sum vs error +1910.5; n = 7 reactions, `terms_table.md`). A force field with fixed bonding and EEQ charges has no ionisation energy; the 7 reactions are a class mismatch, not a lever.
- MB16-43 (n = 41): artificial stress-test clusters; `docs/GMTKN55_VALIDATION.md` records that pprcht and xtb differ by 30-85 kcal/mol on them and that all three engines miss the published
  decomposition energies by 380-400 kcal/mol MAD. Reference-side problem and force-field problem cannot be separated here.
- W4-11 (n = 9 metal reactions): atomisation of small molecules to atoms (open-shell atoms); gfnff 112.8 both arms, not b2-sensitive.

## 3. Term decomposition (`-sp -verbosity 2`, b2 binary, top-10 reactions per set and arm, 24 reactions, 122 single points; sums of coeff x term, kcal/mol)
The verbosity-2 table has Bond, Angle, Dihedral, Inversion, Dispersion, Repulsion (bonded), Repulsion (nonbond), Coulomb, H-bonds, X-bonds, BATM, OverCoord. It does not split the Bond term by
atom pair, so metal-ligand bonds against the rest are not separable with the existing output (no per-bond dump was run).
- MOR41 (10 + 2 reactions, n = 12 listed in `terms_table.md`): the Bond term carries the error, e.g. #10 error +116.7 with Bond +120.5, #4 +278.9 with Bond +253.3, #9 +126.6 with Bond +106.1, #19 +88.9
  with Bond +65.0; Dispersion, Coulomb, Repulsion, HB/XB, OverCoord each |sum| <= 37 and mostly < 10. The b2 - gfnff difference is the Bond term alone (#4 -124.8, #6 -76.9, #7 -79.1 with
  Repulsion (nonbond) +5.6, #5 -22.1, others < 8); OverCoord b2 - gfnff <= 0.0 in all 12.
- G21IP/DIPCS10 (7): Coulomb only; no b2 effect.
- MB16-43 (#21, #22, #23, #29, #36): the b2 - gfnff shift is Bond +405.5, +96.2, +555.9, +199.9, +426.0 respectively (gfnff Bond -235.7, +29.4, -208.1, +92.2, -206.4), i.e. b2 removes the
  over-binding of gfnff in the bond term (error -856 -> -451, -1136 -> -665, -879 -> -456, -1011 -> -812) but does not reach the reference (b2 still over-bound by 665 to 812 kcal/mol, n = 4).
  In #22 b2 adds an OverCoord sum of -1675.6 (species 23 contributes +837.8 kcal/mol; weight -2), turning -280.6 into -1860.0; this single reaction adds 17.7 kcal/mol to the b2 metal MAD of 211.6 (n = 105).
  MB16-43 without #22: gfnff 407.0, b2 260.0 (n = 40).

### OverCoord in MB16-43 (all 58 structures, b2 default, `mb16_overcoord.py`)
Metal-containing structures (Li, Be, Na, Mg, Al, K, Ca; n = 46): median 0.0, max 837.8 kcal/mol, 12 above 10 kcal/mol; metal-free structures (n = 12): max 22.8, 1 above 10.
Size is confounded (metal-containing ones are the large clusters). With `-gfnff.rev_over_metal_pairs true` the metal-containing structures rise to median 113.3 and 35 of 46 above 10, so the default metal-pair
exclusion matters; the remaining default OverCoord comes from non-metal pairs in metal-containing clusters (B, Si, F neighbours of Mg in structure 23). Which atom carries the 837.8 was not resolved (no per-atom output).
Worst: structure 23 (Mg) 837.8, 18 (Al) 100.7, 09 (Li) 98.6, 32 (Al, Li) 84.0.

## 4. Levers (hypotheses; only what the data carry)
1. MOR41 under-binding is a bond-term effect of about +47 kcal/mol (median, n = 41) on every metal. Candidate lever inside the design rule: a metal-ligand bond depth per element pair (or per metal element x ligand
   atom), nothing per functional group. Cheapest refuting measurement: fit one depth scale per (metal element, ligand element) pair on MOR41 and test leave-one-reaction-out; the hypothesis dies if the held-out MAD
   does not fall below the offset-only value 38.7 (b2, n = 41) or if the fitted scales are not consistent across reactions of one element (Ru n = 10, Rh n = 6, Ir n = 6 only; the other metals have n <= 3). Counter-evidence
   already in the vault (Oct 17, 2026, refit probe on bond classes, leave-one-subset-out): MOR41 behaved like the null model, the error of gfnff is not bond-additive. The probe covered bond classes of GMTKN55 and
   MOR41 together, not metal-ligand element pairs, so it does not decide this hypothesis. A fit on MOR41 is in-sample for the only transition-metal set; no independent holdout exists in the repository (S30L-CI has two Na complexes).
2. b2 over-coordination near main-group metals: a single reaction (MB16-43#22) costs 17.7 kcal/mol of the metal MAD; the term is below 10 kcal/mol in 34 of 46 metal-containing MB16-43 structures. Cheapest check: per-atom OverCoord of
   structures 23, 18, 09 (n = 3) to see whether the atom is the metal (then the Option A exception needs a valence rule for that element) or a B/Si neighbour (then it is not a metal question). Not a transition-metal issue.
3. Charge model (EEQ at metals) and dispersion: the data do not support them as the error carrier. Coulomb differs only for the ionisation reactions (class mismatch); Dispersion and Coulomb sums in the 12 MOR41 reactions are
   <= 37 and mostly < 10 kcal/mol against Bond errors of 65 to 253. No measurement that would reject them exists, and none is proposed.
4. G21IP/DIPCS10 and W4-11 metal reactions (n = 16): no lever; exclude from any metal scoring.

## Not tested
b2 binary is the Q37 copy (built before Q36); oxidation state and spin per metal not derived; no per-bond metal-ligand split; no comparison to GFN2 or DFT for the MOR41 outliers; verbosity-2 terms were run for
24 reactions only; elements with n < 3 not evaluated; no independent holdout for transition metals.
