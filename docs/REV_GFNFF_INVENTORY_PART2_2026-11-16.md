# rev-gfnff inventory part 2: MOR41, S30L-CI, sugar DLPNO set (Nov 16, 2026)

AI-generated, machine-measured, not human-tested. Companion of [REV_GFNFF_INVENTORY_2026-11-16.md](REV_GFNFF_INVENTORY_2026-11-16.md) (GMTKN55) and [REV_GFNFF_ABLATION_2026-11-16.md](REV_GFNFF_ABLATION_2026-11-16.md); covers the sets those did not measure. Goals in [REV_GFNFF_ROADMAP.md](REV_GFNFF_ROADMAP.md).

## What was measured

Same binary and conventions as the inventory: `release/curcuma` md5 862b3bbb (state `aa27f9f3`), `-sp`, `-cache_topology false`, 1 thread, **one run per structure, no repeat**, each structure in a fresh directory with a copy of the file, **charge 0 and closed shell for every structure** (MOR41: neutral singlets by the data set; S30L-CI: the counterion variant has no .CHRG files, so charge 0 is the data-set convention, spin was not checked per complex). Columns: `gfnff` = `-method gfnff`; `revgfnff` = defaults; the others are `-method revgfnff` with one rule switched back (switch names as in the ablation document): `wellgauss` = `rev_well_form gauss`, `noshare` = `rev_valence_share false`, `noover` = `rev_over_coord false`, `nocation` = `rev_cation_nonbonded false`, `legacyshare` = `rev_share_metal_pairs true`, `allsimple` = wellgauss + noover + noshare + `rev_bond_weight false` + `rev_term_weights false` + `rev_blend_repulsion false` + `hb_coop_term off` + `hb_qassist off` + nocation. Energies in kcal/mol; MAD and signed mean (calc - ref) over the reactions, n as stated. MOR41 and S30L-CI were run by an own driver (reaction assembly as in `scripts/mor41_validation.py`, association energies as in `scripts/s30lci_gfnff_compare.py`), the sugar set with `scripts/sugar_confs_eval.py` (own cache per variant).

## Summary

| set | n | gfnff | revgfnff | wellgauss | noshare | noover | allsimple |
|---|---:|---:|---:|---:|---:|---:|---:|
| MOR41 reaction MAD | 41 | 62.57 | 58.49 | 58.80 | 58.49 | 58.49 | 58.65 |
| MOR41 signed | 41 | +56.36 | +54.23 | +52.65 | +54.23 | +54.23 | +52.50 |
| S30L-CI association MAD | 30 | 10.44 | 10.23 | 10.56 | 10.23 | 10.29 | 10.40 |
| S30L-CI signed | 30 | +6.36 | +6.53 | +6.41 | +6.53 | +6.45 | +6.37 |
| Sugar train MAD / rho | 174 | 2.18 / 0.67 | 2.03 / 0.69 | 2.28 / 0.65 | 2.03 / 0.69 | 2.03 / 0.69 | 2.21 / 0.66 |
| Sugar test MAD / rho | 171 | 2.29 / 0.39 | 2.21 / 0.41 | 2.33 / 0.38 | 2.21 / 0.41 | 2.21 / 0.41 | 2.31 / 0.39 |
| Sugar all, SD within sugar (mean of 4) | 345 | 2.29 | 2.20 | 2.32 | 2.20 | 2.20 | 2.31 |

Further MOR41 columns: `nocation` 58.49 (+54.23), `legacyshare` 66.10 (+61.84); the 66.10 is the value before the Nov 14 default change, reproduced. 

## MOR41

- revgfnff is better than gfnff by 4.08 kcal/mol MAD (58.49 against 62.57), better in 23 of 41 reactions and worse in 18 (tolerance 0.05); both are far from the DLPNO reference and **systematically too positive** (signed +54 and +56): the force fields do not bind the metal-ligand bonds strongly enough.
- `noshare`, `noover` and `nocation` are identical to the default on all 95 structures except `noover` (82 of 95 differ by at most 0.006 kcal/mol): none of these rules acts on MOR41 now that metal pairs are out of the valence share (`legacyshare` brings back 66.10, 3 of 95 structures change, by up to 120 kcal/mol). `wellgauss` changes all 95 structures (absolute species energies move by up to 958 kcal/mol) but the MAD only by +0.31; `allsimple` 58.65. The 4 kcal/mol gain over gfnff is therefore not carried by any of the ablated rules; it comes from rules not switched here (unmeasured which).
- Largest differences revgfnff against gfnff (reaction energy, kcal/mol; reaction id, metal of the educt complex from the element counts of the structure files): 6 (-82.9; Cr, educt + H2), 4 (-78.1; Co, educt + CO), 7 (-77.7; W, educt + H2), 5 (+45.4; Mn, educt + CO), 17 (+44.2; Ru, educt + MeOH). Next: 39 (-42.7; Rh, dimerisation 2 ED39), 2 (-42.3; Fe, educt + CO). The error shrinks in 2, 4, 5, 6, 7, 39 and grows in 17 (+21.8 to +66.0), 15 (+71.1 to +100.4), 3, 14; no chemical classification beyond the reactants of `reactions.dat` was done.
- Largest remaining errors of revgfnff: 4 (+200.8), 9 (+146.2), 8 (+130.4), 10 (+119.1), 15 (+100.4); 8-10 are + H2 / + C3H8 reactions, 15 + CO2.

Per reaction (kcal/mol, error = calc - reference):

| reaction | reference | gfnff | revgfnff | err gfnff | err revgfnff | rev - gfnff (energy) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | -43.1 | -23.3 | -23.7 | +19.8 | +19.4 | -0.5 |
| 2 | -46.6 | -18.1 | -60.4 | +28.5 | -13.8 | -42.3 |
| 3 | -27.6 | -45.9 | -35.6 | -18.3 | -8.0 | +10.3 |
| 4 | -62.5 | 216.4 | 138.3 | +278.9 | +200.8 | -78.1 |
| 5 | 3.7 | -66.4 | -20.9 | -70.1 | -24.6 | +45.4 |
| 6 | -23.2 | 119.4 | 36.4 | +142.6 | +59.6 | -82.9 |
| 7 | -16.2 | 104.3 | 26.5 | +120.5 | +42.7 | -77.7 |
| 8 | -17.2 | 103.8 | 113.2 | +121.0 | +130.4 | +9.4 |
| 9 | -18.7 | 107.9 | 127.5 | +126.6 | +146.2 | +19.6 |
| 10 | -22.6 | 94.1 | 96.5 | +116.7 | +119.1 | +2.4 |
| 11 | 27.0 | 63.8 | 81.2 | +36.8 | +54.2 | +17.5 |
| 12 | -29.8 | -15.6 | -16.3 | +14.2 | +13.5 | -0.8 |
| 13 | -43.2 | 3.0 | 3.4 | +46.2 | +46.6 | +0.4 |
| 14 | -52.0 | -49.1 | -62.5 | +2.9 | -10.5 | -13.4 |
| 15 | -4.1 | 67.0 | 96.3 | +71.1 | +100.4 | +29.3 |
| 16 | -39.8 | -57.0 | -49.8 | -17.2 | -10.0 | +7.2 |
| 17 | -16.1 | 5.7 | 49.9 | +21.8 | +66.0 | +44.2 |
| 18 | -34.2 | 37.0 | 26.6 | +71.2 | +60.8 | -10.4 |
| 19 | -40.1 | 48.8 | 38.0 | +88.9 | +78.1 | -10.8 |
| 20 | -30.2 | 44.4 | 60.4 | +74.6 | +90.6 | +16.0 |
| 21 | -15.1 | 21.7 | 40.3 | +36.8 | +55.4 | +18.6 |
| 22 | -35.9 | 22.6 | 44.4 | +58.5 | +80.3 | +21.8 |
| 23 | -55.0 | 18.0 | 29.1 | +73.0 | +84.1 | +11.1 |
| 24 | -41.6 | -24.4 | -24.7 | +17.2 | +16.9 | -0.3 |
| 25 | -45.9 | -28.5 | -28.4 | +17.4 | +17.5 | +0.1 |
| 26 | -36.4 | -21.0 | -21.9 | +15.4 | +14.5 | -0.8 |
| 27 | -21.8 | 1.3 | 0.0 | +23.1 | +21.8 | -1.2 |
| 28 | -36.3 | -19.9 | -20.8 | +16.4 | +15.5 | -0.9 |
| 29 | -28.3 | 8.9 | 7.7 | +37.2 | +36.0 | -1.1 |
| 30 | -14.0 | 35.0 | 30.9 | +49.0 | +44.9 | -4.1 |
| 31 | -29.9 | 19.9 | 19.3 | +49.8 | +49.2 | -0.6 |
| 32 | -1.8 | 3.5 | 4.1 | +5.3 | +5.9 | +0.5 |
| 33 | -10.7 | 68.9 | 82.7 | +79.6 | +93.4 | +13.8 |
| 34 | -25.6 | 80.1 | 78.2 | +105.7 | +103.8 | -1.9 |
| 35 | -30.9 | 67.0 | 67.5 | +97.9 | +98.4 | +0.5 |
| 36 | -39.8 | 32.8 | 54.8 | +72.6 | +94.6 | +22.0 |
| 37 | -14.0 | 61.8 | 56.4 | +75.8 | +70.4 | -5.4 |
| 38 | -64.4 | -16.8 | -20.3 | +47.6 | +44.1 | -3.6 |
| 39 | -63.9 | 48.5 | 5.8 | +112.4 | +69.7 | -42.7 |
| 40 | -65.8 | -0.5 | -0.0 | +65.3 | +65.8 | +0.5 |
| 41 | -3.2 | -25.0 | -23.6 | -21.8 | -20.4 | +1.4 |

## S30L-CI

30 host-guest complexes (23-30 with explicit counterion), 90 single points per column, E(AB) - E(A) - E(B) from the Turbomole coordinates (Bohr to Angstrom as in the script). Complexes of up to 129 atoms: a single point takes well below 1 s; no probe run was needed.

- revgfnff 10.23 against gfnff 10.44 (the gfnff value reproduces the 10.445 of the Oct 24 changelog line). Neutral complexes 1-22: 3.53 against 3.13 (revgfnff slightly worse); charged complexes 23-30: 28.66 against 30.55.
- **Complex 29 dominates both numbers**: association energy +85.5 (gfnff) and +66.1 (revgfnff) against reference -47.5. Without it (n = 29) the MAD is 6.67 (revgfnff) against 6.22 (gfnff), i.e. **revgfnff is worse once the one outlier is removed**; allsimple 6.20, wellgauss 6.36. Complexes 23 and 24 are about 37 and 31 kcal/mol too weak in both methods.
- Largest differences revgfnff against gfnff: 29 (-19.5), 23 (+3.4), 22 (+3.1), 30 (+3.0), 17 (+3.0); all other complexes within 3 kcal/mol. Complex 4 (-20.3 reference) is -10.5 / -10.2 in both methods.
- Ablation: `noshare` changes no complex by more than 1.0 kcal/mol, `noover` only complex 15 (-1.9). `wellgauss` carries the differences: complex 29 +66.1 -> +84.9 (the gfnff value, so the mg3 well causes the -19.5 of complex 29), 30 -57.9 -> -63.7, 17 -27.4 -> -24.4, 18, 22, 23 by 2-3 kcal/mol; in 17, 18, 22, 23 away from the reference.

| complex | reference | gfnff | revgfnff | wellgauss | noshare | noover | allsimple |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | -29.0 | -28.8 | -29.0 | -28.8 | -29.0 | -29.0 | -28.8 |
| 2 | -20.8 | -20.8 | -20.8 | -20.8 | -20.8 | -20.8 | -20.8 |
| 3 | -23.5 | -20.1 | -20.0 | -20.2 | -20.0 | -20.0 | -20.2 |
| 4 | -20.3 | -10.5 | -10.2 | -10.7 | -10.2 | -10.2 | -10.7 |
| 5 | -29.0 | -28.8 | -29.2 | -28.7 | -29.2 | -29.2 | -28.7 |
| 6 | -25.5 | -25.2 | -24.9 | -25.2 | -24.9 | -24.9 | -25.2 |
| 7 | -35.1 | -36.6 | -36.1 | -36.6 | -36.1 | -36.1 | -36.6 |
| 8 | -36.8 | -39.3 | -38.7 | -39.3 | -38.7 | -38.7 | -39.3 |
| 9 | -28.4 | -33.9 | -33.9 | -33.8 | -33.9 | -33.9 | -33.8 |
| 10 | -29.8 | -35.6 | -35.7 | -35.6 | -35.7 | -35.7 | -35.6 |
| 11 | -33.0 | -41.8 | -42.0 | -41.6 | -42.0 | -42.0 | -41.7 |
| 12 | -33.9 | -41.8 | -42.0 | -41.7 | -42.0 | -42.0 | -41.7 |
| 13 | -30.8 | -27.0 | -26.6 | -26.9 | -26.6 | -26.6 | -26.9 |
| 14 | -31.3 | -31.4 | -31.1 | -31.3 | -31.1 | -31.1 | -31.3 |
| 15 | -17.4 | -18.0 | -17.6 | -16.5 | -17.6 | -19.5 | -17.7 |
| 16 | -25.1 | -25.5 | -26.6 | -24.8 | -26.6 | -26.8 | -24.9 |
| 17 | -33.4 | -27.4 | -24.4 | -27.1 | -24.4 | -24.4 | -27.4 |
| 18 | -23.3 | -22.9 | -21.1 | -22.7 | -21.1 | -21.1 | -22.9 |
| 19 | -17.5 | -17.2 | -16.2 | -16.8 | -16.2 | -16.2 | -17.2 |
| 20 | -19.2 | -19.6 | -18.8 | -19.3 | -18.8 | -18.8 | -19.7 |
| 21 | -24.2 | -33.0 | -31.8 | -32.9 | -31.8 | -31.8 | -32.9 |
| 22 | -42.6 | -40.6 | -37.5 | -40.6 | -37.5 | -37.5 | -40.6 |
| 23 | -67.3 | -30.7 | -27.3 | -30.8 | -27.3 | -27.3 | -30.8 |
| 24 | -75.4 | -44.7 | -41.9 | -43.6 | -42.1 | -42.5 | -44.4 |
| 25 | -29.1 | -34.1 | -33.5 | -34.1 | -33.5 | -33.5 | -34.1 |
| 26 | -29.4 | -34.4 | -33.7 | -34.4 | -33.7 | -33.7 | -34.4 |
| 27 | -36.3 | -23.5 | -22.2 | -23.5 | -22.2 | -22.2 | -23.5 |
| 28 | -32.0 | -19.5 | -18.4 | -19.5 | -18.4 | -18.3 | -19.5 |
| 29 | -47.5 | 85.5 | 66.1 | 84.9 | 66.1 | 66.1 | 84.6 |
| 30 | -52.1 | -60.8 | -57.9 | -63.7 | -57.9 | -57.9 | -61.2 |

## Sugar DLPNO set (n = 345, train 174 / test 171)

Table rows: see the summary. Per sugar SD of the error (all 345 frames, reference frame = lowest DLPNO energy overall; aGlu n = 64, bGlu n = 108, aGal n = 76, bGal n = 97):

| sugar | gfnff | revgfnff | wellgauss | noshare | noover | allsimple |
|---|---:|---:|---:|---:|---:|---:|
| aGlu | 1.91 | 1.75 | 1.91 | 1.75 | 1.75 | 1.92 |
| bGlu | 3.01 | 2.81 | 3.08 | 2.81 | 2.81 | 3.03 |
| aGal | 1.73 | 1.79 | 1.70 | 1.79 | 1.79 | 1.73 |
| bGal | 2.53 | 2.44 | 2.57 | 2.44 | 2.44 | 2.54 |

- gfnff reproduces the table in SUGAR_REFERENCE_SET.md (2.18 / 0.67 and 2.29 / 0.39); revgfnff at aa27f9f3: train 2.03 / test 2.21 against 2.18 / 2.29. The improvement over gfnff (0.15 train, 0.08 test) is of the size the data set document says is not tested for significance.
- noshare and noover are identical to the default to the printed digits (no metals, no over-coordination in these molecules); `wellgauss` and `allsimple` lose the improvement and land at the gfnff level (2.28 / 2.33, 2.21 / 2.31), so on the sugars the mg3 well is what gives revgfnff its small advantage, the opposite of the isomerisation sets of the GMTKN55 ablation. Spearman test 0.41 against 0.39: no ranking gain.

## Not measured / caveats

- One run per structure, no repeat; charge 0 and closed shell for all; Spearman and MAD of the sugar set are not tested for significance (data set document); the five-structure per-reaction attributions above (metals) come from the element composition of the species, not from a term decomposition (no `-verbosity 2` term tables were run).
- Not measured: the react-mode baseline, liquids, MOR41 per structure against xtb or pprcht (only reaction energies against DLPNO), the columns `nobw`, `notw`, `norepblend`, `hbcoop`, `hbq` for these sets (only inside `allsimple`), GPU.
- MOR41 sign: error = calc - reference; the reference sign convention is that of `reactions.dat` (products minus reactants).
- Raw data: session scratchpad `inv2/cache.json`, `inv2/sugar/o_*.json` (not versioned).
