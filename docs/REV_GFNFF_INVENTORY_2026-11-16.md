# rev-gfnff inventory against GFN-FF on GMTKN55 (Nov 16, 2026)

AI-generated, machine-measured, not human-tested. Baseline for the goals G0-G4 in [REV_GFNFF_ROADMAP.md](REV_GFNFF_ROADMAP.md) (section "Goals").

## What was measured

`curcuma -sp in.xyz -method revgfnff` and `-method gfnff` with the defaults of Nov 16, 2026 (merge `aa27f9f3`, `release/curcuma` md5 862b3bbb, `-cache_topology false`, 1 thread, one run per structure, charge from the data set, **multiplicity ignored: every structure closed-shell**, so open-shell sets (BH76 radicals, W4-11, G21IP, G21EA, PA26, ...) are the same bad approximation for both methods). 55 GMTKN55 subsets, 5092 single points; reference energies from `DatasetsInfo/GMTKN55/*.json`. MAD in kcal/mol over the reactions of a subset, n = reactions used. Reactions skipped because a species name has no structure file: ACONF 6, ALK8 1, BH76 4, DIPCS10 10 (set not evaluated), FH51 1, MB16-43 1, SIE4x4 16 (set not evaluated). BH76RC takes its structures from the BH76 folder. Not measured here: MOR41, S30L-CI, the react-mode baseline, liquids, the sugar DLPNO set (see the roadmap).

## Pooled by chemical class (classes of `scripts/gmtkn55_reactions.py`, MAD pooled over reactions)

| class | sets | n | revgfnff | gfnff | rev - gfnff |
|---|---:|---:|---:|---:|---:|
| conformers | 8 | 279 | 1.57 | 1.49 | +0.08 |
| intramolecular_nci | 1 | 6 | 20.72 | 21.20 | -0.48 |
| nci | 9 | 261 | 3.41 | 3.90 | -0.50 |
| charged_nci | 3 | 43 | 32.26 | 38.86 | -6.60 |
| isomerisation | 5 | 102 | 39.56 | 31.45 | +8.11 |
| barriers | 7 | 190 | 52.43 | 39.99 | +12.44 |
| reactions_closed_shell | 15 | 320 | 157.20 | 171.38 | -14.18 |
| reactions_open_shell | 5 | 265 | 168.57 | 167.51 | +1.06 |

Conformers 1.57 against 1.49 (target of the validation matrix: <= 1.6, met); charged NCI 32.26 against 38.86 (matrix target <= 38.9, met); isomerisation and barriers are **worse** than gfnff (dominated by PX13, PArel, ISO34).

## All subsets, sorted by rev - gfnff (worst first)

| set | class | n | revgfnff | gfnff | rev - gfnff | mean abs reference |
|---|---|---:|---:|---:|---:|---:|
| PX13 | barriers | 13 | 360.69 | 143.04 | +217.65 | 33.4 |
| PArel | isomerisation | 20 | 40.72 | 22.55 | +18.16 | 4.6 |
| ISO34 | isomerisation | 34 | 35.22 | 21.31 | +13.91 | 14.6 |
| WCPT18 | barriers | 18 | 40.01 | 31.76 | +8.24 | 35.0 |
| BH76RC | reactions_closed_shell | 30 | 53.13 | 45.60 | +7.53 | 21.4 |
| C60ISO | isomerisation | 9 | 26.81 | 19.58 | +7.24 | 98.3 |
| HAL59 | nci | 59 | 7.61 | 4.01 | +3.60 | 4.6 |
| TAUT15 | isomerisation | 15 | 30.57 | 27.45 | +3.12 | 3.0 |
| W4-11 | reactions_open_shell | 140 | 69.80 | 67.73 | +2.06 | 306.9 |
| NBPRC | reactions_closed_shell | 12 | 38.73 | 36.69 | +2.04 | 27.7 |
| RSE43 | reactions_open_shell | 43 | 24.38 | 22.50 | +1.88 | 7.6 |
| ALK8 | reactions_closed_shell | 7 | 54.87 | 53.15 | +1.73 | 67.9 |
| CDIE20 | reactions_closed_shell | 20 | 6.65 | 5.42 | +1.24 | 4.1 |
| AHB21 | charged_nci | 21 | 11.08 | 10.32 | +0.76 | 22.5 |
| G21EA | reactions_open_shell | 25 | 587.74 | 587.04 | +0.70 | 33.6 |
| YBDE18 | reactions_closed_shell | 18 | 25.57 | 24.97 | +0.60 | 49.3 |
| BUT14DIOL | conformers | 64 | 1.41 | 1.15 | +0.26 | 2.8 |
| BHROT27 | barriers | 27 | 1.89 | 1.65 | +0.23 | 6.3 |
| ICONF | conformers | 17 | 3.06 | 2.85 | +0.21 | 3.3 |
| INV24 | barriers | 24 | 9.83 | 9.68 | +0.15 | 31.8 |
| PCONF21 | conformers | 18 | 1.80 | 1.65 | +0.15 | 1.6 |
| Amino20x4 | conformers | 80 | 1.71 | 1.59 | +0.12 | 2.4 |
| CARBHB12 | nci | 12 | 3.32 | 3.30 | +0.02 | 6.0 |
| ACONF | conformers | 9 | 0.13 | 0.11 | +0.02 | 1.1 |
| S66 | nci | 66 | 0.82 | 0.81 | +0.01 | 5.5 |
| RG18 | nci | 18 | 0.39 | 0.39 | +0.00 | 0.6 |
| S22 | nci | 22 | 1.01 | 1.01 | +0.00 | 7.3 |
| HEAVY28 | nci | 28 | 0.78 | 0.77 | +0.00 | 1.2 |
| ADIM6 | nci | 6 | 0.61 | 0.61 | +0.00 | 3.4 |
| PNICO23 | nci | 23 | 2.50 | 2.50 | -0.00 | 4.3 |
| MCONF | conformers | 51 | 0.57 | 0.59 | -0.01 | 5.0 |
| UPU23 | conformers | 23 | 2.81 | 2.95 | -0.15 | 5.7 |
| AL2X6 | reactions_closed_shell | 6 | 58.63 | 59.01 | -0.38 | 35.9 |
| IL16 | charged_nci | 16 | 71.24 | 71.62 | -0.38 | 109.0 |
| G21IP | reactions_open_shell | 36 | 511.84 | 512.22 | -0.39 | 257.6 |
| SCONF | conformers | 17 | 1.78 | 2.24 | -0.46 | 4.6 |
| IDISP | intramolecular_nci | 6 | 20.72 | 21.20 | -0.48 | 14.2 |
| BSR36 | reactions_closed_shell | 36 | 5.72 | 6.82 | -1.10 | 16.2 |
| ALKBDE10 | reactions_closed_shell | 10 | 32.88 | 35.74 | -2.86 | 100.7 |
| FH51 | reactions_closed_shell | 50 | 42.54 | 45.55 | -3.01 | 31.6 |
| HEAVYSB11 | reactions_closed_shell | 11 | 42.26 | 45.43 | -3.16 | 58.0 |
| G2RC | reactions_closed_shell | 25 | 56.59 | 60.19 | -3.61 | 51.3 |
| RC21 | reactions_open_shell | 21 | 34.78 | 39.19 | -4.41 | 35.7 |
| BH76 | barriers | 72 | 44.74 | 49.58 | -4.84 | 18.5 |
| ISOL24 | isomerisation | 24 | 55.12 | 60.18 | -5.06 | 21.9 |
| BHPERI | barriers | 26 | 28.42 | 35.42 | -7.00 | 20.9 |
| BHDIV10 | barriers | 10 | 30.54 | 39.89 | -9.34 | 45.3 |
| WATER27 | nci | 27 | 8.67 | 21.37 | -12.70 | 81.2 |
| PA26 | reactions_closed_shell | 26 | 1015.95 | 1034.57 | -18.62 | 189.1 |
| DC13 | reactions_closed_shell | 13 | 92.23 | 138.59 | -46.37 | 55.0 |
| CHB6 | charged_nci | 6 | 2.41 | 51.36 | -48.95 | 26.8 |
| MB16-43 | reactions_closed_shell | 42 | 327.78 | 388.34 | -60.56 | 463.3 |
| DARC | reactions_closed_shell | 14 | 70.95 | 132.37 | -61.43 | 32.5 |

## Reading

- 23 subsets are better with revgfnff, 25 worse, 5 equal (threshold 0.005). Worse by more than 1 kcal/mol: PX13 (13, 360.7 against 143.0), PArel (20, 40.7 against 22.6), ISO34 (34, 35.2 against 21.3), WCPT18 (18, 40.0 against 31.8), BH76RC (30, 53.1 against 45.6), C60ISO (9, 26.8 against 19.6), HAL59 (59, 7.61 against 4.01), TAUT15 (15, 30.6 against 27.5), W4-11, NBPRC, RSE43, ALK8, CDIE20.
- Better by more than 1 kcal/mol: DARC (14, 71.0 against 132.4), MB16-43 (42, 327.8 against 388.3), CHB6 (6, 2.41 against 51.4), DC13, PA26, WATER27 (27, 8.67 against 21.4), BHDIV10 (10, 30.5 against 39.9), BHPERI (26, 28.4 against 35.4), ISOL24, BH76 (72, 44.7 against 49.6), RC21, G2RC, HEAVYSB11, FH51, ALKBDE10, BSR36.
- **The barrier numbers of Sep 12, 2026 in the roadmap (BH76 59.4 against 56.4, BHDIV10 47.8 against 39.9) are out of date**: BH76, BHDIV10 and BHPERI are now better than gfnff; PX13 (251 -> 360.7 against 143) and WCPT18 (38.2 -> 40.0 against 31.8) are still worse, PX13 more than in September. Open-shell sets (G21EA, G21IP, W4-11, PA26) are dominated by the closed-shell treatment of both methods and carry no information about the difference.
- The pooled classes isomerisation (n = 102, 39.56 against 31.45) and barriers (n = 190, 52.43 against 39.99) were not on the goal list before this inventory; PArel, ISO34, C60ISO, TAUT15 and the proton-transfer sets PX13/WCPT18 are the carriers.

## Not covered / caveats

- One run per structure, no repeat; no spin; MOR41 and S30L-CI not re-measured here; the matrix values quoted earlier in the roadmap (NCI 7.76, charged NCI 38.9) use a different pooling, only the conformer (1.49) and charged-NCI (38.9) values of gfnff reproduce.
- Raw data: session scratchpad (`inv/cache.json`, not versioned).
