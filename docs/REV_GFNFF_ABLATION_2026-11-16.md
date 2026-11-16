# rev-gfnff ablation: which rule makes a set worse than GFN-FF (Nov 16, 2026)

AI-generated, machine-measured, not human-tested. Companion of [REV_GFNFF_INVENTORY_2026-11-16.md](REV_GFNFF_INVENTORY_2026-11-16.md). Same measurement as there (`release/curcuma` md5 862b3bbb, closed-shell evaluation, `-cache_topology false`, one run per structure, 18700 single points); every column is `-method revgfnff` with ONE rule switched back relative to the defaults, MAD in kcal/mol, n = reactions. Reading: a column that falls to the `gfnff` value names the rule responsible for the difference.

Switches (flat `-gfnff.<name>`): `wellgauss` = `rev_well_form gauss` (the delivered GFN-FF exponential bond well instead of the mg3 form), `wellv2` = `rev_well_table v2`, `noover` = `rev_over_coord false`, `noshare` = `rev_valence_share false`, `nobw` = `rev_bond_weight false`, `notw` = `rev_term_weights false`, `norepblend` = `rev_blend_repulsion false`, `nohnotsp` = `rev_h_not_sp false`, `nohbcoop` = `hb_coop_term off`, `nohbq` = `hb_qassist off`, `nocation` = `rev_cation_nonbonded false`, `legacyshare` = `rev_share_metal_pairs true`, `allsimple` = wellgauss + noover + noshare + nobw + notw + norepblend + nohbcoop + nohbq + nocation, `invref` = `inversion_role_rule reference` (the revgfnff preset sets `orbit`), `hnsp` = `rev_h_not_sp false`, `fref` = `frag_charge_model reference`.

## Round 1: one rule at a time

| set | n | def | wellgauss | wellv2 | noover | noshare | nobw | notw | norepblend | nohnotsp | nohbcoop | nohbq | nocation | legacyshare | allsimple | ref |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PArel | 20 | 40.72 | 36.87 | 40.32 | 37.09 | 48.74 | 40.72 | 40.72 | 41.00 | 33.91 | 40.30 | 40.70 | 40.72 | 40.72 | 43.19 | 22.55 |
| ISO34 | 34 | 35.22 | 21.29 | 33.57 | 35.22 | 35.22 | 35.22 | 35.22 | 35.22 | 35.22 | 35.22 | 35.22 | 35.22 | 35.22 | 21.29 | 21.31 |
| PX13 | 13 | 360.69 | 274.53 | 359.84 | 268.90 | 481.51 | 360.69 | 360.71 | 360.70 | 527.79 | 358.46 | 360.69 | 360.69 | 360.69 | 286.52 | 143.04 |
| WCPT18 | 18 | 40.01 | 30.70 | 35.19 | 36.61 | 66.29 | 40.01 | 40.01 | 41.94 | 55.03 | 39.97 | 40.01 | 40.01 | 40.01 | 50.47 | 31.76 |
| BH76RC | 30 | 53.13 | 45.66 | 50.25 | 53.09 | 53.13 | 53.13 | 53.13 | 53.17 | 53.13 | 53.13 | 53.13 | 53.13 | 53.13 | 45.65 | 45.60 |
| C60ISO | 9 | 26.81 | 19.97 | 26.81 | 26.81 | 26.81 | 26.81 | 26.81 | 26.81 | 26.81 | 26.81 | 26.81 | 26.81 | 26.81 | 19.97 | 19.58 |
| TAUT15 | 15 | 30.57 | 27.44 | 37.39 | 30.57 | 30.57 | 30.57 | 30.57 | 30.57 | 30.57 | 30.57 | 30.57 | 30.57 | 30.57 | 27.43 | 27.45 |
| HAL59 | 59 | 7.61 | 7.12 | 7.61 | 6.93 | 4.73 | 7.61 | 7.61 | 7.96 | 7.61 | 7.61 | 7.61 | 7.61 | 7.61 | 3.99 | 4.01 |
| BH76 | 72 | 44.74 | 40.00 | 43.64 | 44.30 | 80.30 | 44.74 | 44.74 | 46.84 | 69.80 | 44.74 | 45.08 | 44.74 | 44.74 | 73.98 | 49.58 |
| BHDIV10 | 10 | 30.54 | 37.91 | 29.59 | 22.91 | 53.23 | 30.54 | 30.54 | 30.50 | 44.36 | 30.54 | 30.54 | 30.54 | 30.54 | 55.07 | 39.89 |
| NBPRC | 12 | 38.73 | 38.47 | 38.73 | 40.40 | 45.44 | 38.73 | 38.73 | 38.73 | 33.62 | 38.73 | 38.73 | 38.73 | 38.73 | 46.86 | 36.69 |
| RSE43 | 43 | 24.38 | 22.47 | 24.34 | 24.38 | 24.38 | 24.38 | 24.38 | 24.38 | 24.38 | 24.38 | 24.38 | 24.38 | 24.38 | 22.47 | 22.50 |
| CDIE20 | 20 | 6.65 | 5.44 | 6.65 | 6.65 | 6.65 | 6.65 | 6.65 | 6.65 | 6.65 | 6.65 | 6.65 | 6.65 | 6.65 | 5.44 | 5.42 |
| ALK8 | 7 | 54.87 | 53.16 | 54.87 | 54.87 | 54.87 | 54.87 | 54.87 | 54.87 | 54.87 | 54.87 | 54.87 | 54.87 | 117.20 | 53.16 | 53.15 |
| ICONF | 17 | 3.06 | 3.13 | 3.08 | 3.06 | 3.06 | 3.06 | 3.06 | 3.06 | 3.06 | 3.06 | 3.06 | 3.06 | 3.06 | 3.13 | 2.85 |
| BUT14DIOL | 64 | 1.41 | 1.14 | 1.64 | 1.41 | 1.41 | 1.41 | 1.41 | 1.41 | 1.41 | 1.41 | 1.41 | 1.41 | 1.41 | 1.14 | 1.15 |
| PCONF21 | 18 | 1.80 | 1.65 | 2.03 | 1.80 | 1.80 | 1.80 | 1.80 | 1.80 | 1.80 | 1.80 | 1.80 | 1.80 | 1.80 | 1.65 | 1.65 |
| Amino20x4 | 80 | 1.71 | 1.59 | 1.71 | 1.71 | 1.71 | 1.71 | 1.71 | 1.71 | 1.71 | 1.71 | 1.71 | 1.71 | 1.71 | 1.59 | 1.59 |
| AHB21 | 21 | 11.08 | 9.06 | 10.97 | 13.30 | 25.95 | 11.08 | 11.08 | 11.46 | 8.08 | 11.08 | 14.40 | 11.08 | 11.08 | 23.67 | 10.32 |
| BHPERI | 26 | 28.42 | 30.34 | 28.42 | 28.94 | 34.60 | 28.42 | 28.42 | 30.92 | 31.96 | 28.42 | 28.42 | 28.42 | 28.42 | 38.72 | 35.42 |

## Round 2: from the all-simple control towards GFN-FF

| set | n | def | invref | allsimple | allsimple_invref | wellgauss_invref | allsimple_invref_hnsp | allsimple_invref_wv2 | allsimple_invref_fref | ref |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| PArel | 20 | 40.72 | 40.74 | 43.19 | 43.23 | 36.90 | 22.51 | 43.23 | 43.63 | 22.55 |
| PX13 | 13 | 360.69 | 360.69 | 286.52 | 286.52 | 274.53 | 134.91 | 286.52 | 286.52 | 143.04 |
| WCPT18 | 18 | 40.01 | 40.02 | 50.47 | 50.48 | 30.71 | 29.74 | 50.48 | 50.48 | 31.76 |
| NBPRC | 12 | 38.73 | 38.73 | 46.86 | 46.86 | 38.47 | 36.64 | 46.86 | 46.86 | 36.69 |
| HAL59 | 59 | 7.61 | 7.61 | 3.99 | 3.99 | 7.12 | 3.99 | 3.99 | 3.99 | 4.01 |
| BH76 | 72 | 44.74 | 44.73 | 73.98 | 73.98 | 40.00 | 48.14 | 73.98 | 82.22 | 49.58 |
| BHDIV10 | 10 | 30.54 | 30.54 | 55.07 | 55.08 | 37.91 | 40.42 | 55.08 | 55.08 | 39.89 |
| ISO34 | 34 | 35.22 | 35.24 | 21.29 | 21.30 | 21.30 | 21.30 | 21.30 | 21.30 | 21.31 |
| AHB21 | 21 | 11.08 | 11.08 | 23.67 | 23.67 | 9.06 | 10.23 | 23.67 | 23.67 | 10.32 |

## Reading (n as in the tables)

- **The mg3 bond-well form is the main cause of the isomerisation and conformer regressions.** `wellgauss` alone reproduces gfnff exactly on ISO34 (35.22 -> 21.29, gfnff 21.31), and moves BH76RC (53.13 -> 45.66, gfnff 45.60), C60ISO (26.81 -> 19.97, 19.58), TAUT15 (30.57 -> 27.44, 27.45), RSE43, CDIE20, BUT14DIOL (1.41 -> 1.14, 1.15), PCONF21 (1.80 -> 1.65, 1.65), Amino20x4 (1.71 -> 1.59, 1.59), ALK8 (54.87 -> 53.16, 53.15) to gfnff. The price: the same switch loses the gains on BH76 (44.74 -> 40.00 is better with `wellgauss`, but BHDIV10 30.54 -> 37.91 and BHPERI 28.42 -> 30.34 are worse), and the v3 H-O row only exists in the mg3 form (liquid water).
- **HAL59 (7.61 against 4.01) is the valence share:** `noshare` 4.73, `noover` 6.93, `wellgauss` 7.12, `allsimple` 3.99.
- **PX13, PArel, WCPT18, NBPRC, BH76 are mixed:** `allsimple` plus `invref` plus `rev_h_not_sp false` returns to gfnff (PArel 22.51 against 22.55, PX13 134.91 against 143.04, WCPT18 29.74 against 31.76, NBPRC 36.64 against 36.69, BH76 48.14 against 49.58, AHB21 10.23 against 10.32, HAL59 3.99, ISO34 21.30). In the default, `rev_h_not_sp` helps (BH76 44.74 against 69.80 without it, WCPT18 40.01 against 55.03, PX13 360.69 against 527.79) but PArel is better without it (40.72 -> 33.91); on BHDIV10 over-coordination hurts (`noover` 22.91 against the default 30.54) and the valence share helps (`noshare` 53.23); for AHB21 both help (`noover` 13.30, `noshare` 25.95 against 11.08).
- **Not the cause:** `rev_bond_weight`, `rev_term_weights` (identical to the default on these sets, saturated at equilibrium geometries), `hb_coop_term`, `hb_qassist`, `rev_cation_nonbonded` (no effect outside charged/metal sets; hb_qassist: AHB21 14.40 without), `inversion_role_rule` (no effect beyond 0.02, ICONF 3.06 against 2.85 is not explained by any switch here).
- Consequence for G0: the first work package is the mg3 well (keep the GFN-FF equilibrium curvature for all bond types except the fitted H-O row, so that ISO34, BH76RC, C60ISO, TAUT15, RSE43, CDIE20, BUT14DIOL, PCONF21, Amino20x4 and ALK8 return to gfnff without losing the long-range behaviour for reactivity); the second is the valence share for HAL59; the third the proton-transfer sets PX13/PArel/WCPT18 (rev_h_not_sp, over-coordination).

