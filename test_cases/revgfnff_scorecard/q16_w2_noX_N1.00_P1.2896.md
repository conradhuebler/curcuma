# revgfnff scorecard: q16_w2_noX_N1.00_P1.2896 vs b2

Variant: `/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q16/runs_md/curcuma_new` (md5 dd006aa9) flags `-method revgfnff -gfnff.rev_anion_hyb_protonated true -gfnff.rev_anion_hyb_elements N,P -gfnff.rev_anion_bond_factor N:1.00,P:1.2896`  
Base: `/tmp/curcuma_frozen_f113` (md5 a8c2bedf) flags `-method revgfnff`  
Generated 2026-12-12 08:54 by scripts/revgfnff_scorecard.py. Verdicts are a display only, no decision. kcal/mol, kJ/mol in brackets. = identical, G green, Y yellow, R red.

| axis | quantity | base | variant | change | verdict |
|---|---|---|---|---|---|
| a PA anions (n = 35, LOO 31) | LOO-MAD, element constant | 28.46 (119.1) | 26.96 (112.8) | ratio 0.947; 6 species changed | Y |
| | sd ratio (C,N,O,P,S) | 1.80 | 1.85 | +0.05 | info |
| | N series model / DLPNO, gap | +121.4 / +6.6, 114.7 | +84.4 / +6.6, 77.8 | -37.0 | shrinks |
| | O series model / DLPNO, gap | +48.4 / +5.8, 42.6 | +48.4 / +5.8, 42.6 | +0.0 | same |
| a PA cations (n = 29, LOO 29) | LOO-MAD, element constant | 24.58 (102.9) | 24.58 (102.9) | ratio 1.000; 0 species changed | = |
| | sd ratio (C,N,O,P,S) | 2.41 | 2.41 | +0.00 | info |
| a hold-out 1 (F1.15), n = 14 | MAD of err - c_Z | 32.71 (136.8) | 29.64 (124.0) | ratio 0.906 [0.68, 1.01]; 4 changed | Y |
| | sd ratio | 1.49 | 1.46 | -0.03 | info |
| a hold-out 2 (F1.17), n = 20 | MAD of err - c_Z | 23.57 (98.6) | 17.45 (73.0) | ratio 0.740 [0.54, 0.94]; 13 changed | Y |
| | sd ratio | 2.92 | 2.86 | -0.06 | info |
| d react NVE | | | | skipped (no --with-md) | - |
| f bitwise Q5 (n = 562) | md5 energy+gradient equal | neutral 390 | equal 390 | cations 92/92, anions 78/80 equal | G |

Overall (display): PA anions Y, PA cations =, hold-out 1 Y, hold-out 2 Y, bitwise neutral G

Notes:
- base PA err vs f14 err_b2 (energies rounded to 8 decimals): max |dev| 8.9e-08 kcal/mol (0 expected only when the base is the frozen b2)
- h1: base err vs registered evaluation (rounded 8 decimals) max |dev| 7.0e-08 kcal/mol
- h2: base err vs registered evaluation (rounded 8 decimals) max |dev| 6.7e-08 kcal/mol
