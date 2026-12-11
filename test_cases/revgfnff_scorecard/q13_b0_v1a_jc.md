# revgfnff scorecard: q13_b0_v1a_jc vs b2

Variant: `/tmp/claude-1000/-home-conrad-src-curcuma-branches-revgfnff-curcuma/87c47f20-2a53-462d-8459-0a4904dd0de7/scratchpad/curcuma_q13` (md5 0e7037ef) flags `-method revgfnff -gfnff.react_contact_window_pair true -gfnff.react_contact_window_pair_skip F-H -gfnff.react_corner_consistent true -gfnff.react_undo_energy_consistent true -gfnff.rev_anion_hyb_protonated true -gfnff.rev_anion_hyb_elements N,P -gfnff.react_frag_variant_jump_current true`  
Base: `/tmp/curcuma_frozen_f113` (md5 a8c2bedf) flags `-method revgfnff`  
Generated 2026-12-11 22:46 by scripts/revgfnff_scorecard.py. Verdicts are a display only, no decision. kcal/mol, kJ/mol in brackets. = identical, G green, Y yellow, R red.

| axis | quantity | base | variant | change | verdict |
|---|---|---|---|---|---|
| a PA anions (n = 35, LOO 31) | LOO-MAD, element constant | 28.46 (119.1) | 27.01 (113.0) | ratio 0.949; 6 species changed | Y |
| | sd ratio (C,N,O,P,S) | 1.80 | 1.87 | +0.06 | info |
| | N series model / DLPNO, gap | +121.4 / +6.6, 114.7 | +84.4 / +6.6, 77.8 | -37.0 | shrinks |
| | O series model / DLPNO, gap | +48.4 / +5.8, 42.6 | +48.4 / +5.8, 42.6 | +0.0 | same |
| a PA cations (n = 29, LOO 29) | LOO-MAD, element constant | 24.58 (102.9) | 24.58 (102.9) | ratio 1.000; 0 species changed | = |
| | sd ratio (C,N,O,P,S) | 2.41 | 2.41 | +0.00 | info |
| a hold-out 1 (F1.15), n = 14 | MAD of err - c_Z | 32.71 (136.8) | 29.03 (121.5) | ratio 0.888 [0.66, 0.99]; 4 changed | Y |
| | sd ratio | 1.49 | 1.46 | -0.03 | info |
| a hold-out 2 (F1.17), n = 20 | MAD of err - c_Z | 23.57 (98.6) | 16.76 (70.1) | ratio 0.711 [0.51, 0.90]; 13 changed | Y |
| | sd ratio | 2.92 | 2.87 | -0.06 | info |
| b AHB21 (n = 21) | MAD; rule A/B | 8.751 | 8.751 | +0.000 (+0.00); 0 changed; A ok (gfnff 10.32), B ok | = |
| b CHB6 (n = 6) | MAD; rule A/B | 2.406 | 2.406 | +0.000 (+0.00); 0 changed; A ok (gfnff 51.36), B ok | = |
| b IL16 (n = 16) | MAD; rule A/B | 71.072 | 71.072 | +0.000 (+0.00); 0 changed; A ok (gfnff 71.62), B ok | = |
| b PA26 (n = 26) | MAD; rule A/B | 1009.283 | 1009.283 | +0.000 (+0.00); 0 changed; A ok (gfnff 1034.57), B ok | = |
| b PArel (n = 20) | MAD; rule A/B | 31.009 | 31.009 | +0.000 (+0.00); 0 changed; A viol. (gfnff 22.55), B ok | = |
| b BH76 (n = 76) | MAD; rule A/B | 27.294 | 27.294 | +0.000 (+0.00); 0 changed; A ok (gfnff 48.50), B ok | = |
| b W4-11 (n = 140) | MAD; rule A/B | 46.860 | 46.860 | +0.000 (+0.00); 0 changed; A ok (gfnff 67.73), B ok | = |
| b S66 (n = 66) | MAD; rule A/B | 0.825 | 0.825 | +0.000 (+0.00); 0 changed; A ok (gfnff 0.83), B ok | = |
| b PCONF21 (n = 18) | MAD; rule A/B | 1.687 | 1.687 | +0.000 (+0.00); 0 changed; A ok (gfnff 1.65), B ok | = |
| b SCONF (n = 17) | MAD; rule A/B | 1.945 | 1.945 | +0.000 (+0.00); 0 changed; A ok (gfnff 2.24), B ok | = |
| b info PX13 (n = 13) | MAD; rule A/B | 102.496 | 102.496 | +0.000 (+0.00); 0 changed; A ok (gfnff 143.04), B ok | - |
| b info WCPT18 (n = 18) | MAD; rule A/B | 24.878 | 24.878 | +0.000 (+0.00); 0 changed; A ok (gfnff 31.76), B ok | - |
| b info G21EA (n = 25) | MAD; rule A/B | 590.464 | 589.500 | -0.964 (-4.04); 2 changed; A viol. (gfnff 587.04), B ok | - |
| b info G21IP (n = 36) | MAD; rule A/B | 712.613 | 712.613 | +0.000 (+0.00); 0 changed; A ok (gfnff 717.56), B ok | - |
| c PT scans carried fwd (7 systems) | largest step / median rms | 24.16 / 13.26 | 24.16 / 13.09 | +0.00 (+0.0) | R |
| c PT scans carried bwd (7 systems) | largest step / median rms | 28.11 / 6.16 | 28.11 / 5.97 | +0.00 (+0.0) | G |
| d react NVE (n = 6) | median drift kcal/mol/ps | -6.33 | -1.13 | +5.20 | G |
| | median undo events (sum) | 265.0 (1893) | 153.0 (966) | ratio 0.58 | info |
| e sugar (train 174 / test 171) | Spearman train / test | 0.686 / 0.414 | 0.686 / 0.414 | +0.000 | = |
| | MAD train / test | 2.077 / 2.224 | 2.077 / 2.224 | | info |
| f bitwise Q5 (n = 562) | md5 energy+gradient equal | neutral 390 | equal 390 | cations 92/92, anions 78/80 equal | G |
| g time per -sp (n = 1388) | median s / sum s | 0.015 / 21 | 0.016 / 22 | ratio of sums 1.037 | info |

Overall (display): PA anions Y, PA cations =, hold-out 1 Y, hold-out 2 Y, sentinels =, PT fwd R, PT bwd G, react NVE G, sugar =, bitwise neutral G

Notes:
- base PA err vs f14 err_b2 (energies rounded to 8 decimals): max |dev| 8.9e-08 kcal/mol (0 expected only when the base is the frozen b2)
- h1: base err vs registered evaluation (rounded 8 decimals) max |dev| 7.0e-08 kcal/mol
- h2: base err vs registered evaluation (rounded 8 decimals) max |dev| 6.7e-08 kcal/mol
- time: cached single points keep the wall time of the run that produced them (other load at that time included)
