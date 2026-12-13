# RWP-Q Q26: N-C well of CH3NH- in a water cluster against DLPNO-CCSD(T) (Dec 13, 2026)
AI-generated, machine-run only, not reviewed. Measurement only, no source change, no rebuild, no commit. Binary `release_m/curcuma`, md5 cce56f08ecf0556a408a1a846179e1ec before and after.
Scripts and small results in `test_cases/revgfnff_q26/` (`PREREG.md` written before any ORCA or model number; `q26_select.py`, `q26_orca.py`, `q26_models.py`, `q26_analyse.py` -> `q26_analyse.out`,
`q26_results.json`; `q26_ext.py`; post hoc `q26_posthoc.py` -> `q26_posthoc.out`; `cost_decision.txt`; `runs_*` not for commit).

## Answer (plain)
**On this reference the V1a stretch of the N-C bond is not shown to be a defect.** The registered rule gives "no defect shown": in the rigid scan of 6 hydrated clusters
(CH3NH- + 5 H2O, DLPNO-CCSD(T)/aug-cc-pVTZ, n = 6 clusters, one frame each), the rise E(1.70 A) - E(1.50 A) of V1a is 0.92 of the reference (median, range 0.62-1.14), outside the factor-1.5 band
in 1 of 6 clusters (below); B0 is 1.36 of the reference (0.97-1.75), outside in 1 of 6 (above). The rule needed V1a outside in >= 4 of 6 and B0 outside in <= 2; V1a is outside in 1.
The reference N-C well in water is softer than B0 makes it: minimum 1.440 A (median, range 1.401-1.471), classical 3/2 kT turning point 1.52 A (800 K) and 1.54 A (1000 K); V1a gives 1.525 / 1.540 A,
B0 1.486 / 1.500 A. At r = 1.70 A the reference curve lies 15.6 kcal/mol (65 kJ/mol, range 11.7-23.1) above its minimum, i.e. 4.9-9.7 times 3/2 kT at 800 K (2.4 kcal/mol); V1a 14.3, B0 22.8 kcal/mol.
So in a rigid hydrated cluster 1.7 A is a far-tail point for the reference as well, not a typical thermal length, and V1a sits at the reference, B0 stiffer than the reference.
**Limits that matter:** n = 6 clusters from one start structure; rigid scan (waters and the amide H do not relax, which stiffens every curve); the reference gas-phase result of Q15 (V1a 2.8 times too soft at 1.25 Re) is not
contradicted but not reproduced in this window either (post hoc below: gas-phase V1a/DLPNO = 0.60 for the same 1.50-1.70 A interval). The model rises are almost independent of the cluster (spread 1.3-1.5 kcal/mol),
the reference rises vary by 8.0 kcal/mol and correlate negatively with the models over the 6 clusters (Pearson r = -0.82 B0, -0.69 V1a, n = 6): the agreement is at the level of the median only.
The 1.7 A MD limit (V1a 20-23 % of runs over, B0 0 %) remains a model criterion; this study neither supports nor lifts it.

## Setup (as registered)
- Frames: Q24 arm A (B0) trajectories, t >= 1 ps, r(N-C) 1.38-1.50 A, intact molecules. Eligible frames 3373 (n_HN <= 1: 2516 in 60 runs; n_HN = 2: 790 in 60 runs; n_HN >= 3: 67 in 26 runs). Six frames, two per stratum
  (`default_rng(26)`, different runs): 
  | cluster | T (K) | seed | frame | n_HN | r0 (A) |
  |---|---|---|---|---|---|
  | 0 | 1000 | 105 | 117 | 1 | 1.413 |
  | 1 | 800 | 113 | 136 | 1 | 1.424 |
  | 2 | 800 | 104 | 190 | 2 | 1.431 |
  | 3 | 800 | 115 | 175 | 2 | 1.431 |
  | 4 | 800 | 127 | 123 | 3 | 1.431 |
  | 5 | 800 | 126 | 165 | 3 | 1.380 |
  Cluster = CH3NH- + the 5 nearest waters to N (21 atoms, charge -1); methyl group (C + 3 H) moved rigidly along N -> C, r = 1.40 ... 1.90 A in 0.05 A steps (11 points, 66 per level).
- Reference R1: ORCA 6.1.0 DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF, RHF, 1 core, `%maxcore 2800`, 8 jobs at a time. 72 points (66 + 6 at r = 1.35), all normal termination,
  0 SCF warnings, T1 max 0.0134 (no point above 0.03). Reference-curve smoothness (max |E - cubic fit| over 1.40-1.90 A): 0.17-0.18 kcal/mol per cluster.
- Cost rule: pilot (cluster 0, r = 1.60, alone on the machine) 2592 s = 0.72 core h; C = 66 x 0.72 = 47.5 core h <= 150, so R1 for all points (`cost_decision.txt`). Actual: 102.7 core h for 72 points, mean 86 min per job with 8 jobs at a time
  (the pilot was 2.4 times faster alone; the estimate was low by a factor ~2 but the total stayed under 150).
- R2 (information line): wB97X-V def2-TZVPD RIJCOSX AutoAux TightSCF, 78 points, 2.8 core h. Enters no rule.
- Models: arm A = B0 (Q7 react flags, b2 preset incl. skip_h), arm B = A + V1a (`rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P`); `-sp`, fresh topology, `Final Energy`. All 156 points have an energy;
  12 points per arm (r = 1.85, 1.90, 6 clusters) have 7 fragments (C-N split, the Q25 fresh-topology effect) and are left out of the metrics (none is used by M1-M4).

## M1 rise E(1.70) - E(1.50), kcal/mol (kJ/mol), n = 6 clusters, one curve per cell
| cluster | n_HN | DLPNO | B0 (A) | V1a (B) | A/ref | B/ref | B/A | R2 | R2/DLPNO |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 1 | 19.34 (80.9) | 18.82 (78.7) | 12.06 (50.4) | 0.97 | 0.62 | 0.64 | 21.13 | 1.09 |
| 1 | 1 | 15.07 (63.1) | 19.68 (82.4) | 13.04 (54.6) | 1.31 | 0.86 | 0.66 | 16.72 | 1.11 |
| 2 | 2 | 14.02 (58.7) | 19.93 (83.4) | 13.55 (56.7) | 1.42 | 0.97 | 0.68 | 15.54 | 1.11 |
| 3 | 2 | 13.66 (57.1) | 20.10 (84.1) | 13.59 (56.9) | 1.47 | 1.00 | 0.68 | 15.17 | 1.11 |
| 4 | 3 | 14.98 (62.7) | 19.21 (80.4) | 12.79 (53.5) | 1.28 | 0.85 | 0.67 | 16.57 | 1.11 |
| 5 | 3 | 11.37 (47.6) | 19.83 (83.0) | 12.91 (54.0) | 1.74 | 1.14 | 0.65 | 12.96 | 1.14 |
| median [range] | | 14.50 [11.37, 19.34] | 19.76 [18.82, 20.10] | 12.97 [12.06, 13.59] | 1.36 [0.97, 1.75] | 0.92 [0.62, 1.14] | 0.66 [0.64, 0.68] | 16.06 | 1.11 |

Outside the band 1/1.5-1.5: arm A 1 of 6 (cluster 5, above), arm B 1 of 6 (cluster 0, below). **Rule: no defect shown** (B outside 1/6 <= 3). Under R2 as primary the counts are the same (A 1/6, B 1/6; run before the R1 campaign was complete, information).
Information, same intervals: rise to 1.60 A, B/ref 0.84 [0.51, 1.13], A/ref 1.31 [0.85, 1.85]; rise to 1.80 A, B/ref 0.87 [0.63, 1.03], A/ref 1.29 [0.97, 1.55].

## M2-M4 information (n = 6)
- Curvature at 1.50 A (kcal/mol/A^2): DLPNO 521 [474, 564]; B0 448 (ratio 0.87 [0.81, 0.93]); V1a 356 (ratio 0.70 [0.67, 0.75]). The V1a curvature near 1.50 A is the part that stays soft; the M1 rise does not show it because the V1a minimum sits at larger r.
- Minimum position r_min (A): DLPNO 1.440 [1.401, 1.471]; B0 1.401 [1.396, 1.405]; V1a 1.424 [1.418, 1.433]. B0 minimum is 0.04 A short of the reference, V1a 0.016 A short.
- E(1.70) - E_min (kcal/mol): DLPNO 15.6 [11.7, 23.1]; B0 22.8 [21.7, 23.4]; V1a 14.3 [13.1, 15.2]; in units of 3/2 kT at 800 K: DLPNO 4.9-9.7, B0 9.1-9.8, V1a 5.5-6.4. 3/2 kT = 2.38 kcal/mol (9.98 kJ/mol) at 800 K, 2.98 kcal/mol (12.47 kJ/mol) at 1000 K.
- Turning point where E - E_min = 3/2 kT (A), 800 K / 1000 K: DLPNO 1.523 [1.475, 1.560] / 1.535 [1.486, 1.572]; B0 1.486 / 1.500; V1a 1.525 / 1.540.
  Orientation only: equipartition is the mean kinetic energy of the coordinate, not a bound, and the rigid scan has no relaxation.

## Post hoc (not registered, `q26_posthoc.out`, enters no rule)
- Gas-phase CH3NH-, Q15 rigid curve (n = 1 curve, 4-point cubic interpolation), same interval 1.50-1.70 A: DLPNO 13.12, GFN2 18.18, gfnff 18.06, B0 12.55, V1a 7.81 kcal/mol (V1a/DLPNO 0.60, B0/DLPNO 0.96).
  In the hydrated cluster the reference rise is 11 % larger than in the gas phase (14.5 vs 13.1), B0 rises by 57 % (12.6 -> 19.8) and V1a by 66 % (7.8 -> 13.0). The cluster agreement of V1a (0.92) therefore partly
  comes from a model response to the environment that the reference does not show; the geometries differ (r2SCAN-3c gas minimum against B0-MD frames with amide H and waters), so this is not a like-for-like comparison.
- Cluster dependence: reference rise by n_HN (mean of 2 clusters each) 17.2 (n_HN 1), 13.8 (2), 13.2 (3) kcal/mol; model spread max-min 1.28 (B0) and 1.53 (V1a) against 7.97 (DLPNO); Pearson r over 6 clusters with the reference -0.82 (B0), -0.69 (V1a).
- Rigid 1D Boltzmann probability P(r > 1.70 A) per curve (no relaxation, exponentially sensitive to the curve, ratio meaningful, absolute value not): model/reference median over 6 clusters, 800 K: B0 0.01, V1a 2.37; 1000 K: B0 0.02, V1a 2.00;
  per cluster V1a/ref 800 K: 553, 3.78, 0.95, 0.75, 3.96, 0.20 (cluster 0 has the stiffest reference curve). In this crude estimate the reference allows r > 1.7 A about as often as V1a (within a factor ~2-4 in 4 of 6 clusters) and roughly 100-200 times more often than B0 (median ratios).
  The absolute probabilities (1e-8 to 5e-4) are far below the 20-23 % of V1a MD runs over 1.7 A: the MD excursions come from relaxation and coupling the rigid 1D scan does not contain, for reference and models alike.

## Reading
- The question "is V1a stretching a defect against the reference" is answered "not shown" at the level of the M1 median. The stricter statements the data allow: B0 is too stiff against the reference in a rigid hydrated cluster (rise 1.36, minimum 0.04 A too short),
  V1a is close to it (0.92, minimum 0.016 A too short), and the V1a/B0 difference (factor 0.66, constant to 0.02 over the 6 clusters, as in Q25) is of the size of the B0 excess over the reference (1/1.36 = 0.73).
- This does not clear V1a: the Q15 gas-phase deficit (0.60 for the same interval) is real in the same code; the cluster agreement depends on a model environment effect the reference does not have, the models do not follow the cluster-to-cluster variation (negative correlation, n = 6), and the rigid scan neither contains the hydrogen-bond
  rearrangements (N...H-O plan changes, Q25) nor thermal relaxation.
- What would settle it with the reference: relaxed or constrained-relaxed N-C scans of the same clusters (waters relax, DLPNO or DFT), or reference MD-like sampling; not done. More clusters (n = 6 gives a coarse count rule) and clusters with 20-25 waters would address the truncated environment.

## Limits and caveats
- One system (CH3NH- + 5 of 25 H2O of one Q24 start structure), one frame per cluster, 6 clusters, one curve per cell; waters 6-25 of the MD box are deleted, so long-range polarisation of the box is absent in reference and model alike.
- The reference is a rigid-geometry single-reference DLPNO curve with TightPNO; T1 <= 0.0134 (no multireference warning), DLPNO error against canonical CCSD(T) not measured here; R2 DFT is 11 % above DLPNO in the rise (1.09-1.14, n = 6), so the choice of reference level moves the ratios by ~10 %, which would change no cluster count except possibly cluster 5 of arm A.
- Human production testing is pending; the decision on V1a stays with the operator.

## Late decisions
- The registered grid started at 1.40 A (added to the user plan). After the model and R2 data showed the B0 minimum on the grid edge (6 of 6 clusters), the points r = 1.30 and 1.35 A were added for the kinetic reading only (R2 both, models both, R1 only 1.35;
  R1 at 1.30 not run). They enter M3/M4, not M1/M2 and not the rule.
- The R2 line was looked at (including a preliminary rule evaluation with R2 as primary: same counts) while the R1 campaign was still running. R1 stays the primary level as registered; R2 and R1 give the same counts.
- The cost pilot ran alone; the 8-parallel runs were 2.4 times slower per job than the pilot, so the pilot estimate (47.5 core h) was low; actual 102.7 core h, still under the limit, no change of level.
- The smoothness check uses 1.40-1.90 A only; an earlier version of `q26_analyse.py` had a mask that did not apply (fixed before the final run). A preliminary analysis with 66 of 72 R1 points had the 1.35 A points missing; the final numbers above use all 72.
- Post hoc items are labelled and enter no rule. No criterion was changed and no point was discarded except the 12 split-topology points per arm (none is used by M1-M4).
