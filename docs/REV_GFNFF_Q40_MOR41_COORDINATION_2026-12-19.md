# RWP-Q Q40: does the MOR41 error of revgfnff b2 depend on the change of metal coordination? Dec 19, 2026

AI-generated evaluation, machine-run, no human review. No source change, no ORCA, no new single point (Q37 energies of
`test_cases/revgfnff_q37/energies_{A,B}.json`, A gfnff, B b2, binary copy md5 477e49a0). Pre-registration:
`test_cases/revgfnff_q40/PREREG.md` (written before any coordination number was computed). Script and tables:
`test_cases/revgfnff_q40/` (`analyze_q40.py`, `results_q40.md`, `q40_rows.json`, `analyze.log`). Errors are calc - ref in kcal/mol
(multiply by 4.184 for kJ/mol); n = reactions (MOR41, n = 41).

## Answer in plain words
No. The MOR41 error of b2 does not depend measurably on how many neighbours the metal gains or loses in the reaction.
Whole set (n = 41): Spearman rho = +0.21 (95 % interval -0.10 to +0.48, permutation p = 0.20) between the b2 error and the change of
the metal coordination number. By the rule registered beforehand (|rho| < 0.3 or p >= 0.05) this is "lever dead". The regression slope is
+4.6 kcal/mol (19 kJ/mol) per coordination step with the interval -2.7 to +11.9 (n = 41), and the coordination change explains
2.4 % of the scatter (MAD 38.7 -> 37.8 in-sample, 39.5 leave-one-out). The error is a common offset (median +46.9 kcal/mol, n = 41)
plus scatter that this variable does not describe. Size is not the explanation either (heavy atoms, rho = -0.07, p = 0.65, n = 41).

## Method
Coordination number of a metal atom = number of atoms j with d_ij < 1.3 (r_i + r_j), Cordero 2008 covalent radii, geometry from `mol.xyz`
of each MOR41 structure (no GFN-FF topology was used, so this is not the curcuma bond list). Metal = element list of
`analyze_q37.py`; metal-metal neighbours count in CN. dCN_M = sum over all metal atoms of products minus reactants, weighted by the
reaction coefficients. dN(M-L) = same for metal-nonmetal pairs inside the cutoff. Period from the metal element (3d, 4d, 5d).
Permutation test 20000, seed 1, two-sided; bootstrap 95 % interval 20000 resamples, seed 1, reactions as units.
dCN_M values (n reactions): -3: 2, -2: 6, -1: 2, 0: 10, +1: 6, +2: 13, +4: 2. Periods: 3d n = 9, 4d n = 21, 5d n = 10, reaction 40
(Al + Ti) n = 1.
dN(M-L) equals dCN_M in all but 2 of 41 reactions (rho values nearly identical), so the two predictors are not independent evidence.

## Results (rho, permutation p, n)
| target | predictor | all (41) | 3d (9) | 4d (21) | 5d (10) |
|---|---|---:|---:|---:|---:|
| b2 error | dCN_M | +0.208, p 0.197 | -0.199, p 0.61 | +0.236, p 0.30 | +0.818, p 0.0095 |
| b2 error | dN(M-L) | +0.197, p 0.224 | -0.199, p 0.61 | +0.228, p 0.32 | +0.818, p 0.0095 |
| gfnff error | dCN_M | +0.231, p 0.152 | -0.191, p 0.62 | +0.358, p 0.11 | +0.631, p 0.057 |
| b2 - gfnff | dCN_M | -0.154, p 0.336 | +0.113, p 0.78 | -0.392, p 0.078 | +0.257, p 0.48 |
| b2 error | heavy atoms | -0.073, p 0.65 | -0.417, p 0.27 | -0.353, p 0.12 | -0.177, p 0.62 |
| gfnff error | heavy atoms | -0.115, p 0.47 | -0.306, p 0.42 | -0.445, p 0.047 | +0.018, p 0.97 |

Bootstrap intervals (95 %) for the whole set: b2 vs dCN_M [-0.10, +0.48]; gfnff vs dCN_M [-0.06, +0.49]; b2 - gfnff vs dCN_M [-0.43, +0.17]
(n = 41 each); the per-period intervals are wide (3d [-0.90, +0.69], n = 9; 4d [-0.26, +0.61], n = 21; 5d [+0.53, +0.90], n = 10).
Cutoff factor (b2 error vs dCN_M, n = 41): 1.2 rho +0.216 (p 0.178), 1.3 +0.208 (p 0.197), 1.4 +0.280 (p 0.075); registered is 1.3, the others do not change the verdict.

Regression error ~ dCN_M, slope in kcal/mol per coordination step (bootstrap 95 % interval), n = 41:
b2 +4.63 [-2.71, +11.94], intercept +44.3, R2 0.026; gfnff +4.76 [-4.44, +12.78], R2 0.021; b2 - gfnff -0.13 [-3.98, +4.81], R2 0.000.
Residual MAD after regression (b2): 37.8 in-sample, 39.5 leave-one-out, against 38.7 after median subtraction alone; explained fraction 2.4 % in-sample,
negative leave-one-out. For gfnff 42.5 -> 41.4 (2.6 %).

Verdict by the registered rule (all six pairings b2/gfnff/difference x dCN_M/dN(M-L), n = 41): "lever dead" (|rho| < 0.3 and p >= 0.05 in every case).

## What does not fit a coordination story
Median b2 error by dCN_M class (n reactions; kcal/mol): -3 +62.6 (2), -2 +39.7 (6), -1 +67.1 (2), 0 +34.6 (10), +1 +7.9 (6), +2 +71.4 (13), +4 +88.9 (2).
The dependence is not monotone: the +1 class is the best bound, and the 10 reactions with unchanged coordination range from -92 to +110 (e.g. #33-#36 Ru, dCN_M = 0, errors
+73 to +110). Unchanged coordination with a large error means the offset also arises where no metal-ligand bond is formed or broken in the count.

## The one subgroup that looks different (not a result)
In the 5d group (n = 10, Ir 6, W 1, three further) rho = +0.82 (p = 0.0095), which would meet the rho/p part of the support rule taken alone. It does not enter the
decision: the registered rule needs the whole set to pass and the sign to be consistent in every period with n >= 8, and 3d (n = 9) has the opposite sign (-0.20, interval
-0.90 to +0.69). With n = 10 the 5d value has ties (dCN_M takes three values: -2 in 3, 0 in 1, +2 in 6), so it is a two-group comparison between Ir oxidative additions (dCN +2, errors +59 to +122) and
the -2 reactions (+38 to +50); it is a hypothesis for a larger 5d set, not evidence.

## Late decisions
- Reaction 40 holds Al and Ti; the period was taken from the alphabetically first metal (Al, "main"), so it falls in no period group (n = 1, no statement). Assigning it to 3d would give n = 10 there; not done, the verdict uses the whole set and is unchanged in sign.
- No GFN-FF topology (topo.json) was used for the coordination number; reason: the mol.topo.json files next to the MOR41 structures are cache files of unknown provenance (stale-topology trap in CLAUDE.md).
- Leave-one-out residual MAD and the cutoff-factor check were part of the pre-registration; nothing was added after the first run.

## Not tested
Geometries are the MOR41 (gas-phase) structures, not b2-relaxed ones; no oxidation state or spin; bridging and agostic ligands are counted by distance only (a hapto ligand
counts each close carbon); coordination as a continuous quantity (e.g. bond-order weighted) was not tried; the target is one error per reaction, so per-bond contributions
(Q39 term split showed the Bond term carries the error, n = 12) are not separated by coordination; no independent transition-metal set.
