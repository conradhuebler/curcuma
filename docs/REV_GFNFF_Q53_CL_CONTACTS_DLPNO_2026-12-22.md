# Q53: Cl contacts of CHCl3 and chlorides against DLPNO-CCSD(T)/aug-cc-pVTZ (Dec 22, 2026)

AI-generated (Claude), machine-run, not human-reviewed. Pre-registration: `test_cases/revgfnff_q53/PREREG.md` (written before any energy or optimisation; criteria unchanged).
Scripts, results: `test_cases/revgfnff_q53/` (`q53_build.py`, `q53_orca.py`, `q53_models.py`, `q53_analyse.py` -> `q53_analyse.out`, `q53_post.py` -> `q53_post.out`, `q53_ref_T.json`, `q53_models.json`).

## Answer

- The hybrid-branch finding (b), "repulsion at C-H...Cl / O-H...Cl 1.9 to 2.0 A is too weak in GFN-FF", holds against DLPNO: at 2.0 A gfnff lies 5.2 to 8.3 kcal/mol (22 to 35 kJ/mol) below DLPNO in 4 of 4 Cl...H systems (n = 4). M3 confirmed. It is a model error of GFN-FF, not an artefact of GFN2.
- GFN2 is not an exact reference there either: at 2.0 A it is 1.3 to 2.4 kcal/mol too attractive (n = 4), so GFN2 understates the GFN-FF deficit; the branch's "6 to 9 kcal/mol" gap to GFN2 is smaller against DLPNO and the true deficit of gfnff is 5.2 to 8.3 (the same order).
- Finding (a), "O-H...Cl well too deep in gfnff/revgfnff by about 2 kcal/mol": not confirmed by the pre-registered rule (M2). Per system gfnff and b2 are 1.5 to 1.6 kcal/mol deeper than DLPNO at the grid minimum in 2 of 3 systems (CHCl3, CH3Cl) and 1.3 kcal/mol shallower in CH2Cl2 (n = 3); the mean is -0.6 kcal/mol, short of the 1.0 threshold. GFN2 is within 0.4 kcal/mol (mean, n = 3), so the second half of the rule holds.
- `hb_basicity_scale Cl` (emulated, HB term of the Cl-acceptor triples only): formally helps by the pre-registered rule, but the gain is small: the 2.0 A error falls only from 6.2 to 5.9 (f = 0.5) or 5.8 (f = 0.3) kcal/mol mean |e| (n = 3), because the error there is the repulsion, not the HB term. Well depth error: mean |e| 1.46 to 1.12 (f = 0.5) or 1.02 (f = 0.3) (grid minimum, gfnff, n = 3), one system (CH2Cl2) gets worse.

## Setup (as registered, plus the late decisions below)

n = 7 complexes, 10 geometries each (9-point rigid scan of H...acceptor 1.6 to 3.2 A in 0.2 A steps, plus the r2SCAN-3c optimum geometry), 70 geometries, 210 counterpoise jobs, ORCA 6.1.0
DLPNO-CCSD(T) aug-cc-pVTZ TightPNO RIJCOSX, all 210 exit code 0, max T1 0.010 (n = 210), all systems closed shell. Models: `release_m/curcuma` copy, md5 b7e831264bca42be8f73596ca0e79eeb (as required), E_int = E(AB) - E(A) - E(B) without CP.
Duplicate geometries (optimum = scan point 2.6 A, n = 3) reproduce DLPNO E_int to 0.0000 kcal/mol; water dimer optimum 2.003 A against scan point 2.0 A: 0.0007 kcal/mol.

## Late decisions (not in the PREREG, named openly)

1. Free r2SCAN-3c optima of CHCl3...OH2 (C-H...O, H...Cl 3.23 A), CH2Cl2...OH2 (H...Cl 3.05 A) and CHCl3...CHCl3 (H...Cl 3.07 A) failed the registered test "H...acceptor < 3.0 A". Instead of a second start (which would collapse to the same basin) the base geometry of these three systems is a constrained r2SCAN-3c optimum with H...Cl frozen at 2.6 A (`q53_orca.py optc`). CH3Cl...OH2 (2.90 A) is a free optimum; so are NH3, HCl, H2O systems. Hence the "optimum geometry" point of M1 (a) is not a minimum for three of seven systems.
2. Two free optimisations hit the 50-cycle limit and were continued (`optcont`); superseded by decision 1 for those systems.
3. The scan atom pair was re-chosen after optimisation as the nearest H of the donor fragment to the acceptor element (the first assignment pointed at the wrong water hydrogen).
4. Cost: registered estimate 17 core-h; measured sum of wall times 26.6 core-h (n = 210 jobs, four jobs at once, other load on the machine). Above the 25 limit, but only discovered after the run; no fallback to aug-cc-pVDZ was made.
5. Post hoc, not part of the rules: `q53_post.py` recomputes the well depth as the grid minimum (no spline), see M2.

## Results (kcal/mol; 1 kcal/mol = 4.184 kJ/mol; full tables in `q53_analyse.out`)

M1, mean +- sd of the error e = model - DLPNO over all 7 systems (n = 7):

| point | gfnff | b2 | gfn2 |
|---|---|---|---|
| optimum geometry | -0.25 +- 1.54 | -0.25 +- 1.54 | -0.26 +- 0.60 |
| 2.0 A | -3.47 +- 3.80 | -3.46 +- 3.78 | -1.46 +- 0.81 |
| 1.8 A | -7.02 +- 6.98 | -4.70 +- 4.90 | -2.64 +- 1.22 |
| well depth (spline, registered) | -2.26 +- 3.79 | -0.39 +- 1.67 | -0.38 +- 0.71 |

M2 (O-H...Cl, n = 3: CHCl3, CH3Cl, CH2Cl2), well depth difference to DLPNO:

| model | registered (spline) | post hoc (grid minimum) |
|---|---|---|
| gfnff | -4.33, -6.46, +1.12; mean -3.22 | -1.58, -1.45, +1.33; mean -0.57 |
| b2 | -1.60, -1.50, +1.39; mean -0.57 | -1.58, -1.38, +1.33; mean -0.54 |
| gfn2 | +0.41, -0.19, +0.60; mean |.| 0.40 | +0.41, -0.19, +0.54; mean |.| 0.38 |

DLPNO depths: -1.56, -1.13, -3.53 (spline). Not confirmed either way. The registered gfnff spline value is an artefact: the gfnff curve is +67 to +101 kcal/mol at 1.6 A, the natural cubic spline overshoots between 1.6 and 1.8 A and puts the minimum at 1.88 A with -5.9 to -7.8 kcal/mol, whereas the lowest grid value is -2.1 to -3.1 at 2.4 A (chcl3_oh2, ch3cl_oh2, chcl3_chcl3: gfnff spline minima 1.88 A, -5.88, -7.59, -7.82). The b2 spline is less affected (+28 to +63 at 1.6 A). The rule outcome is the same with the artefact removed; only the gfnff mean changes (-3.22 -> -0.57).
Control: the branch value "-3.05 against -0.99 at 2.5 A" corresponds here to gfnff/b2 -3.10 against GFN2 -1.14 at 2.6 A in CHCl3...OH2, DLPNO -1.49: gfnff 1.6 kcal/mol too deep, GFN2 +0.34 (n = 1 curve, as in the branch, but now with a correlated reference). Direction confirmed for CHCl3 and CH3Cl, reversed for CH2Cl2, where gfnff is too shallow by 1.1 to 1.3 and GFN2 is close.

M3 (2.0 A, e <= -3.0 for gfnff in at least 3 of 4): gfnff e = -5.16 (CHCl3...OH2), -8.27 (CH3Cl...OH2), -5.32 (CH2Cl2...OH2), -6.50 (CHCl3...CHCl3): 4 of 4, confirmed. b2 -5.19, -8.17, -5.35, -6.48: 4 of 4. 1.8 A (check): gfnff -10.1 to -14.6, b2 -6.0 to -10.6, n = 4. GFN2 e at 2.0 A: -1.31, -2.36, -2.29, -2.06 (within 3 of DLPNO in 4 of 4). DLPNO E_int at 2.0 A: +3.38, +6.68, +6.34, +4.13.
Controls: CHCl3...NH3 (C-H...N) gfnff is 2.1 to 2.3 too shallow at the minimum (e +2.3 at 2.15 A, GFN2 -0.3), HCl...OH2 gfnff within 0.4 (n = 1 each), water dimer gfnff -0.8 at 2.0 A, so the compact-contact defect is specific to Cl...H contacts.

M4 (emulated `hb_basicity_scale "Cl:f"`, n = 3 O-H...Cl systems, E_HB,int is the only HB source: monomer E_HB = 0.000 in all 14 monomers, CH3Cl...OH2 E_HB,int only -0.26 so its depth hardly moves):

| model, f | depth mean |e| before -> after (spline) | grid-minimum mean |e| | opt geometry mean |e| | 2.0 A mean |e| |
|---|---|---|---|---|
| gfnff 0.5 | 3.97 -> 3.74 | 1.46 -> 1.12 | 1.30 -> 0.95 | 6.25 -> 5.91 |
| gfnff 0.3 | 3.97 -> 3.65 | 1.46 -> 1.02 | 1.30 -> 0.81 | 6.25 -> 5.77 |
| b2 0.5 | 1.50 -> 1.16 | 1.43 -> 1.09 | 1.30 -> 0.95 | 6.24 -> 5.90 |
| b2 0.3 | 1.50 -> 1.05 | 1.43 -> 0.99 | 1.30 -> 0.81 | 6.24 -> 5.76 |

Registered rule (depth mean |e| falls for gfnff and b2, 2.0 A mean |e| not worse by more than 1.0): met for both f. For gfnff the spline depth drop is dominated by the artefact, the grid values are the meaningful ones. CH2Cl2 worsens (+1.12 -> +1.21 at f = 0.5, grid +1.33 -> +1.57), CHCl3 improves most (-1.58 -> -0.41), CH3Cl is unchanged within 0.1. Not tested: effects of the real branch option other than scaling E_HB, any other Cl-acceptor triple outside these three systems, charged and condensed phase.

## Check of the Fable review statements (docs/REV_GFNFF_FABLE_SYNTHESIS_SOLVENT_CHARGE_2026-12-22.md), against this evaluation

- gfnff 5.2 to 8.3 kcal/mol below DLPNO at 2.0 A (n = 4), M3 fulfilled: agrees exactly (5.16, 5.32, 6.50, 8.27).
- GFN2 1.3 to 2.4 too attractive at 2.0 A: agrees (1.31 to 2.36).
- gfnff well depth in M2 a spline artefact: agrees (see M2); M2 stays not confirmed with grid minima (mean -0.57, n = 3).
- A single Cl factor misses its second criterion: not reproduced under the registered second criterion (2.0 A error must not worsen by more than 1.0; it improves by 0.3 to 0.5). It agrees in substance if the second criterion means "closes the 2.0 A deficit": mean |e| stays 5.8 to 5.9 kcal/mol, and CH2Cl2 worsens. The wording of Fable's second criterion was not available to me here, so this item is not verified further.

## Not tested, limits

7 small gas-phase complexes, rigid scans on one geometry family per system, one reference level (DLPNO-CCSD(T)/aug-cc-pVTZ with TightPNO, no CBS extrapolation, no comparison with canonical CCSD(T)), one orientation (near-linear) per system, no angular scans, no solute or solvent environment, three of seven base geometries constrained (2.6 A). Model energies are rigid single points without CP (the model has no basis set). Emulation of M4 is an energy subtraction, not a run of the branch. Human production testing pending.
