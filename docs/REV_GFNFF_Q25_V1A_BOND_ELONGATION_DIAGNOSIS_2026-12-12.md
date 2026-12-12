# RWP-Q Q25: where the longer N-C bond of V1a in react MD comes from (Dec 12, 2026)
AI-generated, machine-run only, not reviewed. Measurement only, no source change, no rebuild. Binary `release_m/curcuma`, md5 cce56f08ecf0556a408a1a846179e1ec
before and after. Scripts and small results in `test_cases/revgfnff_q25/` (`PREREG.md` written before any measurement, `q25_scan.py`, `q25_md.py`,
`q25_analyse.py` -> `q25_analyse.out`, `q25_results.json`, `q25_scan.json`; post hoc `q25_posthoc_min.py` -> `q25_posthoc_min.out`; `runs_*` not for commit).

## Answer (plain)
**The longer N-C bond comes from the bond term alone.** V1a gives the anionic N-C bond a lower bond strength, which makes the well both shallower and less curved. At the
pre-registered point r = 1.70 A, the bond term carries 100% of the A-B difference in the rise (n = 10 frames, range 6.46-6.86 kcal/mol). Coulomb, angle, torsion,
dispersion, repulsion and the hydrogen-bond terms carry almost nothing. With `rev_anion_hyb_bond_keep` (B'), which hands the bond term the pre-rule hybridisation,
the MD bond length returns to the B0 level: the paired r max difference to A is -0.009 / -0.002 A (n = 10 per temperature), against +0.105 / +0.102 A for V1a.
The roughly 600 N...H-O plan changes per run vanish as well (0 and 4 in 10 runs). By the registered rules H1 is supported and H2 is not.
**Can it be repaired?** Not with the existing switches without giving up what V1a is for. The proton-affinity gain of V1a runs almost entirely through the same bond
term (Q15): B' keeps the bond and loses the gain (hold-out 3 ratio 0.961 instead of 0.702), and the factor `rev_anion_bond_factor` (Q16) only interpolates between
the two. A repair would need a bond term for the fired site whose depth and curvature can be set apart. That would be a code change; it is not built and not tested.
Whether the longer bond is a defect at all is also open. Against DLPNO gas-phase curves, V1a + skip_h puts the CH3NH- rise at 0.94 of the reference at 1.25 Re
(Q16/Q17, n = 1 species). No reference for r(N-C) in water exists here, and the 1.7 A limit of M2 is a model criterion, not a reference.

## Setup (as registered, PREREG.md)
- Arms: A = B0 (`react_contact_window_pair` true, `_skip` F-H, `react_corner_consistent` true, `react_undo_energy_consistent` true) with preset b2 (includes skip_h);
  B = A + V1a (`rev_anion_hyb_protonated` true, `rev_anion_hyb_elements` N,P); B' = B + `rev_anion_hyb_bond_keep` true. Q7 react flags, charge -1, 1 thread.
- (a) 10 frames of arm-A Q24 trajectories (t >= 1 ps, r(N-C) in [1.55, 1.65] A, closest to 1.60): CH3 group (C + 3 H) translated rigidly along N -> C to
  r = 1.50 ... 1.90 A, everything else fixed; `-sp`, fresh topology, verbosity 3, term rows of the decomposition table; 270 single points.
  D_T(r) = [E_T(r) - E_T(1.50)]_A - [E_T(r) - E_T(1.50)]_B (positive: A rises more along term T).
- (b) No switch fixes the hydrogen plan, so frames are grouped by H topology: the primary label was the number of ensemble variants of B at 1.60 A, the fallback label n_HN (water H within 2.2 A of N).
- (c) MD of B' with the Q24 part-a protocol (NVT csvr 10 fs, 2 ps, dt 0.25 fs), seeds 100-109 at 800 and 1000 K (20 runs); A and B are the Q24 runs of the same seeds.

## (a) Static scan, term split
Frame-mean rise E_Total(r) - E_Total(1.50 A), kcal/mol (n = 10 frames):

| r (A) | 1.55 | 1.60 | 1.65 | 1.70 | 1.75 | 1.80 |
|---|---|---|---|---|---|---|
| A (B0) | 3.07 | 7.12 | 12.47 | 18.90 | 25.18 | 30.28 |
| B (V1a) | 1.77 | 4.32 | 7.89 | 12.30 | 16.63 | 20.08 |
| B' (V1a + bond_keep) | 3.09 | 7.14 | 12.50 | 18.92 | 25.19 | 30.28 |

D_T(1.70), A - B, n = 10 frames: Total +6.60 kcal/mol (+27.62 kJ/mol), median +6.56, range [+6.46, +6.86]; Bond +6.62 (+27.72 kJ/mol), range [+6.60, +6.66],
**share s_bond = 1.004**; Dihedral -0.03 [-0.15, +0.25]; Coulomb +0.003 [-0.009, +0.008] (share 0.000); every other term below 5e-4 kcal/mol in every frame.
Over r, D_Bond follows D_Total to 0.03 kcal/mol at each point (1.55: 1.32/1.30, 1.80: 10.19/10.20).
A - B': Total -0.02 [-0.14, +0.25] kcal/mol, Bond 0.00 at every point; B' restores the static rise of A completely.
Curvature of a parabola fitted to the frame-mean total over 1.50-1.70 A: A 458, B 359, B' 456 kcal/mol/A^2 (B/A 0.78).
Topology: at 1.85 and 1.90 A the fresh topology splits C-N (27 fragments) in all 10 frames and all three arms. These 60 points are left out as registered, so
the usable grid is 1.50-1.80 A. Every point has exactly one ensemble variant, in every arm, so the static scan sees no plan change.

## (b) Hydrogen topology
The primary label is degenerate (1 variant everywhere), so the registered fallback was used: n_HN = 1, 2, 3, 1, 2, 2, 1, 1, 2, 1, grouped as < 1.5 versus >= 1.5
(5 / 5 frames). The group means of D_Total(1.70) are +6.62 and +6.58 kcal/mol, a difference of 0.045, or 0.7% of the mean; the coefficient of variation over
the 10 frames is 0.02. **H2 not supported** (the rule needed more than 50%).
Limitation: the scan holds the hydrogen positions fixed and the plan never changes in it, so (b) only tests whether the stiffness difference depends on the H
environment. A dynamic coupling through plan changes during MD cannot be seen in a static scan. See (c) for what the MD shows.

## (c) MD with B' (n = 10 seeds per arm and temperature)
| T | arm | r max > 1.7 A | r max median / max (A) | r mean (t >= 0.5 ps) median (A) | std of r median (A) | plan changes, sum over 10 runs (N...H-O median) |
|---|---|---|---|---|---|---|
| 800 K | A | 0/10 | 1.571 / 1.655 | 1.412 | 0.055 | 10 (0) |
| 800 K | B | 2/10 | 1.661 / 1.811 | 1.475 | 0.074 | 6672 (630) |
| 800 K | B' | 0/10 | 1.554 / 1.645 | 1.411 | 0.058 | 0 (0) |
| 1000 K | A | 0/10 | 1.566 / 1.650 | 1.414 | 0.062 | 4 (0) |
| 1000 K | B | 1/10 | 1.680 / 1.824 | 1.456 | 0.074 | 5015 (568) |
| 1000 K | B' | 0/10 | 1.579 / 1.647 | 1.413 | 0.061 | 4 (0) |

Paired r max difference to A, bootstrap 95% CI: B +0.105 [+0.069, +0.141] (800 K), +0.102 [+0.058, +0.142] (1000 K); B' -0.009 [-0.034, +0.016] (800 K),
-0.002 [-0.032, +0.027] (1000 K). No run collapsed or ended early (60 runs).

## Rules
| hypothesis | registered test | result | verdict |
|---|---|---|---|
| H1 softer well | s_bond(1.70) > 0.70 AND count(B' > 1.7) <= count(A) + 1 at both T | 1.004; 0 <= 1 and 0 <= 1 | supported |
| H2 plan-change coupling | group means of D_Total(1.70) differ by > 50% | 0.7% | not supported |
| H3 Coulomb | share only, no verdict | 0.000 | - |
| H4 thermal, no further coupling | std ratio B/A against sqrt(k_A/k_B), "consistent" if 0.8-1.2 (information) | 1.251 vs 1.129, ratio 1.11 | consistent |

The registered power caveat on H1 clause (ii) holds: B itself has only 2 and 1 runs above 1.7 A among these seeds. The supplementary paired r max difference
carries the weight: B' sits on A with a CI that includes 0, and B lies about 0.1 A above A with a CI that excludes 0.

## Reading
- The A-B stiffness difference is the bond term, frame-independent to within 2%, and B' removes both the static difference and the MD elongation. The softer
  curvature (B/A 0.78) predicts a standard-deviation ratio of 1.13; MD gives 1.25. Post hoc (not registered, `q25_posthoc_min.out`, n = 10 frames, 1.30-1.50 A),
  the minimum of the total also moves outward: parabola minimum A 1.416, B 1.442, B' 1.415 A. A shallower bond term pulls less against the rest of the
  environment, so the minimum shifts; this matches the MD mean shift of +0.04 to +0.06 A. Softer curvature plus the shifted minimum account for the longer
  r max without any further mechanism, but the split between the two is not quantified.
- The plan changes vanish together with the elongation under B'. They are therefore downstream of the bond-term change (or of the longer bond), not of the
  hybridisation seen by angles, H-bonds or EEQ, which B' keeps. Why a weaker bond term produces N...H-O plan changes was not measured. One possibility, not
  tested: the energy gap between the anion variant and the protonated (CH3NH2 + OH-) variant shrinks, so the protonated variant crosses the window more often.
  Because B' removes both at once, a contribution of the plan changes to the elongation is not excluded by an intervention; it is only not needed by the data (static share 1.00, H4 consistent).
- Repair: see the Answer. The bond term that lengthens the bond in MD is the same lever that carries the PA gain (Q15: mean bond-term dPA -29.0 kcal/mol, n = 20).

## Limits and caveats
- One start structure, one system (CH3NH- + 25 H2O), one binary; scan n = 10 frames, MD n = 10 seeds per arm and temperature; the rigid methyl shift and the
  fresh topology per point are choices (the C-N split at >= 1.85 A is a fresh-topology effect, MD carries its topology).
- A and B of (c) were not re-run (Q24 runs, same binary, driver and seeds); reproducibility was shown in Q24 for one A run only.
- GPU, other anions, O/S sites and NVE were not part of this study. Human production testing is pending; the decision stays with the operator.

## Late decisions
- Frame choice: 6 of the 10 registered seeds had no frame in the window after 1 ps, so the next seed was taken as registered. Wrapping within 100-129 and skipping
  seeds already used were added after the first attempt failed at seed 112. The frames used were 800 K seeds 101, 106, 119, 121, 125 and 1000 K seeds 103, 109,
  115, 125, 102.
- The 60 points at 1.85/1.90 A were excluded under the registered rule. The table-Total versus Final mismatch occurs only at those points.
- The post hoc minimum scan (1.30-1.50 A) was added after the results; it is information only and enters no rule.
- No criterion was changed and no run was discarded.
