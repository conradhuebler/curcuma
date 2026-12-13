# Q26 pre-registration (written before any ORCA or model number of this study; Dec 12, 2026)
Question: how stiff is the N-C well of CH3NH- in a hydrated environment, and is the V1a lengthening of r(N-C) in react MD (Q24: r max > 1.7 A in 20-23 % of the
runs for V1a, 0 % for B0; Q25: the cause is the bond term alone) a defect against a quantum-chemical reference? The 1.7 A limit of Q24 is a model criterion, not a
reference. Measurement only, no source change, no rebuild, no commit. Result may be "open".

## Systems (rule fixed now, before any frame is looked at)
- Source: Q24 arm A (B0) trajectories `test_cases/revgfnff_q24/runs_a/mamide_w25_B0_s{100..129}_nvt{800,1000}/input.snapshots/input.trj.xyz` (10 fs frames, 25 H2O + CH3NH-).
  Atom 1 = N, atom 2 = C. Only frames with index >= 100 (t >= 1 ps).
- Eligible frame: r(N-C) in [1.38, 1.50] A (near the minimum, so the rigid scan starts from a typical geometry); N has exactly 1 H within 1.25 A; C has exactly 3 H within 1.25 A;
  every water O has exactly 2 H within 1.25 A; no further H within 1.25 A of N or C (no proton transfer in the frame).
- Solvation label n_HN = number of water H atoms within 2.3 A of N (water H = H whose nearest heavy atom is an O other than the amide N side; the amide H is excluded).
- Choice of 6 frames: strata n_HN <= 1, n_HN = 2, n_HN >= 3, two frames each. Within a stratum: all eligible (T, seed, frame) triples sorted ascending, shuffled with
  numpy `default_rng(26)`, first two with different (T, seed) runs. If a stratum has fewer than two eligible runs, the missing frames come from the stratum with the most
  remaining eligible runs (named in the report). Number of eligible frames per stratum is reported. The choice does not use any energy.
- Cluster: CH3NH- (N, C, 3 H, 1 H) + the 5 water molecules nearest to N (distance of any atom of the water to N, ascending); the other 20 waters are deleted. 5 is within the
  requested 4-6 and covers the first shell (up to 3 water H at N plus the water that accepts the amide H); the same number for all clusters. Charge -1, singlet, 21 atoms.
- Rigid scan: C and its 3 H move as one group along the unit vector N -> C, everything else (amide H, all 5 waters) fixed at the frame (waters do not relax). Grid
  r(N-C) = 1.40 ... 1.90 A in 0.05 A steps (11 points; the user plan was 1.45-1.90, 1.40 is added so that the minimum of the curve is inside the grid for the kinetic reading).
  66 points per level.

## Reference level and cost rule
- Level R1 (as Q15 and the PA references): ORCA 6.1.0 `DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF`, RHF, 1 core per job, `%maxcore 2800`
  (`Q0_MAXCORE_CC=2800`), at most 8 jobs at the same time. T1 diagnostic reported; T1 > 0.03 flagged and kept.
- Cost estimate before the campaign: ONE pilot job (cluster 1, r = 1.60 A, level R1, 1 core) gives the wall time t_p (core hours). Estimate C = 66 * t_p (all points are
  assumed as expensive as the pilot; points at 1.85-1.90 may be dearer by ~20 %, not added). Rule: C <= 150 core hours -> R1 for all 66 points. C > 150 -> R1 is NOT used;
  the smaller level R2 replaces it: `wB97X-V def2-TZVPD RIJCOSX AutoAux TightSCF` (diffuse functions, the DFT convention of Q0), and R2 is calibrated on the gas-phase CH3NH- curve
  of Q15 (DLPNO rise to 1.25 Re against R2 on the same 15 frames, 1 species, n = 1), reported next to the result; the report then says that the reference is DFT.
  The pilot is part of the campaign (its energy is used if R1 is chosen) and is not a result.
- Line R2 as information also when R1 is chosen: `wB97X-V def2-TZVPD RIJCOSX AutoAux TightSCF` on all 66 points (cost <= 20 core hours expected; cut if not), as a second opinion
  on the DLPNO rises. It enters no rule.

## Models
- Binary `release_m/curcuma`, md5 cce56f08ecf0556a408a1a846179e1ec, checked before and after. `-sp` per point, fresh topology, verbosity 3, flags of `q25_scan.py` (FLAGS, Q7 react base,
  B0 flags, preset b2 default, `-charge -1`, 1 thread). Arm A = B0; arm B = A + `-gfnff.rev_anion_hyb_protonated true -gfnff.rev_anion_hyb_elements N,P` (V1a).
  Energy = `Final Energy`; a point whose fragment count differs from the 5 + 1 expected, or whose topology splits C-N, is listed and left out of the metrics (not replaced).

## Metrics (per cluster, then median and range over the 6 clusters; n = 6 clusters, one frame each, one curve per cell)
- M1 rise R = E(1.70) - E(1.50) (kcal/mol and kJ/mol), reference, A, B. Ratio rho = R_model / R_ref; band 1/1.5 <= rho <= 1.5. Information: R(1.60), R(1.80), R(1.70) - R(1.50) via 1.60.
- M2 curvature information: second difference at 1.50 (E(1.45) - 2 E(1.50) + E(1.55)) / h^2, ratio model/reference.
- M3 kinetic reading (orientation, not a rule): E(1.70) - E_min, E_min = minimum of the 3-point parabola through the lowest grid point and its neighbours (minimum at the grid edge 1.40 is flagged),
  against 3/2 kT = 2.38 kcal/mol (800 K) and 2.98 kcal/mol (1000 K) (9.98 / 12.47 kJ/mol); also the turning point r at which E - E_min = 3/2 kT (linear interpolation on the grid). A rigid scan with fixed
  environment is stiffer than the relaxed bond, for reference and models alike; the equipartition value is the mean kinetic energy of the coordinate, not a bound.
- M4 minimum position r_min(ref), r_min(A), r_min(B) (parabola), median and range.
- Reference-line checks: T1 table; reference second-difference smoothness (max |E - cubic fit| over 11 points, kcal/mol); R2 versus R1 rise ratio when both exist.

## Rule (fixed now, on M1 only)
Count per arm the clusters with rho outside [1/1.5, 1.5] (n = 6; direction reported).
- "V1a stretch is a defect against the reference": arm B outside in >= 4 of 6 AND arm A outside in <= 2 of 6.
- "both outside": arm B outside in >= 4 AND arm A outside in >= 4 (model-wide deviation of the revgfnff well, not specific to V1a).
- "undecided": arm B outside in >= 4 AND arm A outside in exactly 3.
- otherwise "no defect shown" (arm B outside in <= 3 of 6). With n = 6 this says nothing about a smaller bias than the band.
Criteria are not changed after the results. Late decisions are listed as such in the report. Run directories `runs_*` are not for commit.
