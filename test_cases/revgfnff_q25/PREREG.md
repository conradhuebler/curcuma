# Q25 pre-registration (written before any measurement of this study; Dec 12, 2026)
Question: where does the longer N-C bond of V1a (arm B) against B0 (arm A) in react MD of CH3NH- + 25 H2O come from (Q24: r(N-C) max median
1.642 / 1.677 A for B vs 1.564 / 1.563 A for A at 800 / 1000 K, n = 30 each; 12 of 60 pairs B > 1.7 A and A not; B 550-670 plan changes per run, almost all
N...H-O, A 0-1)? Measurement only, no source change, no rebuild. Result may be "open".

Only check done before this file: one single point of the Q24 start structure (`input.xyz`, not one of the frames below) with arms A and B at verbosity 3,
to see the output format (decomposition table, FRAGENS plan line). No scan, no frame selection, no MD before this file.

## Setup
- Binary `release_m/curcuma`, md5 cce56f08ecf0556a408a1a846179e1ec, checked before and after. Preset b2 sets `rev_well_tail_match_skip_h` (Q23).
- Arm A = B0 (react_contact_window_pair true, _skip F-H, react_corner_consistent true, react_undo_energy_consistent true) + Q7 BASE react flags
  (react_frag_charge_ensemble, react_frag_proton_assign, cache_topology false, disp_c6_fused false), topology_mode react, charge -1, 1 thread.
- Arm B = A + V1a (rev_anion_hyb_protonated true, rev_anion_hyb_elements N,P). Arm B' = B + rev_anion_hyb_bond_keep true (Q15 option b, ABI 47).
- At most 8 processes at a time. Logs in files; run directories `runs_*` not for commit.

## Hypotheses (named before the data; none is a finding)
- H1: the bond well of the anionic N-C is softer with V1a (Q15: rise x0.55-0.60 in the gas phase), and that alone makes the bond longer.
- H2: the many N...H-O plan changes of B couple the hybridisation/valence-state change to the C-N bond (stage-1 corner blend / ensemble).
- H3: Coulomb/self-energy part from the anionic charge distribution (V1a does not change the EEQ topology, Q15) carries the difference.
- H4: thermal excitation of the softer well, no further coupling (H1 without anything else).

## (a) Static rigid N-C scan with term split
- Frames: Q24 `runs_a` arm A (B0) trajectories (`input.snapshots/input.trj.xyz`, 10 fs frames): 800 K seeds 100, 106, 112, 118, 124; 1000 K seeds 103, 109,
  115, 121, 127 (10 frames). Per run the frame with t >= 1.0 ps (frame index >= 100) whose r(N1-C2) lies in [1.55, 1.65] A and is closest to 1.60 A; if a run
  has none, the next seed (+1) at the same temperature is used (named in the report).
- Scan: r = 1.50, 1.55, ..., 1.90 A (9 points). C2 and the H atoms bonded to it (H with r(C-H) < 1.25 A in the frame) are translated rigidly along the unit
  vector N1 -> C2 so that r(N1-C2) = r; every other atom stays fixed. Choice made here: the methyl group moves as a whole, so C-H bonds keep their length and
  the N...H-O contacts of N stay as in the frame.
- Each point: `-sp`, fresh topology, verbosity 3, arms A, B, B' (270 single points). Read the `GFN-FF Energy Decomposition` rows (Bond, Angle, Dihedral,
  Inversion, Dispersion, Repulsion (bonded), Repulsion (nonbond), Coulomb, H-bonds, HB cooperativity, BATM, OverCoord, Total), `Final Energy`, the number of
  fragments and of ensemble variants (`frag_charge_model ensemble: N fragments, ..., K variant(s)`).
- Quantities: dE_T,arm(r) = E_T(r) - E_T(1.50 A). D_T(r) = dE_T,A(r) - dE_T,B(r) (positive: A rises more along term T). Primary point r = 1.70 A.
  Bond share s_bond = mean over frames of D_Bond(1.70) / mean over frames of D_Total(1.70). Reported per term: mean, median, min, max over frames, kcal/mol
  and kJ/mol. Same for B' (D'_T = dE_T,A - dE_T,B').
- Points whose fragment count is not 26 (C-N not perceived as bonded) are listed and left out of the means at that r. If a decomposition `Total` differs
  from `Final Energy` by more than 1e-6 Eh (multi-variant ensemble), the shares use the table rows and the difference is reported.

## (b) Hydrogen topology
- No switch fixes the hydrogen plan (checked in `gfnff.h`: no such PARAM), so frames are grouped by H topology: label = number of ensemble variants of arm B
  at the scan point 1.60 A (1 vs >= 2). If one group is empty: fallback label n_HN = number of H atoms of water within 2.2 A of N1 (unchanged by the scan),
  groups n_HN < median vs >= median over the 10 frames. If still one group is empty, H2 cannot be tested from (b).
- Reported as information: per-frame D_Total(1.70), its coefficient of variation over the 10 frames.

## (c) MD with B'
- B' with the Q24 part-a protocol (`../revgfnff_q19/q19_md.py --part a`: NVT csvr 10 fs, 2 ps, dt 0.25 fs, verbosity 2), 800 K and 1000 K, seeds 100-109
  (n = 10 per temperature, 20 runs). A and B are the Q24 runs of the same seeds (same binary, driver and seeds; not re-run; Q24 showed the A run reproducible).
- Metrics per run: r(N-C) max over frames (`q19_analyse.geo`), count > 1.7 A, plan changes (`q19_analyse.classify`), std of r(N-C) over frames t >= 0.5 ps.

## Rules (fixed now, from the task)
- **H1 supported** if (i) s_bond > 0.70 at r = 1.70 A AND (ii) at each temperature count(B' > 1.7 A) <= count(A > 1.7 A) + 1 (seeds 100-109).
  Known before the runs (Q24, same seeds): A 0 / 0, B 2 / 1 runs above 1.7 A at 800 / 1000 K, so clause (ii) has little power at n = 10 (B itself meets it at
  1000 K). Supplementary, registered now but not part of the rule: paired mean r max difference B' - A and B - A per temperature (n = 10) with bootstrap
  95% CI (numpy default_rng(1), 20000 resamples).
- **H2 supported** if the group means of D_Total(1.70) of the two H-topology groups differ by more than 50% of the absolute overall mean D_Total(1.70).
- Otherwise the cause stays open. H3 and H4 get no verdict, only the registered numbers: H3 = Coulomb share mean D_Coulomb(1.70) / mean D_Total(1.70);
  H4 = measured ratio median std_B / median std_A of r(N-C) in MD against sqrt(k_A / k_B) from a quadratic fit of the frame-mean dE_Total over 1.50-1.70 A
  (named "consistent" if within a factor 0.8-1.2, information only).
- Criteria are not changed after the results. Late decisions are listed as such in the report. Every number with its n.
