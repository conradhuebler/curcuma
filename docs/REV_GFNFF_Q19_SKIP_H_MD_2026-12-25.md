# RWP-Q Q19: MD of `rev_well_tail_match_skip_h` with a stretched heavy-atom bond (Dec 25, 2026)
AI-generated, machine-run only, not reviewed. Measurement only, no source change. Date in the file name follows the RWP-Q series (Q18 = Dec 24;
written Dec 12, 2026). Scripts and small results `test_cases/revgfnff_q19/` (run directories `runs_*` not for commit).
Why: the two Q17 K3 NVE systems never reached the stretch range of the switch (energies equal to B0 at every step), so K3 said nothing about the
tail match in MD.

## 0. Pre-registration (written before any MD of this study was run; only a 50 fs GFN2 timing run preceded it)

### Binary
`release_m/curcuma`, md5 796ddf660ede3aa834854cac2c970c3a (= Q17 `runs_ref/curcuma_new2`, the binary ctest and the curve check ran on in Q17).
Not rebuilt.

### Arms
- **B0** = `react_contact_window_pair true`, `react_contact_window_pair_skip F-H`, `react_corner_consistent true`, `react_undo_energy_consistent true`
- **B0Xh** = B0 + `rev_well_tail_match_skip_h true`
- **V1a** = B0 + `rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P` (reference arm for the two V1a arms below, not named in the task)
- **V1aXh** = V1a + `rev_well_tail_match_skip_h true`
- **V1aXhS** = V1aXh + `react_frag_heavy_split_blend true`
- **GFN2** = `-method gfn2` (native), part b gas phase only, same MD driver, thermostat, dt, wall and seed (same Maxwell start velocities).
All rev arms carry the Q7 BASE flags (preset b2, `topology_mode react`, `react_frag_charge_ensemble`, `react_frag_proton_assign`, `cache_topology false`,
`disp_c6_fused false`, `rev_dt_cap 0`, 1 thread, harmonic spheric wall at max centroid distance + 2 A).

### Systems and protocols (`q19_md.py`, `q19_nvt_clw.py`, inputs by `q19_systems.py`)
- **(a)** `methylamide-water25` (CH3NH- + 25 H2O, q -1): Q13 NVT protocol (csvr 10 fs, 2 ps, dt 0.25 fs, Maxwell start, trajectory every 10 fs) at
  verbosity 2 (as Q14 K1), 800 and 1000 K, seeds 42-44: n = 6 per arm, 5 rev arms (30 runs).
- **(b)** neutral heavy-atom bonds, no anion. Water boxes, NVT csvr 10 fs, 2 ps, dt 0.25 fs, verbosity 2, seeds 42-44, 5 rev arms:
  - `mamine_w25` CH3NH2 + 25 H2O: `methylamide-water25` + H at N (built, not equilibrated); the same C-N bond as (a) without the anion.
  - `meoh_w25` CH3OH + 25 H2O: `methylamide-water25` with N -> O (C-O 1.43 A, O-H 0.96 A); C-O bond.
  - `urea3_w8` (library `urea3-water8.gfn2-relaxed`, unchanged): C-N and C=O bonds, the only library box with a neutral solute and heavy bonds.
  Choice: the library has no neutral solute in a large water box; the two derived boxes reuse the hydration geometry of the (a) box, so
  CH3NH2 vs CH3NH- isolates the anion. Ethane has no box in the library (gas phase below).
  Temperatures: **1000 K** (primary tier, task) and **2000 K** (stress tier, fixed here because at 1000 K a neutral heavy bond is not expected to
  reach u = 0.20, i.e. about 1.76 A for C-N, the range where the switch acts).
  Gas phase for M5 (same start coordinates as the solutes in the boxes, without water): `gas_mamine` (7 atoms), `gas_meoh` (6), `gas_urea3`
  (24, the urea trimer), `gas_ethane` (library `small/ethane.xyz`, 8); 1000 K and **3000 K** (stress tier), seeds 42-44, 5 rev arms + GFN2.
  GFN2 cost estimate: 50 fs of `gas_urea3` at 3000 K took 0.86 s wall (1 thread), so 2 ps about 35 s; 24 GFN2 runs < 0.5 thread-h, far below
  the 100 thread-h limit; the GFN2 runs are therefore executed. An unconverged SCF stops a GFN2 run (default); it then counts as t_end < 2 ps.
- **(c)** Q13 NVE protocol unchanged (20 fs csvr 800 K, then 1 ps NVE, dt 0.25 fs) on `amide_w30` and `mamide_w25`, seeds 42-44, 5 rev arms
  (n = 3 per system and arm; n = 6 per arm).
- **(d)** Q12b B3 protocol unchanged (`cl_w30` q -1 and `h3o_w30` q +1, 2000 K NVT, 2 ps), seeds 42-44, 5 rev arms (n = 6 per arm).
At most 8 runs at the same time, one thread each.

### Metrics
- Collapse: rc != 0, NaN energy, t_end < 2000 fs (NVE 1000 fs), or any interatomic distance < 0.5 A in a trajectory frame (q13_md.analyse).
- r(N-C) max (a): over the 10 fs trajectory frames (atoms N1, C2), as Q14.
- Plan changes (FRAGENS, master, verbosity 2), split by the variants that enter or leave the plan: **heavy** = some variant has a heavy-atom
  partition different from the others or from the leading variant of the previous plan; else **N...H-O** = a hydrogen moves between the fragment
  holding the N and a fragment holding an O; else **other H**. Largest |dE_jump| of a plan change.
- Switch activity: (i) time of the first csv row where Epot of the arm differs from its partner arm of the same seed by more than 1e-8 Eh
  (B0Xh vs B0, V1aXh vs V1a, V1aXhS vs V1aXh); (ii) share of trajectory frames in which some heavy-atom bond of the start structure has
  u_geo = (r - r_start)/(rcov_i + rcov_j) > 0.20 (rcov = GFN-FF covalent radii C 0.75, N 0.71, O 0.64 A; r_start replaces the dynamic r0 of
  the code, so u_geo is an estimate of the code's u).
- Heavy-bond break (b, M5): a heavy-atom bond of the start structure (r_start < 1.25 (rcov_i + rcov_j)) is broken in a frame when u_geo > 0.60;
  a **break event** = at least 5 consecutive frames (50 fs) broken. Per run: events, runs with >= 1 event, bonds broken in the last frame.
- NVE (c): drift = slope of a linear fit of Etot (kcal/mol/ps, q13_md.analyse); net change = |Etot(end) - Etot(start)| per ps.
- Cl-O formations (d): master formation begins of Cl-O pairs (q12_events.analyse), sum over the 3 `cl_w30` runs.

### Criteria (counted; n stated per cell)
- **M1** collapses 0 of all runs of the arms B0Xh, V1aXh, V1aXhS in (a), (b), (c), (d) (B0, V1a and GFN2 reported).
- **M2** (a): r(N-C) max <= 1.7 A in 6/6 runs, separately for V1aXh and V1aXhS (share reported; plan changes reported split as above).
- **M3** (c), per system, each of B0Xh, V1aXh, V1aXhS against B0: |median drift| - |median drift B0| <= 0.3 kcal/mol/ps and median net change -
  median net change B0 <= 0.3 kcal/mol/ps (n = 3 per system). Information row: V1aXh against V1a.
- **M4** (d): Cl-O formations (sum of 3 cl runs) of each skip_h arm <= B0's; collapses count into M1.
- **M5** (b gas phase), per tier (1000 K, 3000 K; 4 solutes x 3 seeds = 12 runs per arm): runs with a break event, n(B0Xh), n(B0), n(GFN2):
  met if |n(B0Xh) - n(GFN2)| <= |n(B0) - n(GFN2)|. Water boxes: break events B0Xh vs B0 reported (no GFN2 reference there).
- **M6** switch off bitwise as Q17: `test_cases/revgfnff_q17/q17_bitwise.py --ref runs_ref/curcuma_ref (548cd50f, HEAD ae05139d) --new
  release_m/curcuma`: ALL EQUAL.

### Predictions (before the runs)
- P1 (c): no heavy bond reaches the switch range in 1 ps NVE: B0Xh = B0 and V1aXh = V1a at every csv row (as Q17); M3 then fails for the V1a
  arms on `amide_w30` from V1a itself (Q13: +0.72 vs B0 +0.12 kcal/mol/ps), not from the switch.
- P2 (a): the switch acts from about r(N-C) 1.76 A on (u = 0.20); Q14 saw V1a s42 at 1.775 A before the window, on the surface the switch does not
  touch below u = 0.20, so M2 fails (s42 > 1.7 A) for V1aXh and V1aXhS, while the deeper tail (Q17 K7: CH3NH- 0.94 of the DLPNO rise) prevents
  the dissociation seen under V1a (12.6 / 4.06 A in Q13).
- P3 (b): at 1000 K no heavy bond of the neutral solutes reaches u_geo 0.20 (switch inactive, B0Xh = B0 to the last row in most runs) and
  no arm and no GFN2 run breaks a bond (M5 met as 0 = 0, without information). At 3000 K gas phase / 2000 K boxes the switch acts.
- P4 (d): O-O and Cl-O bonds formed by the react master are form-6 bonds without an H end, so the switch can act; Cl-O counts within the
  B0 seed scatter.
- Refutation of "skip_h is MD-safe": any collapse in a skip_h arm, a skip_h arm drifting more than B0 + 0.3 where it is active, or more Cl-O
  formations than B0.

### Late decisions
Every decision taken after this section is listed in section 4.

## 1. Answer (plain)
Where a heavy-atom bond really stretches, skip_h makes MD more stable, not less: 0 collapses in 180 runs of the three skip_h arms; it removes every
heavy-bond break that B0 shows in gas phase at 3000 K (B0 4 of 12 runs, B0Xh 0 of 12, GFN2 0 of 12) and stops the CH3NH- C-N dissociation under V1a
(V1a: 2 of 6 runs dissociate, 12.58 / 4.06 A; V1aXh: 0 of 6, largest r(N-C) 1.711 A). Two counted criteria fail: **M4** (Cl-O formations in the
2000 K Cl- box 4 vs B0 1, n = 3 runs) and, for the V1a arms only, **M2** (5 of 6 <= 1.7 A, one run at 1.711 A) and **M3** on `amide_w30` (from V1a
itself, V1aXh is closer to B0 than V1a). B0Xh alone meets M1, M3, M5, M6 and fails M4. Whether that is enough for the preset is the operator's call;
the M4 count is small (1 vs 4 events in 3 runs) and comes with a doubled sum of react rebuild jumps (135.7 -> 269.5 kcal/mol, n = 6), see section 3.

## 2. Results (binary md5 796ddf66; all 324 runs completed; scripts `q19_*.py`, outputs `q19_all.out`, `q19_results_abcd.json`)

| | criterion | result | met |
|---|---|---|---|
| M1 | collapses, skip_h arms | 0 of 180 (60 per arm: a 6, b boxes 18, b gas 24, c 6, d 6). Reported: B0 1 of 60 and V1a 1 of 60 (the same trajectory: `gas_urea3` 3000 K s43, NaN gradient at 795 fs, section 3); GFN2 0 of 24 | yes |
| M2 | (a) r(N-C) max <= 1.7 A, 6/6 | V1aXh 5/6 (800 K 1.679 / 1.622 / 1.621, 1000 K **1.711** / 1.654 / 1.620); V1aXhS 5/6, identical trajectories (the split blend never acts); V1a 4/6 (12.579, 4.055 dissociated); B0 6/6 (max 1.622), B0Xh 6/6 (max 1.590) | no (5/6) |
| M2 | plan changes (a), sum of 6 runs: total / heavy / N...H-O / other H; largest jump | B0 2/0/0/2, 0.02 kcal/mol; B0Xh 2/0/0/2, 0.02; V1a 2123/4/1997/122, 187.16; V1aXh 2621/0/2621/0, 4.65; V1aXhS = V1aXh | reported |
| M3 | (c) NVE vs B0, per system, d abs(median drift) and d median net change, kcal/mol/ps (n = 3) | B0Xh: +0.00 / +0.00 both systems (every csv row equal to B0, 6/6); V1aXh and V1aXhS: amide_w30 **+0.47** / +0.10, mamide_w25 +0.07 / -0.04. Information: V1a +0.60 / +0.29 and +0.21 / -0.07, i.e. V1aXh against V1a -0.13 (amide) and -0.14 (mamide) | B0Xh yes; V1aXh, V1aXhS no (amide_w30, from V1a) |
| M4 | (d) Cl-O formations, sum of 3 cl runs, <= B0 | B0 0/1/0 = 1; B0Xh 2/0/2 = **4**; V1aXh = B0Xh (identical trajectories); V1aXhS 3/0/2 = **5**; collapses 0 of 6 in every arm | no |
| M5 | (b gas) runs with a break event, n of 12 per arm; met if abs(n(B0Xh) - n(GFN2)) <= abs(n(B0) - n(GFN2)) | 1000 K: B0 0, B0Xh 0, GFN2 0 (met, no information); 3000 K: B0 **4** (ethane 1, CH3NH2 2, urea3 1 with 3 events), B0Xh 0, GFN2 0 | yes |
| M5 | water boxes, break events (n = 9 runs per arm per T) | 0 in every arm at 1000 and 2000 K | reported |
| M6 | switch off bitwise (`q17_bitwise.py`, REF 548cd50f vs release_m) | G1 975 SP all arms equal, G2 15 x 2 equal, G3 react MD gates equal: ALL EQUAL (`q19_bitwise.out`) | yes |

Largest stretch of the monitored bond (A, 10 fs frames, per seed 42/43/44), where the switch acts:

| system, T | B0 | B0Xh | GFN2 |
|---|---|---|---|
| `mamine_w25` C-N, 1000 K | 1.940 / 1.679 / 1.556 | 1.647 / 1.655 / 1.556 | - |
| `meoh_w25` C-O, 2000 K | 1.588 / 1.639 / 2.229 | 1.666 / 1.651 / 1.693 | - |
| gas CH3NH2 C-N, 3000 K | 1.984 / 6.962 / 2.832 | 1.794 / 1.773 / 1.640 | 1.846 / 1.787 / 1.859 |
| gas CH3OH C-O, 3000 K | 2.089 / 2.252 / 2.165 | 1.838 / 1.703 / 2.129 | 1.641 / 1.727 / 1.806 |
| gas ethane C-C, 3000 K | 2.304 / 8.739 / 2.056 | 2.038 / 1.944 / 1.999 | 1.925 / 1.900 / 1.945 |
| gas urea3 C1-N, 3000 K | 1.778 / 1.874 / 1.815 | 1.628 / 1.620 / 1.764 | 1.774 / 1.701 / 1.691 |

- Switch activity (first csv row where Epot differs from the partner arm): B0Xh vs B0 differs in 0 of 6 NVE runs (c), 2 of 6 runs of (a)
  (1000 K s42 678 fs, s44 267 fs), 38 of 42 runs of (b) (boxes 16 of 18, gas 22 of 24; median 54 fs over the 21 diverging stress-tier runs), and 5 of 6 runs
  of (d) (from the 10 fs trajectory frames, first difference at 40-350 fs). V1aXh vs V1a differs in 6 of 6 runs of (a) and in 2 of 6 NVE runs.
  V1a equals B0 bit for bit in every neutral system and in (d) (no N/P anion); V1aXhS equals V1aXh everywhere except one (d) run (cl s42, from 400 fs).
- P1 confirmed for B0Xh (= B0 in all 6 NVE runs) but not for V1aXh (2 of 6 NVE runs differ from V1a, both with smaller drift). P2 confirmed (M2 fails
  by 0.011 A in one run; no dissociation). P3 refuted: already at 1000 K the switch acts in 17 of 21 neutral runs (boxes 7 of 9, gas 10 of 12), and B0 stretches
  C-N of neutral CH3NH2 in water to 1.940 A (s42). P4: the switch acts in (d), Cl-O count above B0.

## 3. Reading (agent; decisions are the operator's)
- Where the switch acts on a real bond, it pulls the b2 well back: the B0 stretch excursions of 1.9-2.3 A at 1000-3000 K and the 4 gas-phase
  dissociations at 3000 K (none in GFN2 with the same start and velocities) disappear; the B0Xh excursions are of the GFN2 size (C-N 1.64-1.79 vs
  1.79-1.86 A; C-O 1.70-2.13 vs 1.64-1.81 A). n = 3 per solute; break counts 4 / 0 / 0 of 12.
- M4 mechanism (read from the event logs, not isolated): in water at 2000 K the react master begins O-O and Cl-O formations; during such a transition
  the forming pair carries a form-6 well at u > 0.20, where the tail match deepens it. In B0Xh cl s42 two Cl-O formations complete and break again
  (`complete_form_kept`, then `complete_break_kept`); in B0 the single Cl-O begin is undone. The switch therefore also changes formation energetics of
  contact pairs, not only real bonds. Sum of abs(react rebuild dE_jump) over the 6 runs: B0 135.7, B0Xh 269.5, V1aXhS 165.3 kcal/mol. With n = 3 and
  trajectories decorrelating at 40-350 fs, 1 vs 4 is not separable from seed scatter (Q12b arms ranged 0-37 Cl-O on the same protocol), but it is the
  registered count.
- V1a: skip_h makes V1a react-usable as far as dissociation goes (0 of 6, plan jumps 4.65 instead of 187 kcal/mol, all plan changes N...H-O bridges),
  but V1a keeps its own NVE drift on `amide_w30` and the 1.7 A limit is missed by 0.011 A in one run. The split blend adds nothing (never reached).
- Found on the way: B0 (and V1a) gives a NaN gradient in react MD of the gas-phase urea trimer at 3000 K (s43, 795 fs, after a `begin_break` of O-H);
  cause not isolated; skip_h arms did not hit it on the same start (different trajectory). TODO entry.
- Options: (i) preset b2 + B0Xh-type switch (M4 open, a larger (d) sample would decide it; about 30 s per run); (ii) restrict the tail match to bonds of
  the topology that are not in a formation transition (would change the switch, new ABI, needs the Q17 gates again); (iii) keep opt-in.

## 4. Late decisions and measurement notes
- u_geo uses r_start, but GFN-FF bonds sit about u 0.1 above the code's r0 (PARAM text of `rev_well_switch_begin`: median u 0.105 at equilibrium), so
  u_geo underestimates the code's u by about 0.1: the switch acts in runs with u_geo max 0.09-0.19. The activity statement above uses the csv
  divergence, not u_geo. The break threshold u_geo > 0.60 was kept as registered.
- The csv prints Epot with 6 decimals, so "differs by more than 1e-8 Eh" became "any printed difference" (>= 1e-6 Eh). In (d) the csv holds only 10
  rows, so the divergence there comes from the 10 fs trajectory frames (first frame with any coordinate difference).
- The r(N1-C2) column of the analysis is meaningful for (a), `mamine_w25`, `meoh_w25` and the gas solutes (C-N, C-O, C-C, urea C1-N1); for
  `urea3_w8` atoms 1/2 are water hydrogens (ignored; breaks there come from all heavy bonds).
- The GFN2 runs were executed (cost 24 runs, about 0.3 thread-h; no SCF failure, 24 of 24 reached 2 ps).
- Reproduction checks: V1a (a) reproduces Q13/Q14 (r 12.579 / 4.055 A, plan jumps 187.16 / 132.80); B0 (c) reproduces the Q17 B0 drifts run by run;
  B0 (d) sum abs(dE_jump) 135.69 = Q12b 135.7, cl s42 +27.28 as Q14.
- `check_docs.py`: see section 5.

## 5. Checks
- `check_docs.py` (`test_cases/revgfnff_q19/check_docs.out`): 2 known errors (root CLAUDE.md line length, ff_methods CLAUDE.md budget) and 2 "link
  target not tracked" for this file (AIChangelog, TODO; no commit). No source file changed, no rebuild.
