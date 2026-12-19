# The Pt react-event storm of revgfnff (Doebereiner Pt4), Nov 2026

> Dec 19, 2026 (Q47): environment variables replaced by parameters: `CURCUMA_REACT_EVENTLOG` by `-gfnff.dev_react_eventlog`, `CURCUMA_REACT_FD` by `-gfnff.dev_react_fd`.

> Status: 🤖 AI-generated, ⚙️ machine-tested. Human production testing pending. **GFN2 is not a reference**: the
> event pattern of [REACTION_MD_EXAMPLES.md](REACTION_MD_EXAMPLES.md) (GFN2, closed shell) is the only comparison;
> no DFT, CCSD(T) or experiment was used, and no metal parameter was changed or fitted.

Input: `test_cases/reaction_md/reactions-doebereiner-pt4.json` (2 H2 + O2 on Pt4, 10 atoms, 2000 K CSVR, logfermi wall
6.5 -> 4.5 A), `-method revgfnff -gfnff.topology_mode react -gfnff.cache_topology false`, requested dt 1 fs = react cap
0.03125 fs, frames every 10 fs, 1 thread, CPU Release build (`USE_CUDA=OFF`) on a shared machine (wall times scatter
with the load). "steps form" = the schedule of the JSON (`4.5:steps:10000`, compression done after 312.5 fs, the form
of section 1 of the Ammonia scenario report (branch agent/ammonia-revgfnff, not merged into revgfnff)); "fs form" =
`-md.wall_radius_schedule 4.5:fs:10000`. Base: `12a6e243` + the scenarios diff of Nov 20.

## Summary

- **Reproduced** (steps form, 20 ps): 64911 and 168957 rebuilds (seeds 1, 2), 682 and 1322 s wall (940 and 480
  steps/s); fs form 7802 and 121889. 80-88 % of the events are `begin_form` + `demote` pairs of Pt-O and Pt-H,
  6-14 % involve Pt-Pt.
- **Mechanism**: the contacts of a ligand atom to the second and third Pt atom of the cluster (mostly topological 1,3
  pairs, ligand-Pt1-Pt2) sit at 1.3-1.6x the covalent sum, inside the formation window (begins at 1.611x, completes at
  1.19x, reverts at 1.74x). Four such stuck transitions fill `rev_max_transitions`; every further scan (every 5 calls)
  snaps one at s = 0 (demote, no cooldown) and starts the next. With `rev_max_transitions 8` the storm is gone (412
  instead of 28045 events in 5 ps, n = 1): the snap at the transition limit is the trigger.
- **The large dE_jump sums are a measurement artifact, not an energy sink.** The reported sums (+866 / -6694 kJ/mol here,
  -18731 / -20858 in the scenarios document) sit in the dispersion term. With `-gfnff.disp_c6_fused false` every
  trajectory is md5-identical and the sums are -54 and +5 kJ/mol (sum |dE_jump| 308 and 1689, seeds 1, 2): the
  diagnostic evaluates the energy after a rebuild with the fused D4 view detached; the dynamics never sees that number.
  The storm costs time, not energy. Not fixed in the diagnostic (section 3, TODO).
- **Opt-in `-gfnff.rev_metal_form_guard true`** (revgfnff react only, default off = bitwise): a pair with a metal end
  forms at bond order 0.7 (1.31x, the 1.3x of the GFN-FF bond detection) instead of 0.1 (1.611x); a formation still at
  s = 0 is undone below 0.02 (1.74x, as every order-switch formation). Steps form, 20 ps, n = 8: 714-1966 rebuilds,
  126-324 s wall (2000-5100 steps/s), sum |dE_jump| 166-1334 kJ/mol (honest measurement). The event pattern equals the
  default one of the scenarios document (n = 8 each): O-H 3/8 (3/8), O with 2 H 1/8 (1/8), O-O broken 8/8 (8/8), both H2
  split ever 3/8 (6/8); free H2O 0/8 (0/8; GFN2 3/8).
- A first guard version undid formations at 1.40x (order 0.5): 3-10x larger summed jumps (section 5), therefore the
  revert default 0.02. FD of the assembled surface with a guarded window active: analytic gradient correct; with the
  C1 window the central difference is O(h) at the window start, with `rev_window_c2` O(h^2) (section 6).

## 1. Which pairs flicker (attribution)

Every calculator event is logged with `CURCUMA_REACT_EVENTLOG=1` (one `REACT_EV kind i j Zi Zj x y` line, x = r/rcov at
a begin, s at a finish; per-term jump `REACT_EVT`; output only, the trajectory with and without the variable is
md5-equal, 2 ps, n = 1) and matched in order to the SimpleMD `REACT rebuild #` line that carries dE_jump.
Kinds: `begin_form`/`begin_break` (new transition, parameter regeneration of the new corners), `complete`, `revert`
(window start reached backwards), `demote`/`promote` (snapped at the transition limit, s < / >= 0.5).

Steps form, 20 ps, seed 2 (seed 1 in brackets); dE_jump measured with `disp_c6_fused false` (same trajectory):

| pair | kind | n | r/rcov at begin min/median/max | sum dE_jump kJ/mol (all seed 2) |
|---|---|---|---|---|
| H-Pt | begin_form | 34085 (5298) | 1.08/1.52/1.89 | |
| H-Pt | demote_form | 33680 (5160) | s = 0 (median) | |
| O-Pt | begin_form | 33613 (23430) | 1.24/1.54/1.89 | |
| O-Pt | demote_form | 33529 (23249) | s = 0 | |
| all | begin_form / demote_form | 78830 / 78322 | | +728 / -688 |
| all | begin_break / demote_break | 5650 / 5434 | 1.60/1.62/1.77 | +1 / -4 |
| all | revert form / break | 395 / 114 | | -30 / +2 |
| all | complete (form + break) | 189 | | 0 |

- Per pair type (seed 2): H-Pt 74831, O-Pt 69097, Pt-Pt 23515, O-O 1162, H-H 334, H-O 18 events; busiest single
  pairs O10-Pt2 (30072) and H7-Pt3 (23312). Seed 1: O-Pt 47173, H-Pt 13998, Pt-Pt 3628, H-H 106.
- Window relative to the threshold: formations begin at 1.24-1.61x (fading wells up to 1.89x); only 102 of 78830
  formations complete (seed 2), 78322 are demoted at s = 0. Direction: formation begins/demotes dominate; break
  transitions are 6 % of the events.
- Time course (2 ps bins, seed 2): 29047, 2670, 479, 5592, 14752, 19857, 28941, 20169, 25505, 21945 events; the first
  bin is the compression, later bursts follow cluster opening (Pt-Pt up to 7.0 A).

## 2. Hypotheses and counter-measurements

Steps form, 5 ps, seed 1, one run per row (n = 1: each row is an indication, not a statistic). dE_jump as measured by
default (fused D4; the dispersion part of it is the artifact of section 3).

| arm | rebuilds | wall s | sum dE_jump | O-H frames |
|---|---|---|---|---|
| default | 28045 | 239 | +1076 (disp +1103) | 0.00 |
| `-gfnff.disp_c6_fused false` | 28045 (md5-identical trajectory) | 234 | -27 (disp +0.3) | 0.00 |
| `-gfnff.dispersion false` | 32789 | 273 | -33 | 0.00 |
| `-gfnff.rev_max_transitions 8` | 412 | 126 | -1 | 0.00 |
| `-gfnff.rev_demote_cooldown 40` | 3537 | 138 | -97 | 0.00 |
| `rev_over_metal_pairs true` + `rev_share_metal_pairs true` | 4497 | 55 | -36 | 0.00 |
| `-gfnff.rev_bo2_form 0.7` (all pairs, not the 1,3 path) | 18668 | 178 | +190 | 0.00 |
| `rev_metal_form_guard`, first version (revert 0.5) | 320 | 24 | +110 | 0.80 |

- **(a) metal pairs sit at the threshold: confirmed, with a correction.** They do not flicker across one threshold;
  they sit inside the formation window and never complete. `rev_bo2_form 0.7` alone leaves 18668 events because the
  formations begin at up to 1.611x: they are topological 1,3 pairs (`rev_bo13_form` 0.1) or fading wells. Pt-Pt is a
  minor share (6-14 %).
- **(b) each flicker costs a full rebuild and a jump: cost confirmed, jump refuted.** Every begin regenerates the corner
  parameter sets; at the same trajectory the wall time follows the rebuild count. The honest jumps of the storm are
  small (sum -54 / +5 kJ/mol over 20 ps, max 42 / 171 kJ/mol, seeds 1, 2); the reported -18731 / -20858 kJ/mol are the
  artifact of section 3. The thermostat exchange over 20 ps is -0.31 / -0.39 Eh default against -0.27 / -0.76 Eh with
  the first guard version (n = 2 each): no visible heat source or sink of the storm beyond the scatter.
- **(c) metal exceptions: partly.** Counting metal pairs in E_over and the share (legacy) reduces the storm 6x, because
  the over-coordination penalty pushes the bridging contacts out of the window; it changes the energy surface of every
  metal system (+434 to +537 kcal/mol in the bond term of M(H2O)6, REV_GFNFF_ANION_HB.md 11), so it is not a fix.

## 3. The dispersion part of dE_jump (measurement artifact)

`GFNFF::generateDispersionPairsNative()` creates a new D4 generator and detaches the fused D4 view of the workspace
(`setD4FusedC6View(nullptr)`); the next `prepareCNAndEEQ()` attaches the new one. The jump is measured in between, so
`E_after` uses the per-pair C6 stored in the pair lists, which the fused path no longer refreshes per step (stored
corner lists carry C6 from their creation). Evidence: `disp_c6_fused false` gives md5-identical status rows, CSV and
frames (5 ps seed 1; 20 ps seeds 1 and 2, steps form; 20 ps x 8 seeds with the guard) and removes the dispersion part
of the sum (+1103 -> +0.3 kJ/mol, 5 ps; -6695 -> +0.2, 20 ps seed 2). A diagnostic fix that measured `E_after` with
the replaced generator's view moved the artifact to the begin events (-1119 kJ/mol dispersion at `begin_form`, 5 ps)
and was reverted. Until it is fixed, dE_jump statistics of revgfnff react are honest with `-gfnff.disp_c6_fused false`
(same trajectory, about the same speed). Every dE_jump number below is measured that way.

## 4. The opt-in `rev_metal_form_guard`

PARAMs (`gfnff.h`, category Reactive; fallbacks = defaults, `check_gfnff_fallbacks.py`):

| PARAM | default | meaning |
|---|---|---|
| `rev_metal_form_guard` | false | metal-end pairs (`PeriodicTable::getMetalType` != 0, either atom) form only at `rev_metal_form_order`; also 1,3 pairs and fading wells |
| `rev_metal_form_order` | 0.7 | formation threshold on the bo2 order: 1.31x (Pt-H 2.17 A, Pt-O 2.60 A, Pt-Pt 3.41 A) |
| `rev_metal_revert_order` | 0.02 | a formation still at s = 0 is undone below this order (1.74x); must lie below the form order |

Code: `GFNFF::detectReactiveBondChanges()` (candidate condition, window start `w_a >= rev_metal_form_order` on the
tight switch, revert rule), `GFNFF::revMetalPair()`. No energy expression changed; 0.7 is the `rev_bo13_form_guard`
value and the 1.3x of the bond detection, 0.02 the `rev_tr_begin` revert of the other order-switch formations.
Plugin ABI 20 (new GFNFF members).

Steps form, 20 ps, default guard values, n = 8 (dE_jump with `disp_c6_fused false`):

| seed | rebuilds | wall s | sum / sum abs dE_jump kJ/mol | both H2 split | O-O broken | first O-H | O with 2 H | O-H frames |
|---|---|---|---|---|---|---|---|---|
| 1 | 1205 | 324 | +75 / 251 | 5.32 ps | 600 fs | 580 fs | - | 0.94 |
| 2 | 1809 | 276 | +76 / 440 | 370 fs | 1.26 ps | 180 fs | - | 0.98 |
| 3 | 1057 | 243 | +8 / 298 | - | 1.00 ps | - | - | 0.00 |
| 4 | 1007 | 252 | +105 / 218 | - | 200 fs | - | - | 0.00 |
| 5 | 828 | 203 | +19 / 333 | - | 2.46 ps | - | - | 0.00 |
| 6 | 714 | 262 | +21 / 166 | - | 1.27 ps | - | - | 0.00 |
| 7 | 1391 | 126 | -244 / 1048 | - | 3.15 ps | - | - | 0.00 |
| 8 | 1966 | 237 | -133 / 1334 | 4.65 ps | 450 fs | 40 fs | 730 fs | 0.98 |

Default (guard off), same protocol: seed 1 64911 rebuilds, 682 s, -54 / 308 kJ/mol, no O-H; seed 2 168957, 1322-1339 s,
+5 / 1689 kJ/mol, O-H in 0.89 of the frames. Max |dE_jump| with the guard 20-82 kJ/mol (n = 8), default 42 / 171.
Temperature with the guard: mean 1970-2031 K, > 1.5 T0 <= 0.061, > 2 T0 <= 0.007, max 4606-6810 K. fs form: not
re-run with the final values (first version, seed 1: 733 rebuilds against 7802). With the first version and
`rev_demote_cooldown 40` a remaining burst of one seed (13872 rebuilds, O-Pt contacts at 1.26-1.31x) dropped to 1907
(n = 3, seeds 1-3); with revert 0.02 no seed showed a burst.

**H2 on Pt** (1 ps, 300 K, seeds 1-3): the guard alone splits nothing on Pt4 or Pt7 (0/3 each, as the default 0/6 of the
scenarios document); with `rev_well_form sigmapi` + `rev_tm_x_depth 46.5` H-H > 2 A on Pt7 2/3 with and 2/3 without the
guard (30-40 fs; GFN2 35 fs, n = 1), on Pt4 1/3 with (at 1.00 ps) and 0/3 without (first guard version, revert 0.5).

## 5. Jumps with the first guard version (revert at 1.40x)

With `rev_metal_revert_order 0.5` the guard reduced the rebuilds as well (902-13872, n = 8) but the honest sums were
-24 to +315 kJ/mol and sum |dE_jump| 1177-3326 kJ/mol per 20 ps (n = 8), 3-10x the default storm of seed 1. Split over
the 8 seeds: metal formation reverts 2596 events, sum |dE| 8138 kJ/mol (a revert regenerates the slot parameter set at
the current geometry, `finishTransition`, pre-existing path; for a metal pair still at 1.40x this shifts bond and angle
terms by up to +-58 kJ/mol); late begins (pair already past the window end when it becomes a candidate, window clamped
at 0.8, s > 0 at once) 78 events, 1130 kJ/mol, max +236.7 (Pt3-H8 at 1.19x); begins at the window start 2624 events,
716 kJ/mol; non-metal break reverts 1051 events, 3698 kJ/mol. Reverting at 1.74x (seeds 1-2: 251 / 440 against 2242 /
1682 kJ/mol) removed most of it, at 2-3x the wall time of the first version (stuck transitions between 1.31x and 1.74x
stay in flight); hence the default 0.02.

## 6. Checks

- **FD of the assembled surface with a guarded window active** (in-MD, `CURCUMA_REACT_FD=N`, `_FORM=1`, `_H`, `_H2`:
  central differences of `Calculation(false)` with the scan suspended, all 3N, Angstrom steps, at calls where a forming
  metal transition is in flight; diagnostic, perturbs the run afterwards). First guard version, steps form, seeds 1-2,
  20 checks: with the delivered C1 smoothstep the error is O(h) when the pair sits at the window start (c = 0.700-0.705,
  s = 0): up to 4.4e-3 (h 1e-3 A) -> 2.2e-3 Eh/A (h 5e-4); away from it O(h^2) (e.g. 5.1e-6 -> 1.3e-6). With
  `-gfnff.rev_window_c2 true` 10/10 checks O(h^2), max 6.6e-5 -> 1.65e-5 Eh/A. Reading: the analytic gradient is the
  derivative of the surface; the C1 window has a jump in the second derivative at s = 0, which the narrow guarded window
  (0.7 -> 0.9, a quarter of the delivered span) makes 16x steeper. Recommended together: `rev_window_c2 true`. The
  revert value does not enter the surface between events. A fresh `-sp` cannot carry a transition in flight, so no -sp
  FD was added; single points are unchanged by construction (the guard acts only in the react scan).
- **Switch off bitwise against the reference build** (base + scenarios diff, same build options): Doebereiner Pt4 fs
  form 20 ps seed 1 (64001 status rows, CSV columns without wall-clock, 20020 frame lines) md5-equal for the binary
  before the last changes; the final binary 2 ps (6401 rows, 2020 frame lines) md5-equal; the 10 neutral campaign
  systems (w2, w3, w6, w8, nh3_h2o, nh3_3, fa2, acoh2, hf3, meoh2; protocol of
  `_agent_artifacts_2026-11-18/s1_breadth/drv.py`, M1, dt 0.25, 1200/2000 K, replicas 0-2, 20 ps): 60/60 md5-equal
  with the switch off and 60/60 with the switch ON (no metal: the guard cannot act), so they cannot have become worse.
- Final binary, guard on with the default revert 0.02 against the explicit `-gfnff.rev_metal_revert_order 0.02` run of
  the measurement binary: 9600 status rows md5-equal (3 ps, seed 1).
- Test `cli_simplemd_28_rev_react_metal_guard` (the JSON compression, 1 ps, seed 1): default 18550 rebuilds, guard 72,
  no NaN, inconsistent orders refused; passes (112 s).
- ctest subset (`cli_simplemd_13`-`28`, `gfnff_param_fallbacks`): 23/24 run pass; `cli_simplemd_18_gfnff_rev_nve_vs_gfnff`
  fails with the reference binary in the same way (plain gfnff slope 6.364e-6 > 2e-6 Eh/ps, pre-existing); the unit
  tests `gfnff_react_fd_gradient`, `gfnff_react_filters`, `revgfnff_pbc` were not built (only target `curcuma`), not run.
  `check_gfnff_fallbacks.py`: 320 literal fallbacks consistent.

## 7. Not tested

- GPU (react falls back to the CPU anyway), ROCm, other thread counts than 1, Fe (Haber-Bosch Fe4), Pt7 in the
  Doebereiner setting, larger clusters, other metals, periodic cells, NVE.
- Seeds beyond 1-8 (guard) and 1-2 (default, own runs; the scenarios document has 1-8); other temperatures; the fs form
  and H2/Pt with the final revert value.
- The physics of metal contacts is unchanged and not validated: H2 on Pt4 is still uphill (scenarios document 2.3);
  0.7 / 0.02 reuse existing thresholds and the 1.3x bond-detection factor, they are not fitted to metal data.
- The root cause of the dispersion artifact inside the corner/fused-view bookkeeping (section 3).

## Preset (operator decision, Nov 28, 2026)

The revgfnff preset sets `rev_metal_form_guard true` together with `-gfnff.topology_mode react` (an explicit flag wins; PARAM default stays false); `rev_window_c2` is not part of the preset because it changes the formation window of every pair. Basis: S10 (docs/REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md): on 10 metal-free neutral systems x 3 T x 12 replicas (360 pairs) B1s + guard is bitwise equal to B1s; Pt4 (n = 8 seeds) rebuilds 112838 -> 1131 (median), wall 962 -> 248 s. Check on the Nov 28 build (`release_m`): water dimer react 500 fs, default vs explicit false: trajectories identical (n = 1); Pt7 react 500 fs, 1500 K: 3 rebuilds with the preset, 5457 with `-gfnff.rev_metal_form_guard false` (n = 1 each). Not tested: Fe4/Pt7 with the preset on the Ammonia scenarios, charged metal systems, GPU.
