# RWP8 Q10: corner-consistent undo of react formations, `react_corner_consistent` (Dec 16, 2026)

> Dec 19, 2026 (Q47): environment variables replaced by parameters: `CURCUMA_REACT_EVENTLOG` by `-gfnff.dev_react_eventlog`, `CURCUMA_REACT_Q10` by `-gfnff.dev_react_q10`.

> Diagnoseschalter am 2026-12-14 entfernt (`CURCUMA_Q10_PART`, `CURCUMA_REACT_WORKCHECK`, `CURCUMA_REACT_SURFJUMP`), Befunde unverändert; reproduzieren mit Commit 48919c52. `CURCUMA_REACT_Q10` bleibt (ctest `cli_gfnff_30`).

🤖 AI-generated, ⚙️ machine-tested only, human review pending. Opt-in PARAM `-gfnff.react_corner_consistent` (default
false = bitwise the state before), CPU only (GPU: counted CPU fallback), react mode only, plugin ABI 43 -> 44. No ORCA
run. Scripts `test_cases/revgfnff_q10/` (`q10_md.py` arms, `q10_undo.py` per-undo decomposition, `q10_work.py` work
mismatch per call class, `q10_dt.py` time-step check, `q10_nvt.py` A4, `q10_sets.py` A6, `q10_bitwise.py` md5 gate,
`run_each.sh` one memory scope per run); raw data `runs*/`, `nvt_*/`, `sets/` (untracked). Question from
[REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md](REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md) section 4: the logged undo jumps (row 0)
that `react_undo_energy_consistent` leaves, bond part (fading-well copy) and HB part (stale corner lists).

**Result**: both undo channels are removed (undo jump 0.000 kcal/mol in 119 of 119 undos, h3o_w30 s42 1 ps; row 0 and
row +1 means -0.004 / -0.0004 kcal/mol per undo, n = 746, with both switches). The pre-registered acceptance is **not
met**: A1 is met only with `react_undo_energy_consistent` (median -1.40 kcal/mol/ps, n = 6; alone -2.30), A3 fails by a
factor 6.3 and A4 fails, because removing the fading-well copy turns the Cl- hydration shell of cl_w30 into a
formation storm (below, section 4). Naming deviation: the switch is called `react_corner_consistent`, not
`react_undo_in_place`, because the undo still regenerates the slot; what changed is the state of the stored corners.

## 1. Mechanism (lines of HEAD bb3aebc0, `gfnff_method.cpp` unless noted)

- **(a) Where the copy comes from.** `appendFadingWells()` (20172-20198) appends to every parameter set it is given
  the wells of `m_rev_fading` AND the well of every forming transition in flight (20178-20185), flagged `rev_fading`.
  `prepareTransitionCorners()` calls it for each new corner of a later begin (20251). A corner built there with the bit of an
  earlier, still-forming transition t at 0 lacks the pair as a bond and therefore receives a fading copy of t's well. For
  a formation with its own well blend (`tr.well_blend`, rev_form_switch order, 3851) the design keeps the well out of the
  old corners (`FFWorkspace::beginTransition`, `ff_workspace.cpp:1437`, copies only for `!well_blend`), so corners of the
  bit-t = 0 half differ: those from t's own begin have no copy, those from every later begin have one. Measured
  (`CURCUMA_REACT_Q10=1`, switch off, h3o_w30 s42 1 ps): 72 of 120 undo lines return to a corner with a copy, all at
  k >= 2 transitions in flight (0 of 2 at k = 1), 0 of 119 with the switch.
- **(b) Why the undo drops it.** The undo (`finishTransition`, 20488 endTransition, regeneration 20513-20528) rebuilds
  the slot from `m_react_bonds` and calls `appendFadingWells()` again (20526): the pair is no longer in flight and, being
  `well_blend`, not in `m_rev_fading` (20496), so the regenerated slot has no copy while the returned corner had one.
- **(c) Its energy.** At the undo, the returned corner as stored (`e_mid`), minus the copy (in place), minus stale HB
  lists, against the regenerated slot (`Q10UNDO` lines, `q10_undo.py`, switch off, n = 120 undo lines incl. variant
  instances, 1 ps): mid 0.000 (s = 0 exactly), copy -5.11 (all in the bond term; 28 of 72 copies non-zero), the
  regeneration then a further -2.01 (bond; the well-form/ring-rule caches derived with the copy, kept by the in-place
  removal), HB -0.71 (hbond -0.63 in events without copy, bond -0.08 through the HB-modulated X-H term), total -7.83
  kcal/mol. Removing the copy LOWERS the energy: the copy costs energy in its corner (not separated further; candidates
  are the valence share and E_over of the copy's end atoms). With the switch the regenerated slot equals the returned
  corner at the undo geometry: |total| <= 5e-6 kcal/mol, 119 of 119 (corner before the formation vs after the undo at the
  same geometry).
- **(d) HB lists.** `updateHBXBIfNeeded()` (2539-2622) writes the re-detected lists into the workspace members only
  (2579-2580, bond-HB data 2594-2600), i.e. into the slot; `swapState()` (`ff_workspace.cpp:1341-1374`) swaps the HB/XB
  lists and the bond-HB data per corner, so a stored corner keeps the lists of its generation until it is dropped.
  Q9's statement is confirmed, its size here is small (-0.71 of -7.83 kcal/mol, n = 1 run).

Both Q9 hypotheses hold; neither the copy nor the HB part was a guess left open.

## 2. Fix (`react_corner_consistent`, Claude Generated)

1. `appendFadingWells()`: with the switch an in-flight formation with `well_blend` contributes no copy (its well lives
   only in the corners that carry the pair as a bond, as `beginTransition` already does).
2. Every stored corner keeps the topology it was generated on (`CornerEEQ::hb_topo`: neighbour lists, hybridisation,
   pi fragments, Phase-1 charges, fragments, bpair and the bond list; filled in `captureCornerEEQ(true)`), and
   `refreshCornerHBXB()` re-detects the HB/XB lists and the bond-HB data of every stored corner right after the slot's own
   re-detection (`detectCornerHBXB()` swaps the snapshot into the topology caches and restores them;
   `FFWorkspace::setCornerHBXB()`).

The undo itself is unchanged (regeneration at the current geometry): with (1) and (2) the regenerated slot is the
returned corner (section 1c), so an "undo in place" was not needed. New GFNFF state is one shared pointer in `CornerEEQ`
(layout of `m_rev_base_eeq`), hence ABI 44; the switch is read from the JSON (`reactCornerConsistent()`), fallback
literal = PARAM default (`check_gfnff_fallbacks.py`: 375 literals, no difference). Diagnostics (env only):
`CURCUMA_REACT_Q10=1` (Q10UNDO decomposition, trajectory unchanged: csv equal to the run without it) and
`CURCUMA_Q10_PART=copy|hb` (only one part of the switch acts; experiment, Löschkandidat). The first version copied the
whole `TopologyInfo` per corner; the slim snapshot gives bitwise the same trajectories (cl_w30 and h3o_w30, 500 fs).

## 3. Acceptance (criteria fixed before the runs; Q8/Q9 protocol, all runs at 0.25 fs: log "time_step 0.2500 fs", 6 of 6 per arm)

| | criterion | measured (n) | met |
|---|---|---|---|
| A1 | NVE median drift >= -2.11 kcal/mol/ps, switch alone | **-2.30** (n = 6; h3o -2.00 / -2.60 / -1.61, cl -1.66 / -4.97 / -4.31); R0 -6.33 | **no** |
| A1 | ... with `react_undo_energy_consistent` | **-1.40** (n = 6; h3o -0.90 / -2.06 / -1.56, cl -1.23 / -1.22 / -1.82); Q9 F0 -2.54 | yes (but see A3) |
| A2 | undo row 0 and row +1: median abs < 0.01 kcal/mol | C0: -0.0019 / -0.0038 (means -0.0002 / -0.0225), C1: -0.0019 / -0.0016 (means -0.0041 / -0.0004); 761 / 746 undo rows, h3o only (q9_offsets skips the cl runs, all with Cl-O); R0: -0.0006 / -0.0044, means -0.060 / -0.049 | yes (the means show both channels gone in C1) |
| A3 | undo count within 30 % of off | C0 median 1668 vs 265 (6.29), C1 1676 (6.32); h3o alone 266 / 248 vs 287 / 357 / 237 | **no** (cl_w30 storm) |
| A4 | NVT 2000 K, 2 ps, 3 seeds: 0 collapses, dE_jump sums not worse, s42 stop not more often | off 0 collapses, sum +55.0 (abs 947); cc 1 (cl s44 stops at 1.384 ps on the variant guard, 258 > 256), +251.0 (abs 459); cc+ue 0 by the q5 rule but cl s42 stops at 1.998 ps on the guard (the Q9 A4 case), +482.3 (abs 850); Cl-O formations off 14 / 37 / 9, cc 52 / 18 / 40, cc+ue 182 / 78 / 10 | **no** |
| A5 | `cli_simplemd_18` slope (report, limit unchanged) | b2 + switch +2.667e-3 +- 4.9e-4 Eh/ps (1227 rebuilds) = b2 without (same printed numbers); gated b0 arm + switch +6.851e-4 (286) = without; n = 1 each; the test fails as before on the rev arm with b2 and on its gfnff arm (5.6e-6 > 2e-6 Eh/ps, not touched by the switch) | reported |
| A6 | 562 GMTKN55 structures bitwise | 562 of 562 equal (`q10_sets.py`, HEAD binary b2 vs new b2 + switch) | yes |
| A7 | scorecard vs frozen b2: no axis worse, NVE better | `scripts/revgfnff_scorecard.py --with-md`, variant = switch alone (`test_cases/revgfnff_scorecard/q10_corner_consistent.md`): PA, hold-outs, sentinels, sugar, bitwise Q5 (562) identical; PT scans largest step unchanged, median rms 13.26 -> 13.09 (fwd) and 6.16 -> 5.97 (bwd); react NVE -6.33 -> -2.30 (G), undo events x6.29 (shown as info, not judged) | yes as displayed; the NVE 'G' carries the A3 storm |
| off | bitwise | G1 975 structures md5 HEAD == new == new + switch (static); G2 5 structures x 3 modes; G3 react MD 20 / 250 fs on 2 structures; R0 protocol 6 of 6 csv = Q9 R0 (= Q8 E0) | yes |
| tests | `cli_gfnff_*` (37 incl. new `cli_gfnff_30`, 1 GPU skipped), `gfnff_param_fallbacks`, `ctest -L structinv -j4`, `check_docs.py` | pass; structinv 293 of 294 (known `formic_acid...rotate` 3.66e-8); check_docs: the 2 known errors only | yes |

`cli_gfnff_30`: switch false == absent (md5); with the switch 0 of 28 undos return to a copy and |d_hb| = 0 (switch off
on the same run: 8 of 30 with a copy, 4 with an HB change); FD of the assembled surface in the undo calls (with
`react_undo_energy_consistent`) 2.4e-8 to 4.1e-8 Eh/A (n = 6), 4 calls after a begin 2.0e-8 to 3.8e-8 (n = 6).

## 4. Why A3/A4 fail: the copy was holding the Cl- shell back

| cl_w30 s42, 500 fs, `CURCUMA_REACT_EVENTLOG` | begins | undone by revert | demoted (snap at 4 in flight) | Cl-H begin r/thr (mean) |
|---|---|---|---|---|
| off | 46 | 41 | 0 | 1.60 |
| switch (both parts) | 590 | 26 | 433 | 1.43 |
| only the copy part (`CURCUMA_Q10_PART=copy`) | 740 | 28 | 566 | |
| only the HB part (`CURCUMA_Q10_PART=hb`) | 42 | 39 | 0 | |

Without the copies, Cl-H contact formations of the hydration shell are not undone (the revert needs c < rev_tr_begin, i.e.
r > 1.89x the covalent sum, which an H-bonded H at the chloride does not reach); four stay in flight
(`rev_max_transitions`) and every new candidate snaps one (`snapTransition`, demote), every 0.25 fs. The copies of the
off state, which cost energy in the corners of the later transitions (section 1c), pushed those contacts apart. The storm
holds 65-67 charge variants (2-4 GB per process; the first runs were OOM-killed at 16 GB with 4-6 runs per scope, hence
`run_each.sh`), carries Cl-O chemistry into every cl_w30 NVE run (73-372 formations, off 0 in 2 of 3) and costs 5-10x the
wall time. h3o_w30 has no such shell and behaves (A3 met there). Only the HB part (arms Ph / Ph1, information): median
-4.48 / -3.89 kcal/mol/ps, A3 met (0.90 / 0.86): the HB part alone does not reach A1.

Counter-question: is the storm a defect of the fix? The surface at s = 0 with the switch is the pre-formation surface in
every corner, which is what `well_blend` specifies; the storm comes from the formation window of Cl-H lying inside the
hydration distance, which the copy had masked. Not refuted, not proven; the formation/revert thresholds of anion-H
contacts are the next decision (operator; not changed here).

## 5. What remains of the NVE loss (h3o_w30, both switches, n = 3)

- Work mismatch per call (`CURCUMA_REACT_WORKCHECK`, trajectory = C1 bitwise, 3 of 3 csv): sum per run +0.35 / +0.50 /
  -0.08 kcal/mol against dEtot -1.25 / -7.47 / -6.11; by class: undo -1.12 (n = 746), after-undo -0.78 (586), begin +0.09
  (686), HB refresh -0.01 (5899), in flight +2.63 (51358). The surface is consistent with its forces; the rest of the
  loss is not at events.
- Time step (restart dT edited to 0.125 fs, `q10_dt.py`): drift -0.42 / -1.12 / -0.80 vs -0.90 / -2.06 / -1.56 at 0.25 fs
  (n = 3): about halved, i.e. dt-dependent integration error, closer to O(dt) than O(dt^2). The C2 blend window
  (`rev_window_c2` on top, arm C1c2) gives -0.75 / -1.89 / -1.41 (n = 3): within the seed scatter of C1, so the C1 window
  is not the cause. Remaining candidate (not measured): force changes the integrator does not resolve at 0.25 fs
  (velocity-Verlet error; the work mismatch above excludes surface jumps). For scale: Q8 constant-topology control C5
  -0.56 (n = 6).

## 6. Limits and counter-questions

- 2 clusters, 3 seeds, 5 ps NVE / 2 ps NVT, n = 6 per arm; the A1 pass of C1 (-1.40) comes with A3 and A4 failed and
  with Cl-O chemistry in all three cl_w30 runs: the drift numbers of storm runs are not comparable to the off runs.
- The decomposition of section 1c is one run (n = 1, 120 undo lines); the mechanism by which the copy costs energy
  (share / E_over) is not separated.
- Which measurement would refute "the regenerated slot is the returned corner"? A non-zero Q10UNDO total with the switch:
  max 5e-6 kcal/mol in 119 undos (1 ps), 0 in 28 (cli_gfnff_30).
- GPU path, larger systems, other anions, non-`well_blend` formations (rev_form_switch weight) not tested; the switch
  leaves the non-`well_blend` copies as they are.
