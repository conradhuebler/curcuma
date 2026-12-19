# RWP8 Q9: energy-consistent undo of react formations, `react_undo_energy_consistent` (Dec 9, 2026)

> Dec 19, 2026 (Q47): environment variables replaced by parameters: `CURCUMA_REACT_FD`, `_FD_UNDO`, `_FD_ANY`, `_FD_AFTER_BEGIN`, `_FD_EVERY`, `_FD_H` by `-gfnff.dev_react_fd`, `dev_react_fd_undo`, `dev_react_fd_any`, `dev_react_fd_after_begin`, `dev_react_fd_every`, `dev_react_fd_h`.

> Diagnoseschalter am 2026-12-14 entfernt (`CURCUMA_REACT_SURFJUMP`, `CURCUMA_REACT_WORKCHECK`), Befunde unverändert; reproduzieren mit Commit 48919c52. `CURCUMA_REACT_FD_UNDO` / `_ANY` / `_AFTER_BEGIN` bleiben (FD-Gates der ctests `cli_gfnff_25/30/31`).

🤖 AI-generated, ⚙️ machine-tested only, human review pending. Opt-in PARAM `-gfnff.react_undo_energy_consistent`
(default false = bitwise the state before), CPU only (GPU: counted CPU fallback), react mode only. No ORCA run. Scripts
`test_cases/revgfnff_q9/` (`q9_md.py` arms, `q9_analyze.py` A1/A3, `q9_offsets.py` A2, `q9_surfjump.py` surface-jump
attribution, `q9_nvt.py` A4, `q9_sets.py` A6); raw data `runs/` (untracked). Question from
[REV_GFNFF_Q8_REACT_NVE_LOSS_2026-12-08.md](REV_GFNFF_Q8_REACT_NVE_LOSS_2026-12-08.md): react NVE loses -6.33 kcal/mol/ps
(median, n = 6) at undone X-H contact formations, in the undo row (= logged dE_jump) and in the next row (unlogged).

**Result**: the unlogged channel (row +1) is found and removed; the logged channel (row 0) stays. With the ensemble
protocol of Q8 the median drift goes from -6.33 to -2.54 kcal/mol/ps (n = 6): **A1 missed** (threshold -2.11).

## 1. Cause of the row +1 loss (measured before building)

The Q8 hypothesis (the s = 0 corner lacks the H...O triple of the pair) is **refuted**: the corner the undo returns to
holds an H-bond triple of the undone pair in 3082 of 3258 undo events (ensemble arm, master and variant instances, n = 6
runs; regenerated slot 3083) and in 135 of 135 (ensemble off, h3o_w30 s42; regenerated 135); the HB re-detections after an undo change the
surface by 0.00 kcal/mol (387 and 76 calls).

Diagnostics (environment only, no effect without the variable; `gfnff_method.cpp`, namespace `q9diag`):
`CURCUMA_REACT_WORKCHECK=1` (work mismatch per step, E_N - E_N-1 - (g_N + g_N-1)/2 . dx, no extra evaluation),
`CURCUMA_REACT_SURFJUMP=1|2|3` (energy of the frozen previous state at the new geometry before each call; 2 = only
after an undo, twice; 3 = plus the frozen path x_N-1 -> x_N), `CURCUMA_REACT_FD_UNDO` / `_ANY` / `_AFTER_BEGIN`
(in-MD FD gate at undo calls / any transition / k calls after a begin).

| measurement (h3o_w30, ensemble off = Q8 E2, n = 3 runs) | result |
|---|---|
| WORKCHECK, trajectory bitwise Q8 E2 (3/3 csv) | step mismatch sum -30.9 / -27.2 / -19.0 kcal/mol (Etot -33.5 / -32.2 / -22.2); in the call after the undo -30.0 / -26.2 / -18.3 (median -0.33 / -0.31 / -0.29 per undo, n = 123 / 100 / 82); undo call -1.8 / -1.8 / -0.5; all other calls +0.7 / +1.0 / -0.4 |
| SURFJUMP=2 (1 ps, 3 runs, 104 calls after an undo) | frozen state = real call at x_N+1 within 4e-5 kcal/mol (102 of 104 exactly 0), probe twice: 0 in 104 |
| experiment: Phase-2 solve forced in the undo call (5 ps, the fix's mechanism) | Etot -4.2 / -6.6 / -5.8 kcal/mol (Q8 E2 -33.5 / -32.2 / -22.2), 305 undos; per undo row 0 median +0.0000, row +1 median +0.0019 |
| SURFJUMP=3 path probe (s43, 1 ps, 37 undos) | the frozen state re-solved at x_N lies 0 to 0.27 kcal/mol below the energy the undo call returned (24 of 37 below -0.01), all of it Coulomb (37 of 37) |

Mechanism (code): the undo regenerates the slot with `generateGFNFFParameterSet()`, which stores its set-up Phase-2
charges in `m_charges` and marks them current for this geometry (`m_last_eeq_geometry`). `prepareCNAndEEQ()` of the
same call then skips the step's own solve (`eeq_charges_current`), so the undo call returns energy and gradient with
charges of another charge model (not the solution, no Hellmann-Feynman); the next call solves again. The loss is the
work of that one wrong force. FD gate of the assembled surface at undo calls (water27-ohm-h2o6, ensemble, 800 K):
switch off 2.6e-3 to 3.3e-3 Eh/A in 5 of 6 calls (the sixth, with a transition still in flight, 3.6e-8), switch on
2.4e-8 to 4.0e-8 (6 of 6).

## 2. Fix

`react_undo_energy_consistent` true: after a regeneration of the react slot inside the scan (undo in
`finishTransition`, begin/swap in `rebuildReactiveTopology`, fading-well regeneration in `removeOrphanFadingWells`)
`m_last_eeq_geometry` is cleared, so the call solves its own Phase-2 charges. Chosen over an undo in place because it
is one line per regeneration and leaves the regenerated state untouched; no new member (read from the JSON:
`GFNFF::reactUndoEnergyConsistent()`), plugin ABI unchanged (43); GPU wrapper: counted CPU fallback. Fallback literal =
PARAM default (`check_gfnff_fallbacks.py`: 367 literals, 0 differences).

## 3. Acceptance (criteria fixed before the runs)

| | criterion | measured (n) | met |
|---|---|---|---|
| A1 | NVE median drift >= -2.11 kcal/mol/ps (Q8 protocol, ensemble on) | **-2.54** (n = 6; w/o Cl-O runs -4.11, n = 4); Q8 E0 -6.33 | **no** |
| A2 | per undo: median abs row 0 and row +1 < 0.01 kcal/mol | row 0 median -0.0025 (mean -0.063), row +1 median +0.0013 (mean +0.0007), 949 undo rows in 4 runs; Q8 E0: median -0.0006 / -0.0044, mean -0.060 / -0.049 | median: yes; the criterion is already met by E0, the means show row +1 removed and row 0 unchanged |
| A3 | undo count within 30 % of Q8 E0 | median 244 vs 265 (0.92), sum 2593 vs 1893 (Cl-O run with 1469) | yes |
| A4 | NVT 2000 K, 2 ps, 3 seeds per cluster: 0 collapses; dE_jump sums not worse | **1 of 6**: cl_w30 s42 stops at 1.705 ps on the variant guard (258 > `react_frag_variant_limit` 256, Tmax 2003 K, 129 Cl-O formations vs 14 off); off arm 0 of 6. Sum dE_jump off +55.0 / on +176.2 kcal/mol (h3o -37.0 / -18.8, cl +92.0 / +195.0); sum abs 947 / 612 | **no** |
| A5 | `cli_simplemd_18` slope with the switch (report only) | b2 + switch 2.85e-3 Eh/ps (b2 without 2.67e-3, limit 9e-4), n = 1 each; gated b0 arm + switch 6.85e-4 = without | reported |
| A6 | 562 GMTKN55 structures bitwise (b2, switch on, no react) | 562 of 562 equal printed energies (`q9_sets.py`, Q8 binary vs new) | yes |
| switch off | bitwise | 9 SP md5 + 2 react MD 250 fs = Q8 binary (`q5_bitwise.py`); Q8 E0 protocol 6/6 Etot rows equal | yes |
| tests | `cli_gfnff_*` (33, incl. new `cli_gfnff_25`), `gfnff_param_fallbacks`, `ctest -L structinv -j8` | pass; structinv 221 of 222 (known `formic_acid...rotate` 3.7e-8) | yes |

Arms without the ensemble (Q8 E2 flags + switch, n = 6): median drift +0.01 (E2 -7.66); h3o -1.17 / -1.86 / -1.24
(E2 -7.44 / -6.52 / -4.37); cl_w30 +5.40 / +53.03 / +1.19 (5, 82, 0 Cl-O formations; E2 -14.25 / -11.29 / -7.88).

## 4. What is left: the row 0 channel (ensemble arm)

Surface jump per class with the switch on (SURFJUMP=1, h3o_w30, n = 3, 5 ps): undo calls -38.9 of Etot -49.0
kcal/mol, by term bond -27.8, hbond -18.9, rest (variants) +6.7; begin, complete and HB refresh calls 0.00.

- **Bond term**: in 37 of 59 undo events (h3o_w30 s42, 1 ps) the corner the undo returns to carries a fading-well copy
  (`rev_fading`) of the undone pair that the regenerated slot does not have; these 37 events hold all of the bond part
  (dE -3.26, bond -3.94 kcal/mol), the other 22 dE -0.32 (HB). All undone formations were tight with `well_blend`, w
  0.91 at the undo. How the copy entered the stored corner is not traced. Putting it back into `m_rev_fading` (tried,
  removed) made the next begin of the same pair jump +299 kcal/mol (1 ps, n = 1): a fading pair re-forms on the bo3
  window, whose start lies at w 0.9 for an O-H pair at H-bond distance.
- **HB term**: the stored corners keep the HB/XB lists of their creation during a flight. Keeping the returned corner's
  lists at the undo (tried, removed) moved the HB part from the undo (-18.9 -> -4.0) to the next re-detection (-12.4,
  n = 3): the lists of stored corners go stale, the undo only reveals it.

Both need a state of the stored corners that stays the state of their topology (an undo in place plus corner HB lists
refreshed during a flight); not built.

## 5. A5, A6

- A5: the protocol of `cli_simplemd_18` (H2 bath, 7000 K, dt 0.015625 fs, 2.5 ps) run through its `REV_EXTRA` hook:
  `-gfnff.rev_preset b2 -gfnff.react_undo_energy_consistent true` slope +2.846e-3 +- 4.6e-4 Eh/ps (1227 rebuilds),
  b2 without the switch +2.667e-3 +- 4.9e-4 (1227), gated b0 arm with the switch +6.851e-4 (286) = without; n = 1 each,
  the difference b2 on/off is inside the fit error. The test fails today on its gfnff arm too (slope 5.64e-6 > 2e-6
  Eh/ps, the same with the Q8 binary): not caused by this change, not adjusted.
- A6: 562 structures (PX13, WCPT18, PA26, PArel, AHB21, W4-11, BH76, G21EA, G21IP), b2 on the Q8 binary against b2 +
  switch on the new binary: 562 equal, 0 failed; rules A/B untouched (the switch acts in react mode only).

## 6. Side findings

- **The Q7/Q8 NVE runs did not run at dt 0.125 fs**: the restart file `start.json` (MD dT 0.25) overrides
  `-md.time_step`; every md.log warns "react MD at time_step 0.2500 fs" and has one data row per 0.25 fs call (Q8 E0,
  Q7 `nve`, `nve_dt0.0625`, `nve_dt0.25` alike). The Q7/Q8 dt series (0.25 / 0.125 / 0.0625) therefore compared three
  runs at 0.25 fs, and "row +1 = 2 steps" in Q8 is one step. The conclusion "not integration error" is not supported by
  that series; this report does not rely on it (WORKCHECK and the FD gate are dt-free).
- **FD error at the begin call** (any transition, switch on or off, water27-ohm-h2o6): 7.3e-6 to 1.2e-5 Eh/A in the call
  that begins a formation (4 of 4), 2.3e-8 to 4.3e-8 one or three calls later (8 of 8). Not caused or fixed by the switch.

## 7. Limits and counter-questions

- 2 clusters, 3 seeds, 5 ps NVE / 2 ps NVT; n = 6 per arm; the A1 margin (-2.54 vs -2.11) is inside the seed spread
  (-6.26 to +2.60).
- Which measurement would refute the row +1 cause? A WORKCHECK of the fixed run still showing the call-after-undo
  mismatch: not seen (X2 experiment, same code path: -0.19 / -0.07 / -0.03 kcal/mol over 76-124 undos; row +1 median
  +0.0019 per undo, n = 300).
- Which would refute the row 0 attribution? A bond-term undo jump in events without the fading-copy mismatch: 0.00 in
  22 of 22 (n = 1 run, 1 ps).
- The switch also acts at begin and fading-well regenerations; the energetic effect there was not separated.
- More Cl-O formations with the switch in 2 of 3 cl_w30 NVT runs (129 / 79 vs 14 / 37), n = 3, not explained.
- GPU path, larger systems, other chemistry not tested.

## 8. Cause: stale read of the EEQ distances, fixed in the large-systems branch (Dec 19, 2026, Q47)

The undo defect of section 1 was a stale read: the slot regeneration inside `Calculation()` ran before
`computeSharedDistances()`, so its set-up Phase-2 solve took r_ij of the previous step from the shared distance
buffer, and those charges were then used as the call's charges. Since the merge of feature/gfnff-large-systems
(d52c6bcd) the Phase-2 EEQ computes r_ij inline from the current geometry. Undo-call FD error without
`react_undo_energy_consistent` (protocol of ctest `cli_gfnff_25`, seeds 42-44, 6 calls each): 2.3e-8 to 4.8e-8 Eh/A
(18 of 18); the old read (`-gfnff.eeq_matrix_rebuild_eps_bohr 1e-300`) gives 1.9e-3 to 5.0e-3 Eh/A in 15 of 18 calls.
With the switch on the values equal those with it off, bit for bit, in all 18. Details:
[REV_GFNFF_Q47_DEV_PARAMS_REACT_REMEASURE_2026-12-19.md](REV_GFNFF_Q47_DEV_PARAMS_REACT_REMEASURE_2026-12-19.md).
