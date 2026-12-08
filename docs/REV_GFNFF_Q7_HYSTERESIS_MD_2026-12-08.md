# RWP-Q Q7: is the history dependence of the carried react surface an energy pump in MD? (Dec 8, 2026)

🤖 AI-generated, ⚙️ machine-measured only, human review pending. Measurement only: no code changed, nothing built, no
ORCA. Binary `release_m/curcuma` (md5 `8ff8fe9a5c556f048ae91f610c98c065`, built Dec 8 00:13, the binary of Q6; banner
`355ab408`, HEAD `16f16cd4`, `src/` clean). Scripts `test_cases/revgfnff_q7/` (`q7_md.py` runs, `q7_analyze.py` metrics,
`q7_report.py` tables, `q7_evlog.py` event attribution); raw data `runs/` (67 runs, all exit 0; arm-1 trajectories gzipped),
`q7_results.json`, `report_main.txt`, `evlog_report.txt`. Question from Q6
([REV_GFNFF_Q6_BOND_DETECTION_2026-12-08.md](REV_GFNFF_Q6_BOND_DETECTION_2026-12-08.md)): a forward/back proton round trip
leaves the start geometry 13.7-48.7 kcal/mol higher (6 of 7 systems); does that pump energy in react MD?

## Protocol (fixed before the runs)

Protocol of Q5 A6 ([REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md](REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md)):
`-method revgfnff` (preset b2) `-gfnff.topology_mode react -gfnff.react_frag_charge_ensemble true
-gfnff.react_frag_proton_assign true -gfnff.cache_topology false -gfnff.disp_c6_fused false -md.rev_dt_cap 0`, 1 thread,
harmonic spheric wall (centroid radius + 2 A, wall_temp 3000). Structures cl_w30 (Cl- + 30 H2O, charge -1) and h3o_w30
(H3O+ + 30 H2O, +1) of the S12 campaign (scratchpad `s12/structs7`, md5 identical in s10/s11/s12; copied to
`test_cases/revgfnff_q7/structs/`, untracked, not in the structure library). The task named `chloride-water.*` and
`hydronium-water.*` and in the same sentence the Q5 clusters; the Q5 clusters were used.

- **Arm 1** NVT csvr 10 fs, dt 0.25 fs, 2 ps, 600/800/1000 K, seeds 42-44 (n = 18), a frame every step (Epot in the comment).
  Exchange = change of the nearest heavy atom of an H; return event = segments A -> B -> A; metric dE = Epot(first frame
  after the return in the bin of (r_HA - r_HB) (0.05 A) of the last frame before leaving) - Epot(that frame).
- **Arm 2** NVT 1 ps at 800 K (react), then 5 ps NVE from that state (restart file, thermostat none), dt 0.125 fs, csv row
  every 0.25 fs; react arm and control `-gfnff.topology_mode constant` (`static` is not a mode name: it falls back to
  `constant` with a warning). Drift = slope of a linear fit of Etot (incl. wall) over time.
- **Arm 3** dE_jump of the `REACT rebuild` lines (react_quality.py parse), count |dE_jump| > 20 kcal/mol.
- Criteria: pump if (i) median dE > +5 kcal/mol at n >= 10 events AND (ii) |NVE drift| react > 3x control at equal
  exchange count.

## Result against the criteria

| criterion | measured | met |
|---|---|---|
| (i) hysteresis at a proton return | **0 return events** in 18 NVT runs (36 ps); 1 exchange in total (cl_w30 1000 K s44: H58 O56 -> Cl1 at 321 fs, no return); 0 exchanges in 9 h3o_w30 runs (closest approach r2 - r1 = 0.17 A, 1000 K s42) | no (n = 0 < 10: not evaluable, not refuted) |
| (ii) NVE drift react > 3x control, equal exchanges | pairs with 0/0 exchanges: cl s42 5.3x, cl s43 5.5x, h3o s44 34.9x (3 of 3); unequal pairs cl s44 40x (38/0), h3o s43 16x (9/0), h3o s42 0.4x (2/0, control has spikes) | yes |
| arm 3: dE_jump > 20 kcal/mol (NVT) | 0 of 5226 rebuilds in 18 runs; max 14.3 kcal/mol | |

Pre-registered verdict: **only (ii): drift from another source than the proton exchange** (it occurs in runs with zero
exchanges). It is **not a pump**: in 5 of 6 react NVE runs the total energy falls; the one rise comes from Cl-O chemistry.

## Arm 2 (n = 6 pairs, kcal/mol/ps; Etot end - start in kcal/mol over 5 ps)

| system, seed | react drift | react dEtot | exchanges | rebuilds | sum dE_jump | control drift (w/o rows > 10) | control dEtot |
|---|---|---|---|---|---|---|---|
| cl_w30 42 | -6.37 | -29.5 | 0 | 594 | -10.0 | -1.19 (-1.19) | -4.2 |
| cl_w30 43 | -7.64 | -30.6 | 0 | 460 | -14.9 | -1.39 (-1.39) | -3.7 |
| cl_w30 44 | **+37.99** | +115.7 | 38 | 1525 | +82.9 (4 > 20 kcal/mol, max 80.2) | -0.94 (-0.94) | -3.8 |
| h3o_w30 42 | -6.30 | -29.8 | 2 | 1351 | -20.8 | +14.56 (-1.48) | +63.5 |
| h3o_w30 43 | -6.83 | -30.3 | 9 | 1350 | -13.1 | +0.42 (-2.25) | +10.5 |
| h3o_w30 44 | -4.69 | -20.6 | 0 | 566 | -17.1 | +0.13 (-0.97) | +2.1 |

- **Not integration error** (diagnostic, added after the main runs): the same react NVE from the same states at dt 0.25 /
  0.125 / 0.0625 fs gives median drift -6.5 / -6.3 / -4.6 kcal/mol/ps (n = 6 each; range at 0.0625: -8.4 to -3.2, plus
  +7.2 in a run with Cl-O chemistry). A factor 16 in dt^2 leaves it in place; an integrator error would shrink.
- **Where the energy goes**: Etot changes almost only within +-1 fs of logged `REACT bond broken` events (dt 0.125, the 5
  falling runs: -17.2 to -30.5 inside, -0.1 to -6.9 elsewhere, of which about -1.3 kcal/mol/ps is the control's own
  drift). The logged dE_jump sum is negative in 16 of 18 react NVE runs (-8 to -26 kcal/mol per 5 ps) and in 18 of 18 NVT
  runs (-1.6 to -29.1 per 2 ps), i.e. every NVT run lost energy at rebuilds that the thermostat replaced. Estimated effect
  in NVE: -6 kcal/mol/ps is about -11 K/ps for 94 atoms.
- **Event kinds** (replay of h3o_w30 s43 with `CURCUMA_REACT_EVENTLOG=1`, 1 ps, Etot rows bitwise equal to the main run
  4000 of 4001): 107 `begin_form` (Etot sum -1.09), 54 `demote_form_undone` (-1.06), 48 `revert_form_undone` (-4.18), no
  `begin_break`. Every `bond broken` line in these clusters is an undone formation of an X-H contact; react bonds form at
  H...O 1.605 A and Cl...H 2.165 A (median r at formation, n = 523 / 301), i.e. at ordinary hydrogen-bond distances of
  a charged cluster, 200-1500 times per run. The largest single step (-3.67 kcal/mol at 956.75 fs) is a
  `revert_form_undone` H4-O32 with a logged dE_jump of -15.2 kJ/mol (its term columns do not add up to the total:
  Coulomb +52.6, HB -10.9, bond -3.7 kJ/mol; not resolved, n = 1).

## Supplementary S1/S2 (defined after arm 1 showed no exchanges; not criteria)

Epot(post) - Epot(pre) at the same r_XH bin for X-H contacts: S1 = at each react formation event, post = first outward
pass >= 1 fs later; S2 = the same at every geometric inward crossing of the formation distance, in react and in the
constant control (arm 1c, 18 NVT runs, otherwise identical). Ref = same time lag at random times of the run.

| metric, system | react n / median / ref | constant n / median / ref |
|---|---|---|
| S1 cl_w30 | 1353 / +1.43 / +0.38 | - |
| S1 h3o_w30 | 1105 / +1.57 / +0.53 | - |
| S2 cl_w30 | 1644 / +1.37 / +0.33 | 1540 / +0.73 / +0.57 |
| S2 h3o_w30 | 2929 / +0.52 / +0.45 | 1710 / +1.14 / +0.84 |

About 1 kcal/mol above the reference in S1, mixed in S2 (react above control for cl_w30, below for h3o_w30): no
hysteresis of the size of Q6 (13.7-48.7) at contact round trips in thermal MD, and far below the +5 threshold.

## Cause, sketch only (nothing built; (i) is not met, so this is the drift of (ii))

Energy leaves at the undo of formations (`revert_form_undone`, `demote_form_undone`), not at proton exchange: a
formation begun at bo2 0.1 (1.611x) is undone below rev_tr_begin 0.02 with a nonzero measured jump. Code places to look:
the formation/revert decisions of the react scan (`gfnff_method.cpp` ~3579-3640, `rev_bo2_form`, `rev_tr_begin`), the
rebuild at an undo (`jump_tag` ~4586) and its term decomposition, `react_check_every` 5 (the undo is seen up to 4 calls
late), and the charge-variant plan of `react_frag_charge_ensemble` (Coulomb dominates the one decomposed event). Which
of these carries the jump is not measured. A test: the event-log replay with `-gfnff.react_check_every 1`, and with
`react_frag_charge_ensemble false`, comparing the sum of dE_jump at undo events.

## Side findings

- **Control arm has its own steps**: all 3 h3o_w30 `constant` NVE runs show +150 to +171 kcal/mol Epot spikes lasting 1-4 fs
  (0 of 3 cl_w30); in the two inspected, a hydronium O-H had just stretched to 1.24-1.25 A (the pass-1 H-O threshold).
  Hypothesis: a geometric fragment/charge re-perception in constant mode; not checked in the code. Without rows > 10
  kcal/mol the control drifts -0.94 to -2.25 kcal/mol/ps (n = 6), itself nonzero; its dt dependence was not measured.
- **Cl-O bond formation and water dissociation** in cl_w30: `REACT bond formed: Cl1-O..` in 10 of 21 cl_w30 react runs
  (600-1000 K, all arms); in arm 1 1000 K s44 an H atom leaves its O (4-6 A from any heavy atom). Both positive-drift runs (cl s44
  dt 0.125: +116 kcal/mol, cl s42 dt 0.0625: +54 dE_jump) contain it, with jumps up to 80 kcal/mol; 4 other runs with
  Cl-O formation drift negative.
- **No proton hopping**: H3O+ keeps its three protons on O1 in 9 of 9 NVT runs (2 ps); in NVE (5 ps) 0, 2 and 9
  exchanges - Grotthuss transfer is rare or absent in react revgfnff on this time scale.

## Limits and counter-questions

- 2 systems, one cluster each, 2 ps NVT / 5 ps NVE, 3 seeds; n = 6 NVE pairs; thermostat influence not separated (NVT
  only through the dE_jump sums). The return-event metric could not be applied (n = 0); a system with frequent exchanges
  (e.g. H5O2+ in a small cluster, or higher T) is needed for (i).
- S1/S2 and the dt series were defined after seeing arm 1 and arm 2; they are diagnostics, not criteria.
- What would refute "sink, not pump"? A react NVE run with a positive drift without Cl-O or other bond chemistry, or a
  return-event median > +5 kcal/mol in a system with exchanges. Neither seen (16 of 18 react NVE runs negative over all three dt,
  the 2 positive ones with Cl-O chemistry; 0 return events).
- The energy loss is a non-conservation of the react surface in time at fixed geometry; whether it biases populations
  (e.g. H-bond contacts kept short by a thermostat that refills them) is not measured.

**Correction (Dec 9, 2026, found in Q9):** the NVE runs of Q7/Q8 ran at a time step of 0.25 fs, not 0.125 fs: the restart file dT overrides `-md.time_step` (log "time_step 0.2500 fs"). The Q7 dt series (0.25 / 0.125 / 0.0625) therefore all ran at 0.25 fs, so the statement "not integration error" is unsupported by it; the Q8/Q9 cause analysis (stale charges in the undo call, see REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md) does not depend on dt.
