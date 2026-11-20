# revgfnff react MD: silent energy jump at the removal of a dropped fading well (Nov 19, 2026)

🤖 AI-generated, ⚙️ machine-tested. Human production testing pending. Follows
[REV_GFNFF_REACT_HEAT_2026-11-19.md](REV_GFNFF_REACT_HEAT_2026-11-19.md) ("Open"); fading wells:
[REV_GFNFF_STAGE1.md](REV_GFNFF_STAGE1.md) "Fading-well weight". fa2 = S22 formamide dimer, 2000 K, arm M2 = `rev_well_form
strength` + the K2/PT switches of the md_combined campaign, `-md.rev_dt_cap 0`, CSVR 10 fs, one thread.

## Case (M2, dt 0.0625 fs, replicate r2, with `rev_linear_guard`, `hb_qassist_bounded`, `rev_react_p1_definite`)

- Reproduced bitwise (status rows md5-equal, two runs, and equal to the previous agent's binary): at 16130.5 fs Epot
  goes from -1.707378 to -1.569626 Eh (+361.7 kJ/mol) with no react event; T_max of the run 8890 K.
- Call site: `GFNFF::updateReactiveTopologyIfNeeded()` -> `removeOrphanFadingWells()` (its only caller). The scan had
  dropped the fading well C2-H9 (r 2.606 A, term weight w = 0.000000); the slot carried its copy.
- The function regenerated the whole slot parameter set (`generateGFNFFParameterSet()` at the current geometry).
  Changed parameters: C2-N4 fc -0.2655 -> -0.1830, exponent 0.542 -> 0.519, rabshift -0.149 -> -0.086, fqq 1.047 ->
  1.026, continuous order 1.484 -> 1.299, depth factor 0.881 -> 0.932; C2-O12 fc -0.3758 -> -0.2673, order 1.856 ->
  1.905; the Phase-1 charges with them. Jump by term: bond +331.9, angle -68.5, Coulomb +105.0, torsion -3.1,
  non-bonded repulsion -3.0 kJ/mol (sum +362.2).
- Why: the bond graph is unchanged by the drop (the copy is not a topology bond), but the regeneration re-perceives
  geometry-dependent topology. C2 has two partners (N4, O12); its hybridisation follows the N4-C2-O12 angle (sp above
  150 degrees, sp2 below; `gfnff_ini.f90`, GEODEP in `gfnff_method.cpp`). The slot was generated at the revert of the
  C2-H9 formation (16073.2 fs) at 163.1 degrees (sp); at the removal the angle was 129.8 degrees (sp2).
- Second jump in the same run: +258.6 kJ/mol (orphan H8-O12, w = 0): N4 with two partners, C2-N4-H9 175.3 degrees at
  the slot generation (sp), 156.0 at the removal (sp2). A third form of the same dependence was found in the test
  set-up: a torsion over an angle beyond 170 degrees is dropped at set-up (-13.1 kJ/mol, torsion term only).

## Why no event is recorded

The jump is measured inside the function, but only printed (`CurcumaLogger::result`), and SimpleMD runs the calculator
one verbosity level below the run, so at `-verbosity 1` nothing appears; no `ReactEvent` is pushed, so no dE_jump and no
rebuild count. md_combined (4517 rows) has no raw logs: runs with a step |dEpot| >= 100 kJ/mol outside an event step
are M0 0, M1 3, M2 6, M3 6, M4 4, M5 4, M6 8, M7 2, M8 2, M9 4 (39). Re-run of those 39 with the c8dbc8d6 + react_heat
binary and a removal trace: 111 removals, all at w = 0; 29 with |dE| > 10 kJ/mol in 16 runs (M2 4/6, M4 3/4, M5 2/4,
M6 7/8; -131 to +368 kJ/mol); M1 2 removals, M3 13, M7 6, none above 10 kJ/mol; M8/M9 (`rev_fading_well_weight
false`) have no removal by construction; plain gfnff (M0) never reaches the function. The other large steps of these
runs are not removals (cases A/B/C of the previous report and dt-0.25 integration error). fa2/meoh2 M1 2000 K
dt 0.25 r0-r5 (n = 12): no removal at all.

## Intent and continuity

Removing the copy is intended (5c); the regeneration was only the convenient way to do it ("same regeneration as the
revert branch"). The removal itself is continuous: every removal with a recorded weight had w < 1e-6 (n = 288 removals in 237 runs). The jump
is the regeneration at a geometry other than the one the slot was generated at, a discontinuity of the parameters as a
function of the geometry (angle thresholds), not of the bond graph.

## Measure (opt-in `-gfnff.rev_fading_remove_in_place`, default false)

- `removeOrphanFadingWells()`: with the switch the orphaned copies are erased in place
  (`FFWorkspace::removeFadingBonds()`, the JSON-export copy of the cached parameter set likewise); no regeneration.
- `removeFadingBonds()` keeps the caches derived from the whole list for the remaining bonds: the well-form parameters
  (`prepareWellForms()` reads the oxygen's partners for the H-O row from the list, the fading copy included; erase
  without this left -13.2 kJ/mol on an O-H well in meoh2) and the HB ring-rule sets. They are re-derived at the next
  regeneration of the slot, whose jump is measured as an event. Read from the JSON (no member: GFNFF layout and plugin
  ABI 17 unchanged).

## Checks

fa2 2000 K, M2 and M6, dt 0.0625/0.125/0.25, r0-r5 (n = 36 per column); removal jumps from a trace of the removal:

| switches | runs T_max > 10000 K | removals | removals with dE > 10 kJ/mol | max dE (kJ/mol) | steps with drift > 10 kJ/mol |
|---|---|---|---|---|---|
| off | 2 | 47 | 2 | +396.0 | 83 |
| `rev_fading_remove_in_place` | 0 | 57 | 0 | < 0.05 | 29 |
| three react_heat switches | 0 | 54 | 3 | +389.0 | 20 |
| three + `rev_fading_remove_in_place` | 0 | 51 | 0 | < 0.05 | 26 |

- The two hot runs with all switches off are cases A and C of the previous report; that they vanish with the switch is
  divergence of the trajectory after an earlier removal, not a cure (17/36 and 14/36 runs are bitwise unchanged).
  Remaining drift steps are integration error at dt 0.25 and the other mechanisms; drift sums at dt 0.25 scatter
  from -143 to +479 kJ/mol in both arms (n = 6).
- The case (M2 r2 dt 0.0625, three switches): T_max 8890 -> 5042 K, drift outside events 651.1 -> 13.2 kJ/mol, removal
  jumps +620.3 -> 0.0 kJ/mol, events 532 -> 282 with sum dE_jump 4526.9 -> 728.2, thermostat -4125.4 -> -577.9 kJ/mol.
  Without the three switches: T_max 5862 -> 6903 K, drift 453.8 -> 32.3 kJ/mol.
- The first version (erase only) left -13.2, -11.4, -9.9, -5.2 kJ/mol at w = 0 (meoh2, fa2); the O-H well row of the
  oxygen that had lost its partner. With the caches kept: 24/24 removals in those runs +0.000 kJ/mol.
- Switch off bitwise: `-sp -dump_gradient` 32/32 md5-equal (16 structures x gfnff/revgfnff, 1 thread) with the switch
  off and on; react MD fa2 M2 dt 0.0625 r0-r5 6/6 with the switch off; M1 fa2/meoh2 2000 K dt 0.25 r0-r5 with the switch
  on 12/12 (no removal occurs).
- FD gate (central differences, all 3N) one step after an in-place removal: fa2 M6 2.7e-6, fa2 M2 2.0e-6 Eh/A (h 1e-3
  A); meoh2 M2 9.2e-5 Eh/A, h-independent (9.07e-5 at 2.5e-4) on a methyl H, also before the removal (7.1e-5, same
  state as without the switch): a pre-existing defect, not of this change.
- GPU: react MD with `-gpu cuda` stays the counted CPU fallback ("revgfnff react topology mode is not implemented on the
  GPU path"), status rows equal to the CPU run.
- `ctest -L "gfnff|rev|charges|structinv"` (CUDA build): 423/427, the four known failures. New test
  `cli_simplemd_25_gfnff_rev_fading_remove` (formamide restart, 10 fs, 0.05 s): jump -13.09 kJ/mol and FAIL with the
  binary before the change, 0.00 and pass with it.

## Not tested

Other systems than fa2/meoh2/acoh2/formamide, charged or solvated systems, periodic cells, ROCm, runs longer than
20 ps, temperatures other than 2000 K, GPU react MD (react takes the counted CPU fallback). The regeneration at
ordinary events has the same geometry dependence; it is measured there (dE_jump) and not changed.

**Default (20.11.2026):** `-method revgfnff` setzt `rev_fading_remove_in_place` bei `topology_mode react` auf true (Preset in `method_factory.cpp`); ein ausdrueckliches Flag gewinnt, plain `gfnff` unveraendert. Begruendung, Zahlen und Vorbehalte (M1 33/36 bitgleich, 3 Abweichungen durch diesen Schalter): [REV_GFNFF_REACT_HEAT_2026-11-19.md](REV_GFNFF_REACT_HEAT_2026-11-19.md) Abschnitt "Default".
