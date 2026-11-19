# revgfnff react MD: NaN from a non-representable topology (Nov 19, 2026)

🤖 AI-generated, ⚙️ machine-tested. Human production testing pending.

## Finding

Campaign `md_combined` (4500 runs, 10 clusters, 2000 K, `-md.rev_dt_cap 0`) had two NaN cells. Both reproduce
bitwise (2 runs each, `release_cuda2` and an own build of `0a271d7b`): fa2 (formamide dimer) arm M2 r3 at 13913.5 fs,
NH3...H2O arm M6 r0 at 12064.75 fs, each in the step of a react event.

First non-finite quantity (env-gated trace, not committed): the repulsion kernel, both lists, parameter
`alpha_n = sqrt(repan_i (1 + q_i qrepscal) fn_i * repan_j (1 + q_j qrepscal) fn_j) ff` (gfnff_ini.f90,
`generateRepulsionPairsNative`). With qrepscal 0.348 it is undefined for a Phase-1 charge q < -2.874.

| case | evaluated topology | Phase-1 charges | Phase-1 Coulomb block |
|---|---|---|---|
| fa2 M2 r3 | stage-1b corner 8 of 16 (4 transitions in flight): H5, H8, H9 each bonded to N3 and N4 | N +6.40, H -3.76 | indefinite, lmin -1.5e-2 |
| nh3 M6 r0 | slot after `O1-H7 formed`: H3, H5, H7 each bonded to O1 and N4 | N4 -3.14, O1 -2.21 | lmin +2.0e-2 |

The corner weight was > 0 in the main call (skipping weight-0 corners was tried and does not remove the NaN).
Energy and gradient are both NaN; no stale state was involved (charges, CN and geometry finite, n = 2 cases).

## Fix

`GFNFF::reactParameterSetDefect()` checks a react parameter set (slot in `rebuildReactiveTopology`, each new corner in
`prepareTransitionCorners`): Phase-1 charges inside q > -1/qrepscal, repulsion/bond/angle parameters finite. A set
outside is not adopted; the existing rollback keeps the previous topology and the change is re-detected at the next
scan. The rollback of `rebuildReactiveTopology` now also cuts the corner bookkeeping back (the exception path left it
one transition ahead). A set inside the domain is untouched.

## Checks

- 16 structures x gfnff/revgfnff, `-sp -dump_gradient`, 1 thread: 32/32 md5-equal to the unmodified build and to
  `release_cuda3`; with all opt-in switches (M6) 32/32 equal.
- React MD, 3 arms (M1, M2, M6) x 10 systems x 2 replicates, 2000 K, dt 0.25: 59/60 trajectories equal to the
  unmodified build (columns 1-9); the one that differs is the NaN case (24 refused topologies, no NaN).
- The four campaign NaN cases (dt 0.25, 0.125, 0.0625) run 20 ps without NaN; mean T after 14 ps 1918-2055 K.
- With the shipped cap (0.03125 fs at 2000 K) the unmodified binary gives NaN in 3 of 12 runs of the two cells
  (fa2 M2 r2, r4; nh3 M6 r0; the NaN trap names the repulsion term in r2 and nh3 r0, no term in r4, as for a corner);
  with the fix 0/12 NaN (refused topologies 3732, 68, 141), fa2 M2 r4 still heats to > 1e7 K (it was at 21000 K before
  its NaN; separate problem). Default switches (M1) with the cap, same cells: 0/12 runs with a refused topology.
- Test `cli_simplemd_23_gfnff_rev_react_nan` (restart 9 steps before the event, < 1 s): fails before, passes after.

## Open

- A Phase-1 Coulomb block that is indefinite but gives charges inside the domain (fa2 M2 r3: 36 of 8690 solves from
  11.73 ps on) is still adopted; whether it drives the 13.88 ps heating is not shown (n = 1; refusing it as well gave
  Tmax 5315 instead of 18039 K, but the trajectory diverged at the first refusal).
- Explosion M6 fa2 dt 0.0625 r0 (1e7 K at 14.374 ps): no refused topology; gradient spike 1.5e3 Eh/Bohr on C2 in the
  dihedral (8.3e2) and inversion terms at finite energy. Not root-caused.
- Not tested: other systems, charged/solvated/periodic systems, ROCm, runs longer than 20 ps, GPU react MD.
