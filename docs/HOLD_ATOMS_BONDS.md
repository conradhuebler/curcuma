# Held atoms and held bond lengths (`-hold_atoms`, `-hold_bonds`)

AI-generated (Dec 2026), machine-tested only (`test_md_hold`, `cli_simplemd_17_hold_atoms_bonds`; butane, GFN-FF); human production testing pending.

## Grammar (shared by `-md` and `-opt`, `src/capabilities/hold_selection.h`)

- `hold_atoms`: `none` (default), `heavy` (every atom except H), `hydrogens`, or a one-based selection in the `FragString2Indicies` grammar: `3`, `1:20`, `F2` (fragment 2), `-1` (all), comma separated (`1:4,7,F3`). Unlike other selections, an unknown token or an atom outside the molecule stops the run.
- `hold_bonds`: one-based pairs `i-j`, comma separated (`8-11,1-2`). The pair need not be bonded.
- API: `SimpleMD::setHeldAtoms(indices)`, `SimpleMD::setHeldBonds(pairs)` (0-based, before `Initialise()`, added to the parameters).

## What is exact and what is not

- A **held atom** keeps all three coordinates. This is exact in MD and in the optimiser: in MD the atom gets an infinite mass (inverse mass 0), so every position update adds exactly 0.0; in the optimiser its gradient components are zeroed.
- A **bond length** is one function of six coordinates, d = |r_i - r_j|. Zeroing gradient components cannot hold it; only a constraint on d itself (a Lagrange multiplier) or a restraint energy on d can.
  - **MD**: `hold_bonds` adds a RATTLE constraint d = d0 for each pair (SHAKE position stage, RATTLE velocity stage; Ryckaert, Ciccotti, Berendsen, J. Comput. Phys. 23, 327 (1977); Andersen, J. Comput. Phys. 52, 24 (1983)). It is exact to the RATTLE tolerance `rattle_tol_12` on |d^2 - d0^2| (default 1e-4 A^2, i.e. about 5e-5 A on a 1 A bond).
  - **Opt**: `hold_bonds` adds a harmonic distance restraint E = 1/2 k (d - d0)^2 with k = `hold_bond_force` (default 10 Eh/A^2; a C-C bond itself is about 0.7). It is a stiff spring, not a constraint: under a force F along the bond it gives by about F/k. The restraint energy is added to the energy, so line searches see it. The target d0 is taken at the first `InitializeOptimization()` of the driver and kept through `ReinitializeKeepCalculator()` restarts. An exact projected-gradient constraint in the optimiser is not implemented.
  - **ANCOpt and stiff springs**: ANCOpt has no line search and caps its model-Hessian eigenvalues (as xtb); with k = 100 Eh/A^2 its first step overshoots along the bond and the driver's `max_energy_rise` guard ends the run at the start structure (no iteration, measured on butane). k = 10 works; for stiffer springs use `-optimizer lbfgspp` (or the native `lbfgs`).

## Changing the hold during a run (Dec 2026)

- `SimpleMD::changeHolds(atoms, bonds, &error)` replaces both lists (0-based, complete) between two `step()` calls (used by qurcuma's click-to-hold). A newly held atom gets inverse mass 0, velocity 0 and gradient 0; a released atom gets its mass back and starts at rest; the RATTLE list is the topology list of `-rattle 1/2` (unfiltered copy from `Initialise()`) plus the held bonds, a bond held before keeps its target, a new one is held at its current length; then the RATTLE velocity stage removes the relative velocity along every constraint; the integrator switches Verlet/RATTLE without `-rattle`; DOF and thermal regions are recounted, Ekin and T recomputed.
- Energy: the kinetic energy taken away (zeroed velocities plus the velocity along new constraints) leaves the system; `lastHoldChangeEkin()` reports it, and E_pot + E_kin drops by exactly that amount (positions do not change). Nose-Hoover chain masses Q keep their start value.
- Refused (state unchanged): indices outside the molecule, every atom held, held bonds with `topology_mode=react` or with `compute_pressure`/barostat (without `-rattle`), held atoms with a barostat.
- Optimiser: `OptimizerDriver::setHeldBonds(pairs, molecule)` replaces the `hold_bonds` springs between two optimisations (before `ReinitializeKeepCalculator()`); a spring held before keeps its first target, a new one starts at its length in `molecule`; the restraints of the configuration stay. Held atoms are changed with `setConstraints()`.
- Measured (`test_md_hold` section 8, butane, GFN-FF, CSVR 300 K): C1, C5 held after 2000 free steps: removed Ekin = 1/2 m v^2 of the two atoms (2.75e-3 Eh, agreement < 1e-12), DOF 36 -> 35, both atoms bitwise in place for 4000 steps; C8-C11 added: DOF 34, r.v = 0 on the new constraint, max |d - d0| = 3.3e-5 A over 20000 steps, <T> = 296.1 +- 10.5 K; release: DOF 36, the atom moves again. NVE: E drops by exactly the reported Ekin (3.16e-3 Eh), drift afterwards 2.4e-5 Eh over 5 ps. Optimiser (lbfgspp, ancopt, native lbfgs, diis): hold set before a restart keeps the stretched bond within 0.009 A and atoms 1, 5 bitwise; released before the next restart, the bond relaxes to 1.521-1.522 A.

## Optimiser fixes found on the way (native `lbfgs`/`diis`, Dec 2026)

- `NativeOptimizerAdapter` set the per-coordinate constraint vector before `LBFGS::initialize()`, which reset it: the native solvers never held an atom (held atoms moved 0.35 A in qurcuma's interactive optimisation). `initialize()` now runs first.
- `LBFGS::getEnergyGradient()` read that 3N vector per atom (`m_constraints[i]` for atom i), freezing the wrong coordinates.
- The first backtracking step compared against the energy before any evaluation (0), so it accepted a unit step uphill; with a spring this raised the energy by 0.2 Eh and the run ended at the start. The reference is now the energy at the start point.
- The native solvers evaluate the method themselves and ignored the driver's restraints (`distance_restraints`, `dihedral_restraints`, `hold_bonds`); they now get them through `LBFGS::bindExtraEnergy`.
- DIIS extrapolation kept sum c_i = 1 only to the solver accuracy (condition numbers up to 1e12 accepted) and moved held coordinates by 2-3e-4 A; held coordinates are now copied back.

## MD details (`SimpleMD`)

- Held atoms: zero velocity from the start (not drawn from Maxwell-Boltzmann; restart velocities are zeroed too), gradient rows zeroed after every force evaluation, so walls, grab forces, RMSD-MTD and PLUMED biases do nothing to them. They have no kinetic energy, so Ekin, T and the conserved Epot + Ekin only contain mobile atoms.
- Degrees of freedom: 3 (N - N_held) - n_constraints - rotational modes. RATTLE pairs between two held atoms are dropped (they cannot change) and count nothing; a pair with one held atom counts one.
- COM/rotation removal (`remove_com_mode` > 0): with held atoms neither the total momentum nor the angular momentum about the COM is conserved; the potential conserves the angular momentum about the held point (one held atom: 3 modes, 2 if every other atom is on one line with it) or the held axis (collinear held atoms: 1 mode), and only that rotation is removed and subtracted. Three or more non-collinear held atoms: nothing is removed. A periodic energy: nothing. Fragments without held atoms are not treated separately (mode 2/3 behave like mode 1 with held atoms).
- Thermostats: Berendsen, CSVR and Nose-Hoover scale velocities (held stay 0) with the reduced DOF; Andersen skips held atoms; thermal regions leave them out of every region and of the default region.
- Wraps (cell, `wall_potential pbc`) never move a fragment that contains a held atom. A barostat is refused with held atoms (it scales every position).
- `hold_bonds` selects the RATTLE integrator also with `-rattle 0` (only the listed pairs) and is added to the `-rattle 1/2` list without duplicates. Refused with `gfnff topology_mode=react` (as `-rattle`) and with `compute_pressure` (constraint virial missing).
- Restart files keep their format; on a restart the hold comes from the parameters, held bonds at the restart geometry's length unless the file lists them.

## Measured (`test_md_hold`, butane anti, GFN-FF, dt 0.5 fs, Dec 9, 2026)

| Check | Result |
|---|---|
| C1, C5 held, 4000 steps, csvr/berendsen/andersen/nosehover/none | max displacement 0 (bitwise), max velocity 0, max gradient row 0 for every thermostat |
| DOF (`remove_com_mode` 1) | 2 collinear held: 35 = 3x12 - 1; 1 held: 36 = 3x13 - 3; 3 non-collinear held: 33; mode 0, 1 held: 39; no hold: 36 (unchanged) |
| CSVR 300 K, 40000 steps | 1 held atom: <T> = 307.5 +- 7.3 K; 3 held atoms: 306.3 +- 9.6 K (5-block standard errors) |
| NVE 10000 steps | no hold: span 1.84e-4 Eh, drift 1.01e-4 Eh; C1, C5 held: span 1.34e-4 Eh, drift 7.5e-5 Eh |
| `hold_bonds 8-11`, CSVR, 20000 steps | max |d - d0| = 3.2e-5 A, DOF 35, <T> = 319.3 +- 11.9 K |
| C1 held + bonds 1-2, 8-11 | max |d - d0| = 4.6e-5 A, held atom bitwise in place, DOF 34 |
| NVE, `hold_bonds 8-11`, 10000 steps | drift 4.3e-6 Eh |
| `-opt`, C8-C11 stretched by 0.1 A (1.6565 A), free optimum 1.521 A | deviation at k = 10 / k = 100: lbfgspp -0.0084 / -0.0009 A; ancopt -0.0085 / no step (see above); native lbfgs -0.0084 / -0.0009 A; diis -0.0088 / -0.0009 A (deviation ~ 1/k) |
| `-opt -hold_atoms 1,5` | held atoms bitwise in place for lbfgspp, ancopt, native lbfgs, diis |
| one optimiser, 5 `ReinitializeKeepCalculator` restarts, k = 10 + atoms 1,5 | every solver within 0.0088 A of the first target, held atoms bitwise in place |

## Not tested

- Systems other than butane; the native RFO solver; GPU energies; periodic cells (wrap exclusion, DOF 0 rotation modes) and the container wrap; restarts with held atoms; PLUMED and RMSD-MTD runs with held atoms (only reasoned: their forces act through the gradient, which is zeroed); dihedral restraints through the native solvers (the hook passes them, only distance restraints were run); thermal regions with held atoms; NEB-MD and ConfSearch (they never set a hold).
- The Andersen run (two held atoms) reached only <T> = 166 K over 2 ps at the default probability; not compared with a run without held atoms and not checked further.
