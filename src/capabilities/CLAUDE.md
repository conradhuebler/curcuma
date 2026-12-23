# CLAUDE.md - Capabilities Directory

User-facing commands built on `src/core`: optimisation, MD, conformer search and scan, RMSD, trajectory analysis,
Hessian, docking. Energies and gradients always come from `EnergyCalculator`. Docs: [CONFSEARCH_DUAL_METHOD](../../docs/CONFSEARCH_DUAL_METHOD.md),
[CONFSEARCH_RESTART](../../docs/CONFSEARCH_RESTART.md), [CONFSEARCH_DEVELOPMENT_NOTES](../../docs/CONFSEARCH_DEVELOPMENT_NOTES.md) (detail bullets), [CONFSEARCH_POTENTIAL_REVIEW](../../docs/CONFSEARCH_POTENTIAL_REVIEW.md), [CONFSEARCH_ROADMAP](../../docs/CONFSEARCH_ROADMAP.md), BMT in [../tools/CLAUDE.md](../tools/CLAUDE.md).

## Layout and ownership

- `curcumamethod.*`: `CurcumaMethod` base (scoped logger verbosity, BMT dir, `outputPath()`, `-bak` files); 15 built capability classes derive from it
- `optimizer_driver.*`, `optimizer_factory.*`, `optimizer_interface.*`: `OptimizerDriver` loop, `OptimizerFactory`, `OptimizationDispatcher`; the only `-opt` path
- `lbfgspp_optimizer.*`, `ancopt_optimizer.*`, `native_optimizer_adapters.*`: concrete drivers; native algorithms in [optimisation/](optimisation/CLAUDE.md)
- `rmsd.*` (`RMSDDriver`, strategies in [rmsd/](rmsd/CLAUDE.md)), `confscan.*`, `confsearch.*`, `shared_bias_pool.*`, `simplemd.*`, `analysis*`, `handlers/`, `trajectory*`
- `nebmd.*`, `string_path.*`, `path_cv.*`, `fe_profile.h`, `wham.h`, `z_filter.h`: NEB-MD (CI-NEB, string stage, constrained path-CV mean force, TST rate; AI-generated, machine-tested, ethane/GFN-FF only), [../../docs/NEB_MD.md](../../docs/NEB_MD.md)
- SimpleMD `umbrella_q`/`umbrella_cv`: harmonic umbrella on d(i,j)-d(i,k), d(i,j)+d(k,l) or a signed dihedral via `setExtraPotential`, plain `-md` only, [../../docs/UMBRELLA_Q.md](../../docs/UMBRELLA_Q.md)
- SimpleMD output (AI-generated, machine-tested; human production testing pending): `<basename>.md.csv` per-step status in the BMT dir ([../../docs/MD_CSV_OUTPUT.md](../../docs/MD_CSV_OUTPUT.md)); `Basename.snapshots/`, `Basename.rmsd_mtd/`, `Basename.plumed_files/` inside BMT; `FILE=` paths in plumed.dat are rewritten into `Basename.plumed_files/`, provenance copy `Basename.plumed.dat`, `-no_plumed_redirect` disables
- SimpleMD stochastics: one per-instance `m_rng` seeded from `m_seed`; no local static generators in `simplemd.cpp`, they bypass `-seed` and couple NEB-MD replicas
- Others: `hessian`, `docking`, `nebdocking`, `qmdfffit`, `persistentdiagram`, `tda_engine`, `pairmapper`, `casino`, `polymerbuild`, `confstat`, `rmsdtraj`
- `optimiser/`: LevMar headers (docking, NEB, qmdfffit), `OptimiseDipoleScaling.h` (main.cpp); `c_code/`: C Hungarian solver used by `rmsd`
- Removed 2026-10-01 as dead (no callers): the legacy `CurcumaOpt` implementation, `native_lbfgs_optimizer.*`, `optimisation/modern_optimizer_simple.*`, munkress_2.h and four unused `optimiser/*.h` headers; `curcumaopt.h` stays because its PARAM block defines the `opt` module

## Checklists

- **New capability**: derive from `CurcumaMethod`, `PARAM` block in the header, read via `ConfigManager`; add the `.cpp` to `curcuma_core_SRC` and `curcuma_cap_SRC`
- ... dispatch in `main.cpp`, call `initializeBMT()` before the run, write every file through `outputPath()`; test with and without `-no_bmt`
- ... register every flag the command reads: a flat flag that another module registers is routed to that module
- **New optimizer**: `OptimizerType` + names in `parseOptimizerType()`/`optimizerTypeToString()`, creator and description in `optimizer_factory.cpp`,
  `-opt` help in `main.cpp` `executeOptimization`, `optimizer` PARAM help in `curcumaopt.h`; implement the pure virtuals (`optimizer_driver.h:149-159`, `:226-230`)
- **New analysis output**: implement `IAnalysisOutputHandler` (4 virtuals), `registerHandler()` in the `AnalysisOutputDispatcher` constructor

## Invariants and traps

- Distance/dihedral restraints (`optimisation/geometry_restraints.h`) add their gradient in Eh/Angstrom, like `EnergyCalculator::Gradient()`; a Bohr factor makes the LBFGS line search stop with "zero step" (#39, test `test_geometry_restraints`). The driver's `evaluateEnergyAndGradient` already contains the restraints, so a primed evaluation must not add them again.
- `-opt` PARAMs live in `curcumaopt.h`, which holds nothing else and is included nowhere: the registry is generated from every header (`GLOB_RECURSE`), built or not
- `-optimizer auto` (default) always means LBFGSpp; `selectOptimalOptimizer()` has no caller. `lbfgs` is the native L-BFGS; unknown names fall back to LBFGSpp
- `OptimizerDriver` owns loop, convergence and output; every abort returns the last accepted structure, which `-opt` writes even if not converged
- LBFGSpp runs with a copy of its backtracking line search (`lbfgspp_capped_linesearch.h`, `external/LBFGSpp` is untracked): `-lbfgs_max_atom_step` caps one atom's step, 0 = off ([docs](../../docs/LBFGS_ATOM_STEP_CAP.md))
- `stall_steps`/`stall_rmsd` (20 / 1e-6 A) end a frozen run as "No progress"; a zero step counts as converged only if the driver criteria hold
- Multi-XYZ `-opt -threads N`: one `CxxThreadPool` worker and `EnergyCalculator` per frame, logger silenced, then an input-order summary (`optimizeBatch`)
- ConfSearch registers its flags (71 PARAMs) so the auto-router leaves them alone; `-T` is not one (`-startT`/`-endT`); unregistered SimpleMD keys: `confsearch.h:241-244`
- ConfSearch children (MD, four opt sites, ConfScan filter) take their config only from `ChildConfig()`/`FilterConfig()` (charge, spin, gpu, verbosity, method scopes)
- Verbosity 1: ConfSearch child MD silent plus an `MD runs:` counter; ConfScan/ConfSearch pool bars only at verbosity >= 3; ConfScan pass bar obeys `-confscan.progress`/`-noprogress`
- `RMSDDriver` writes `<target>.rmsd.json` (rmsd, rmsd_raw, permutation, reference_xyz, reorder_xyz, file names) to BMT and CWD, also without reordering
- BMT via `initializeBMT()`: md, hessian, qmdfffit, confsearch, confscan, confstat, dock, rmsd, polymerbuild; via `BMTUtils::`: sp, opt, analysis
- Analysis files: `basename.general.csv`, `basename.NNN.<type>.csv`, `basename.<type>_statistics.csv`
- `-md.seed` seeds the velocity draw (seed XOR geometry hash); default -1 = wall-clock second, 0 = natoms*T0: tests and replicate runs pass an explicit seed ([docs](../../docs/MD_SEED_AFTER_DEVEL_MERGE.md))
- SimpleMD runs its `EnergyCalculator` one verbosity level below the run (Known Issue #44), its warnings at the run's level (`setWarnVerbosity`)
- revgfnff MD step cap only in `topology_mode react`, by T_ref (max of all target temperatures): 0.125 fs <= 1000 K, else 0.03125 (`ApplyRevTimeStepCap`, docs/REV_GFNFF_STAGE1.md)
- Pure-CG MD (`Molecule::isCGSystem()`, all atoms CG): timestep x10, VTF trajectory (no cell wrap since A6b: the cg energy does not read the cell) (`cg_write_vtf`)
- SimpleMD wraps per step: `applyPeriodicBoundaryConditions()` (cell) only if `m_periodic_energy` (cell AND `EnergyCalculator::hasPeriodicEnergy()`, cached after `setMolecule`), then `wrapIntoContainer()` (`wall_potential pbc` stopgap), skipped with a periodic energy in a box (WP-PERIODIC-NONBONDED A6, A6b)
- `m_periodic_energy` also selects the COM removal: translation only, -3 DOF; otherwise (no cell, or cell + non-periodic method) translation + rotation, -6 DOF (D1, A6b)
- Since WP-PERIODIC-XTB P5/P4 (Nov 2026) the native `gfn1`/`gfn2` with an orthorhombic cell are periodic energies too (wrap, -3 DOF) with an atomic virial: `-compute_pressure` and `-barostat` go through `EnergyCalculator::setWantVirial/virial/setUnitCell/largestActiveCutoffBohr` (GFN-FF or native xTB via `ComputationalMethod::xtbInstance()`; the cutoff freeze and cell limit stay GFN-FF only); `setupBarostat()` refuses `-gpu` only without a native xTB engine, so `-gpu cuda` + gfn1/gfn2 + barostat runs (G1, host virial) ([docs/WP-PERIODIC-XTB.md](../../docs/WP-PERIODIC-XTB.md))
- Per-step phase profile of SimpleMD: env `CURCUMA_MD_STEPPHASE=1`, one `MDPHASE` line per step on stderr (WP-PERIODIC-NONBONDED M1)
- `-md -compute_pressure true` (WP-PERIODIC-NONBONDED N1): with a cell and the periodic CPU GFN-FF energy the status line gains P, <P> (bar), V (A^3), rho (g/cm^3), P = (2 Ekin + tr Xi)/(3 V) from `GFNFF::virial()` read in `FastEnergy()`; no effect without a cell; refused with RATTLE, `cleanenergy` or a non-periodic energy; the GFN-FF CUDA hybrid (`-gpu cuda -gfnff.gpu_periodic true`) carries the virial since A1 (Nov 2026), so `-compute_pressure` and `-barostat` run with it ([docs/WP-PERIODIC-NONBONDED.md](../../docs/WP-PERIODIC-NONBONDED.md) A1-GPU).
- `-md -barostat berendsen|crescale` (WP-PERIODIC-NONBONDED N2, [docs/NPT.md](../../docs/NPT.md)): isotropic, every `pcoupl_interval` steps after the thermostat; scales cell + all positions (crescale: velocities 1/mu) and calls `EnergyCalculator::setUnitCell()` (GFN-FF only); cutoffs frozen at the start, `StopReason::CellLimit` + `<basename>.npt_limit.json` when the cell falls below one
- Skewed GFN-FF cells (Dec 2026, triclinic stage 5): MD and isotropic NPT run (`m_skewed_cell`); wrap by fractional COM of whole fragments in the user cell; rect walls and anisotropic barostat names refused; limit message uses `w_min` ([docs/GFNFF_TRICLINIC.md](../../docs/GFNFF_TRICLINIC.md))
- Barostat placement: the next step's first half-kick uses the forces of the unscaled positions (no extra energy call; without a barostat bitwise the N1 step). Restart carries `cell` (9 numbers) and the barostat state; trajectory frames end with `unitcell a b c alpha beta gamma` (6 decimals) of the current cell
- SimpleMD `print_frequency` is a time in fs (PARAM Double, `printDue()`); a restart re-seeds `m_rng` (explicit `-seed` wins over the file) and counts DOF via `countDegreesOfFreedom()` (WP-PERIODIC-NONBONDED F-MD)
- A `Double` PARAM needs a floating default literal (`1000.0`): with `1000` the `std::any` cast fails, the key is missing from the defaults and `ConfigManager::get` throws (F-MD)
- Held atoms (`hold_atoms`, `setHeldAtoms`): inverse mass 0, velocity and gradient rows 0; DOF 3 (N - N_held) minus the rotations about the held point/axis (`heldRotationModes`); COM removal = `RemoveHeldRotation`; wraps skip their fragments; barostat refused ([docs](../../docs/HOLD_ATOMS_BONDS.md))
- Held bonds (`hold_bonds`): RATTLE pairs added in `applyHeldToConstraints` (also with `-rattle 0`, then `Rattle()` is the integrator); pairs of two held atoms are dropped; `-opt` turns them into distance restraints at the first `InitializeOptimization()`
- Native `lbfgs`/`diis` get the driver's restraints through `LBFGS::bindExtraEnergy`; `LBFGS::initialize()` resets the constraint vector, so set constraints after it (Dec 2026 fix)
- RATTLE uses raw distances (list and loops): valid through cell wraps (whole fragments move), but an input bond across a face stays unconstrained (warned, `rattleCrossingBonds()`); the 1-3 list only finds i > j > k chains (M1, TODO.md)

## Status

- All non-external optimizers are 🤖 AI-generated and not human-tested; LBFGSpp is external code behind an AI-generated wrapper
- BMT output: 🤖 AI-generated, machine-tested, human production testing pending. `-opt` multi-XYZ: ⚙️ machine-tested (`cli_curcumaopt_07_opt_multixyz`)
- ANCOpt (port of xtb AncOpt): 🤖 AI-generated, ⚙️ machine-tested in manual runs (archive); no ctest passes `-optimizer`. Not tested: QM gradients, TS, linear molecules
- ANCOpt tiers: n3 > `anc_lanczos_threshold` (1800) uses Lanczos ANC capped at `anc_lanczos_k` (500), so L-BFGS-in-ANC (nvar > `anc_lbfgs_threshold` 2000) is unreachable by default

## Open items

- `CurcumaOpt` features without a driver counterpart: `opt_h` (the driver side exists: `OptimizerDriver::setConstraints`, 0 = held; the element-based selection is missing), Hessian after opt, `mo_scheme`, `./stop` file, GFN2 dipole,
  `fusion` (needs a `Molecule::Check()` gate, which `OptimizerDriver` does not have)
- Parallel `-opt` batch has no live progress bar: `CxxThreadPool` updates it only in legacy mode (work-package note OPT_MULTIXYZ_PARALLELISM_WP in docs/, not committed to git yet)
- ConfScan `Reorder`: a thread disabled for one candidate can stay disabled for the next (exclude-list `continue`, re-enable only inside
  `if (reorder && keep_molecule)`), and a skipped thread keeps its old `m_keep_molecule`; a fix changes accepted counts, needs its own review
- ConfScan `force_reorder` baseline kept one structure more than the tiered pipeline (44-structure ensemble), not root-caused ([CONFSCAN_REORDER_TIMING_WP](../../docs/CONFSCAN_REORDER_TIMING_WP.md))
- ConfSearch: Phase C `cluster`/`weighted` calibration experimental; wide-hill MTD blow-up open (roadmap items 3, 4)
- Pure CG: `cg_timestep_scaling`/`cg_timestep_factor` have no effect, `SimpleMD::Initialise()` hard-sets 10.0 after reading them (code reading, not run)
- CG ellipsoids/rotation not implemented (`m_cg_enable_rotation = false`); `Json2KeyWord` still in 10 built capability files (migrate to `ConfigManager`)

## Instructions Block

**PRESERVED - DO NOT EDIT BY CLAUDE**

*Future development tasks and visions to be defined by operator/programmer*

---

Previous version (dated fixes, measurements, status logs, removed 2026-10-01): [docs/archive/CAPABILITIES_NOTES_2026-10.md](../../docs/archive/CAPABILITIES_NOTES_2026-10.md)
