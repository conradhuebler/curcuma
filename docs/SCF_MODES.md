# Native GFN SCF Convergence Modes

Selectable SCF strategies and initial guesses for the native GFN1/GFN2-xTB
implementation (`curcuma::xtb::XTB`, the canonical `gfn2` / `gfn1` backends).
How each shared knob acts on the other methods (NDDO, HF, KS, double hybrids, external providers):
table "Shared SCF knobs" in [METHODS_OVERVIEW.md](METHODS_OVERVIEW.md), also `curcuma -help <method>`.

> Status: AI-implemented, machine-tested. The default mode is now `broyden`
> (charge-vector quasi-Newton mixing, like tblite); it converges the 231-atom
> `complex` (previously divergent) from the bare guess and reaches the same
> energies as the historic DIIS on the established set (all native-GFN ctests
> pass). Human production testing pending.

## Why

The native SCF used a single fixed strategy — linear density mixing + Pulay DIIS
on the Fock matrix, with a hardcoded `diis_start = 5`. On large, polar systems
this extrapolates the density out of the convergence basin (classic charge
sloshing): the 231-atom `complex` diverged from a near-correct iter-0 energy to a
sign-flipped blow-up. tblite/xtb avoid this by mixing the low-dimensional SCC
**charge vector** with modified Broyden (quasi-Newton). Curcuma now does the same
by default (`broyden`); the historic DIIS path remains available as `-scf_mode
diis`. See [GFN2_SCF_STATUS.md](GFN2_SCF_STATUS.md) for the diagnosis.

Additionally the SCF parameters from the user config were never wired through
(`GFN2Method::updateGFN2Parameters()` was an empty stub) — the native object
always used its header defaults. That is now fixed: the settings below route
through the `xtb` config scope to the native object.

## SCF modes (`-scf_mode`)

| Mode          | What is mixed       | Behaviour                                                                 | Use when |
|---------------|---------------------|--------------------------------------------------------------------------|----------|
| `broyden`     | SCC charge vector   | Modified-Broyden (Johnson 1988) quasi-Newton mixing of the charge/multipole vector (`q_sh`, +`dp_at`/`qp_at` for GFN2). **The tblite/xtb mixer. Default.** Most robust. | Default; everything. |
| `diis`        | Fock matrix         | Damped warmup (`diis_start` iters) then Pulay DIIS. The historic path.    | Reproducing pre-2026-05-29 behaviour. |
| `plain`       | density matrix      | Linear density mixing every iteration, no DIIS. Slowest, simple.         | Debugging; baseline. |
| `level-shift` | density matrix       | Saunders-Hillier virtual-orbital shift on the Fock matrix + density mixing, shift faded near convergence. | Alternative for stiff systems. |

Aliases: `normal` -> `plain`, `levelshift`/`ls` -> `level-shift`, `pulay` -> `diis`.

Opt-in preconditioner of the `broyden` seed for GFN2 (`-scf_precond frag`): [SCF_PRECOND.md](SCF_PRECOND.md).

**Why `broyden` is different.** `diis`/`plain`/`level-shift` mix the density or
Fock matrix; `broyden` mixes the low-dimensional self-consistent *charge* vector
(shell charges, plus atomic dipoles/quadrupoles for GFN2) with an approximate
inverse Jacobian built from history — exactly what tblite/xtb do by default
(`tblite/scf/mixer/broyden.f90`). This is the architectural reason tblite
converges stiff systems like `complex` where Fock-DIIS diverges.

## Initial guess (`-scf_guess`)

| Guess  | Behaviour                                                                  |
|--------|---------------------------------------------------------------------------|
| `eeq`  | Single-shot dftd4 EEQ atomic charges (`curcuma::dispersion::D4ChargeModel`), partitioned across shells by reference occupations (q_sh = q_A n0_sh / n0_A). Starts the SCF in the correct basin. **Default** (`native_xtb_method.h`). |
| `h0`   | Bare Hamiltonian (zero shell charges) at iter 0. |
| `fragments` | (Sep 2026, opt-in) Converge every covalently bonded fragment on its own (`Molecule::GetFragments`, same partition as `large_system_mode fragments`) and start from their shell charges and GFN2 atomic dipoles/quadrupoles, each in its real geometry. Neutral systems only, else falls back to `eeq`. See "Large clusters" below: correct, but not faster where it was tried. |

No guess builds a density matrix: the GFN Fock matrix depends only on the SCC vector (shell
charges, GFN2 atomic multipoles), so iteration 0 builds H from the guess and diagonalises.

### Large clusters of small molecules (measured Sep 2026)

`mixture2.xyz` (1000 water + 400 urea, 6200 atoms, packed): the GFN2 vacuum SCF of the **as-packed**
geometry runs away (energy +2e5 Eh by iteration 3) on CPU and GPU, FP32 and FP64, with the `eeq`
and the `h0` guess. Cut spheres show why: already iteration 1 moves up to ~2.3 e between
molecules (charge sloshing across a HOMO-LUMO gap of ~0.1 eV per xtb 6.7.1), and the SCF only
recovers on small cuts:

| sphere | default | `fragments` | xtb 6.7.1 | ALPB water |
|---|---:|---:|---:|---:|
| 757 atoms | 111 it | 103 it | 53 it | - |
| 1846 atoms | 76 it | 127 it | 191 it | 17 it |
| 2142 atoms, **GFN-FF-relaxed** geometry | 13 it | - | - | - |

Level shift (0.2/0.5 Eh) and stronger damping (0.2) do not converge within 150 iterations; DIIS
produces NaN. Both used to be returned as valid energies (+3080 / +540710 Eh, exit code 0); since
Sep 27, 2026 they end with an error (see "Failure handling" below). The fix is the geometry: relax
with GFN-FF first, then GFN2 converges normally in vacuum. Implicit solvent (`-xtb.solvent water -xtb.solvent_model alpb`) also
removes the sloshing, but is a different model.

## Controlling parameters

The knobs several methods share live in registry module `scf` (`scf_parameters.h`; `-help_module scf`). Their registry
default means "the method's own value"; the table lists what that is. `-xtb.<name>` still sets a value for gfn1/gfn2 only
and wins over `-scf_threshold` / `-scf.scf_threshold` (precedence: method scope, then `scf`, then the method default).
Native QM (`hf`, `hf-3c`, `lda`/`pbe`/`b3lyp`, `mp2` and its RI/SCS/SOS variants, `ccsd`, `lmp2`; since Oct 27, 2026) reads
the same flags with `-qm.<name>` as its method scope: registry `qm` defaults < top level < `-dft.*` < `-scf.*` < `-qm.*`
(`QMMethod::engineConfig`); flat flags of these methods are routed to `qm`.

| Flag (module `scf`) | gfn1/gfn2 | pm3/am1/mndo/pm6 | native HF (`-qm.*`) | Meaning |
|---|---|---|---|---|
| `-scf_threshold` | `2e-5` on max\|dq_shell\| (and dE; `1e-5` until Nov 17, 2026) | `1e-6` on \|\|P_new - P\|\|_F | `1e-4` on \|\|P_new - P\|\|_F, one of three conditions of `-qm.scf_convergence auto` ([QM_SCF_CONVERGENCE_2026-10.md](QM_SCF_CONVERGENCE_2026-10.md)) | Convergence threshold. |
| `-scf_criterion` (`default`, `xtb`; module xtb) | `default` | not used | not used | `xtb`: the xtb 6.7.1 rule, RMS of the full SCC residual / sqrt(nat) < `1e-4*acc` (GFN2) or `2e-5*acc` (GFN1), \|dE\| < `1e-6*acc`, plus one more iteration; `-scf_threshold` ignored; CPU loop only. `-scf_accuracy` is `acc` (xtb MD uses 2). |
| `-scf_max_iterations` (`-max_iterations`, `-SCFmaxiter`) | `150` | `100` | `100` | Iteration limit; tblite/xtb/Ulysses map it onto their `max_iterations` (default 100). |
| `-scf_damping` | `0.4` | `0.6` | `0.5`, mode `plain` only | Fraction of the new charges (gfn) or density (NDDO, HF) per step: `P = d*P_new + (1-d)*P_old`; tblite maps it onto `damping`. |
| `-scf_allow_unconverged` | `false` | `false` | `false` (hf, hf-3c energies; gradients and mp2/ccsd/lmp2 still fail) | Accept an SCF that hit the iteration limit (warning + last energy) instead of failing. |
| `-scf_mode` | `broyden` | `diis` | `diis` | gfn: broyden, diis, plain, level-shift; NDDO: diis or plain; HF: diis, adiis, plain, level-shift (= diis + `-qm.scf_level_shift`; other names are an error for NDDO and HF). |
| `-scf_diis_start` (`-diis_start`) | `5` | `3` | `1` (0-based first DIIS iteration) | Damped iterations before DIIS (gfn: modes diis and level-shift). |
| `-scf_diis_subspace` (`-diis_subspace`) | `6` | `8` | `8` | DIIS history depth. |

HF-only SCF knobs stay in module `qm`: `-scf_guess` (`atom`), `-qm.scf_convergence`, `-qm.scf_energy_threshold`,
`-qm.scf_gradient_threshold[_tight]`, `-qm.scf_verified_stop`, `-qm.scf_warm_start`, `-scf_extrapolation none|aspc|gauss` (the xtb names, `local` only for native gfn1/gfn2, density
extrapolation for MD warm starts, [QM_SHARED_SCF_INFRA_2026-10-27.md](QM_SHARED_SCF_INFRA_2026-10-27.md)), early screening
and FP32 phase (`-help_module qm`).

Module `xtb` (gfn1/gfn2 only): `-scf_guess` (`eeq`), `-level_shift` (`0.2` Eh, `level-shift` mode), `-eigensolver`,
`-electronic_temperature`, `-warm_start`, `-keep_diis`, mixed precision, GPU and `-scf_precond` knobs.

With `-sp` and `-opt` the flat `-max_iterations` and `-diis_start` stay with the optimiser (module `opt` owns them, they do not reach the SCF);
use `-scf_max_iterations` and `-scf_diis_start` (the `scf_` names exist for this reason, since Oct 26, 2026). `-scf.diis_start` and `-xtb.diis_start` still work.

Default `-scf_threshold 2e-5` (1e-5 until Nov 17, 2026, see [SCF_THRESHOLD_2026-11.md](SCF_THRESHOLD_2026-11.md)): the energy is identical to the 1e-6 run
(< 1e-8 Eh) at about 10-20 % fewer SCF iterations; the gradient with the `eeq` D4 response (the default when this was
recorded) is insensitive to it. Tighten to 1e-6 for the `cpscf` D4 response or high-precision force work.

## Failure handling (Sep 27, 2026)

An SCF result is only returned when it is one. Three cases now end the calculation with an error
(`-sp` exits with 1; `-opt` exits with 1 and still writes its last accepted structure):

- **Non-finite state** — energy, `max|dq|` or the SCC vector itself contains NaN/Inf. Before, a
  NaN vector made `maxCoeff()` report 0, so the SCF "converged" (DIIS on a 1846-atom water/urea
  cluster: +540710 Eh; now "diverged at iteration 6"). The same test sits in the GPU-resident loop,
  where no NaN case has been reproduced yet.
- **Not converged within the iteration limit** (`-scf_max_iterations`, default 150) — as
  in xtb and tblite. `-scf_allow_unconverged true` restores the old behaviour (warning + last
  energy) for anyone who knowingly accepts it.
- **Implausible charges after the bare-H0 retry** — the runaway guard of KNOWN_ISSUES_ARCHIVE.md Known Issue #9
  used to return the retry's result even when it was just as impossible.

Native NDDO (pm3/am1/mndo/pm6) applies the same rule: an SCF that does not converge within
`-scf_max_iterations`, or a non-finite energy, is an error (also inside its numerical gradient);
`-scf_allow_unconverged true` warns and keeps the last energy.
Native HF and HF-3c apply it since Oct 27, 2026 (before, they printed an error and returned the energy with exit 0);
an analytic gradient or a correlation energy (mp2, ri-mp2, lmp2, ccsd) on an unconverged SCF stays an error.

The GPU-resident loop now names the failing stage (eigensolve, density, Broyden, ...) instead of
reporting "failed at iteration N" without a reason. Not tested: the ROCm mirror (no SDK here) still
reports without a reason.

Consequence for existing data: GMTKN55 `G21IP/b+`, `be+`, `c+` (gfn2) never converged (KNOWN_ISSUES_ARCHIVE.md
Known Issue #9) and now fail instead of printing a meaningless number (checked: `c+` exits 1, with
`-scf_allow_unconverged true` it prints -0.78818677 Eh as before). An MD stops at SimpleMD's existing
per-step check ("Simulation got unstable, exiting!"); measured on C+ with a He 25 A away: one step,
then the abort — but the MD still exits with 0 and prints the failed step as Epot = 0.0. That MD
behaviour predates this change and is not fixed here.

**Third start by cooling (Dec 27, 2026, AI-generated, machine-tested).** When the bare-H0 start fails as well, `scfFromHigherTemperature` converges the SCF at 5 times the
electronic temperature and cools in steps (3, 2, 1.5, 1.25, 1.1), each stage starting from the charges of the last converged one. The last stage has the requested temperature, FP64 only
and a quarter of the damping; its failure is the hard error as before. The result belongs to the requested temperature. Not at 0 K; nothing changes for an SCF that converges.
Case: gfn1, triplet with spin polarisation, 231 atoms (`macrocycle-bgal`, MD at 298 K, sixth geometry): the SCF stops at max|dq| 1e-4 to 1e-1 from both starts, also with less
damping, in FP64 only and with the former eigensolver, and converges at 1000 K. Why it fails at 300 K is not known (printed gap 2.4 eV). With cooling the MD goes on, the later geometries take 11 to 28
iterations; CPU and Intel GPU agree in every printed energy of 17 steps,
and at a geometry that needs the third start on both in energy (1e-8 Eh) and gradient (1e-9). Not tested: gfn2, other molecules, solvation, a cell, CUDA, ROCm.

## The `complex` (231 atoms) — converged

The default (`broyden`) converges it from the bare guess with no flags; all of the
following reach the tblite reference (E approx -329.527 Eh). The historic `diis`
path diverges (eigen solve fails):

```
# DEFAULT — Broyden from the bare guess, no flags (the way tblite/xtb does it):
curcuma -sp complex.xyz -method gfn2                                            # 34 iters

# alternatives (no longer needed, but available):
curcuma -sp complex.xyz -method gfn2 -scf_mode level-shift -scf_damping 0.2     # 56 iters
curcuma -sp complex.xyz -method gfn2 -scf_guess eeq -scf_mode diis -scf_damping 0.1   # 43 iters

# historic path — diverges on complex:
curcuma -sp complex.xyz -method gfn2 -scf_mode diis                             # eigen solve fails
```

`broyden` is the principled fix: it is the same charge-vector quasi-Newton mixer
tblite uses, so it converges stiff systems from the bare-H0 guess at the default
damping — which is why it is now the default. The density/Fock-space modes
(`diis`, `plain`, `level-shift`) need stronger damping than the 0.4 default on hard
systems (use 0.1-0.2) and/or the EEQ guess; `broyden` does not.

## What was tested

- `complex` (231 atoms, C83H122N12O14): the default (`broyden`, no flags)
  converges to -329.52707823 Eh in 34 iters (tblite reference approx -329.53 Eh);
  `level-shift` (56 iters) and the EEQ guess (43 iters) also converge; the historic
  `-scf_mode diis` diverges (eigen solve fails), as documented.
- Consistency: `broyden` reaches the **identical** energy as `-scf_mode diis`
  on H2, H2O, CH4, NH3, C6H6, triose (GFN2) and H2O/NH3 (GFN1) — same fixed point,
  to all printed digits.
- Regression with `broyden` as default: the full native-GFN ctest set passes —
  `xtb_gradient_{H2O,CH4,NH3}`, `d4_dedq`, `xtb_cpscf`, `cli_sqm_08_ngfn1_baseline`,
  `cli_sqm_09_ngfn2_baseline` (7/7). (`cli_sqm_11` fails only because TBLite/`ipea1`
  is not compiled in this build — unrelated.)

## Open shell (`-spin N`)

`-spin N` = number of unpaired electrons (`xtb_native.cpp` Z. 3151). One orbital set, two Fermi fillings (n_alpha, n_beta), no separate Fock matrices, no spin-polarisation term; triplet lies above the singlet (O2 +1.65 kcal/mol). With `-xtb.spin_polarization true` (CPU, Broyden only) two Fock matrices and the tblite spin constants are used and the O2 triplet lies below the singlet: [SPIN_POLARISATION.md](SPIN_POLARISATION.md). Measurements: [REACTION_MD_EXAMPLES.md](REACTION_MD_EXAMPLES.md), section "What `-spin` does".

## What was NOT tested

- Charged / open-shell systems, transition-metal complexes.
- Interaction of the EEQ guess with `-opt` / MD trajectories over many steps.
- Level-shift / EEQ guess for GFN1 (the code path is shared, but only GFN2 was
  validated on the `complex`).

## Implementation

- SCF loop + mode dispatch + charge pack/unpack: `src/core/energy_calculators/qm_methods/xtb_native.cpp`
- Broyden mixer (`BroydenMixer`, modified Broyden / Johnson 1988): `src/core/energy_calculators/qm_methods/broyden_mixer.h`
- Level-shift helper (`applyLevelShift`): `src/core/energy_calculators/qm_methods/xtb_scf.cpp`
- EEQ guess (`seedEEQGuess`): `xtb_native.cpp`, reusing `dispersion/d4_charge_model.{h,cpp}`
- Config wiring (`applyXtbScfConfig`): `xtb_native.h`, called from `gfn2_method.cpp` / `gfn1_method.cpp`
- Parameter registration: `xtbinterface.h` (`xtb` PARAM scope)

`broyden` mixes the SCC charge vector (`q_sh`, plus `dp_at`/`qp_at` for GFN2,
`q_at` derived from `q_sh`); the other modes mix the density / Fock matrix.
