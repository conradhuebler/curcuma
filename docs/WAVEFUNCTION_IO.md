# Wavefunction / SCF state file (native GFN1/GFN2)

Status: AI-generated, machine-tested only. Human production testing pending.

## Use

```bash
curcuma -sp mol.xyz -method gfn2 -wf_save state.json                      # end of SCF, stop, iteration limit
curcuma -sp mol.xyz -method gfn2 -wf_save state.json -wf_save_interval 5  # also every 5 iterations
curcuma -sp mol.xyz -method gfn2 -wf_restart state.json                   # continue, or use as initial guess
```

- `wf_save`: a relative name goes into the BMT directory. `.cbor` writes the same document in binary.
- Writing is atomic (temporary file, rename). With `wf_save` set the SCF also reacts to the `stop` file (Ctrl-C).
- `wf_orbitals false` leaves basis and orbitals out.

## Restart rules

- Same method, elements and shells are required, otherwise error.
- **Continue** (Broyden history restored): file not converged, same geometry, charge, spin and settings, `scf_mode broyden`.
- **Initial guess** (shell charges, atomic dipoles and quadrupoles, shell magnetisation): everything else.
- Only the first SCF of a run reads the file (in `-opt` / `-md` later steps use the normal warm start).
- The printed "converged in N iterations" counts the current run; the iteration column and `scf_iterations` in the file count from the start.

## Format (version 1, `src/core/wavefunction_file.h`)

| Block | Content | Present |
|---|---|---|
| `format`, `version`, `method`, `converged`, `scf_iterations` | identification | always |
| `molecule` | elements, geometry (Angstrom), electrons, unpaired electrons, cell (Bohr) | always |
| `energy` | total and components in Eh (solvation is part of the total, not listed) | converged, after the whole calculation |
| `settings` | electronic temperature, solvent, spin polarisation, SCF mode | always |
| `shells` | atom and angular momentum per shell | always |
| `scc` | shell and atomic charges, GFN2 dipoles/quadrupoles, shell magnetisation | always |
| `mixer`, `loop` | Broyden history and loop scalars | unfinished SCF |
| `basis`, `orbitals` | primitives, MO energies, occupations, coefficients (one array per MO) | converged, restricted |

AO order as in the file's `basis.ao_order`: p = y, z, x; d = m -2..+2. Only valence electrons (GFN).

## Tested (Dec 3, 2026, CPU, x86_64)

- Caffeine GFN1/GFN2: stop at the iteration limit, continue; GFN2 iterations equal the uninterrupted run, gradient within 1e-18 Eh/A (1 thread).
- 309-atom peptide GFN2: `stop` file and SIGINT after iteration 2, continue, gradient within 4e-18 Eh/A.
- NO2 with spin polarisation: continue, gradient bytes identical. CBOR, interval, errors for wrong element list / method / missing / foreign file.
- Changed charge and a perturbed geometry (one case each) as initial guess.

## Not tested / not implemented

- No ctest yet. Periodic cell, solvation, other SCF modes, mixed precision, `-scf_precond`, MD: not tested.
- The exported basis and coefficients were not checked externally (C^T S C = 1 not verified from the file).
- GPU (`-gpu cuda|rocm|vulkan`), `-large_system_mode`, cpcmx: refused with an error.
- Molden and wfn export, NDDO, EHT, beta orbitals, reading in qurcuma: open.
- With parallel calculators (batch, Hessian) all would write the same `wf_save` file; not guarded.
