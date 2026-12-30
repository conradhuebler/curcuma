[![CodeFactor](https://www.codefactor.io/repository/github/conradhuebler/curcuma/badge)](https://www.codefactor.io/repository/github/conradhuebler/curcuma) [![Build](https://github.com/conradhuebler/curcuma/workflows/AutomaticBuild/badge.svg)](https://github.com/conradhuebler/curcuma/actions)  [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.4302722.svg)](https://doi.org/10.5281/zenodo.4302722)

![curcuma Logo](https://github.com/conradhuebler/curcuma/raw/master/misc/curcuma_II.png)

# Curcuma

An open source toolkit for molecular modelling: energies, gradients, geometry optimisation, molecular
dynamics, conformer search and structure analysis with native implementations of GFN-FF, GFN1-xTB,
GFN2-xTB, PM3/AM1/MNDO and UFF. The native methods need no external program.

## What to know before you install

**Validation status.** A large part of curcuma, including every native quantum-chemical and force-field
method, was written with AI assistance and checked by automated tests and by comparison with reference
programs. It has **not been tested by a human on production problems**. Passing tests does not imply
physical correctness for every input; cross-check results against an established reference before using
them in research. The labels used in this README and in the developer documentation:

| Label | Meaning | Who sets it |
|-------|---------|-------------|
| 🤖 AI-generated | Code written by AI, not reviewed by a human | AI |
| ⚙️ Machine-tested | Passes automated tests (CI, ctest) | AI |
| 👁️ Human-reviewed | A human has read and understood the code | Human only |
| ✅ TESTED | A human has run it on real problems and it behaves correctly | **Human only** |
| ✅ APPROVED | Human confirms correctness, ready for production | **Human only** |

**Work in progress.** The native ab-initio QM (Hartree-Fock, Kohn-Sham DFT, MP2, CCSD, double hybrids) and Delta-ML are work in progress (WIP): 🤖 AI-generated and ⚙️ machine-tested only, not tested by a human in production; check results against an external program: [docs/QM_STATUS.md](docs/QM_STATUS.md), [docs/DELTA_ML_QUICKSTART.md](docs/DELTA_ML_QUICKSTART.md).

**Methods** (`-method NAME`; `curcuma -help methods` lists every method with implementation, status, gradient and GPU support, `curcuma -methods` what your build provides). Native methods are 🤖 ⚙️:

| Method | Kind | Use | What it was compared with | Status |
|---|---|---|---|---|
| `gfnff` | GFN-FF force field, native | **default of every capability**; fast (milliseconds per gradient) | pprcht/gfnff (the port source) and xtb 6.7.1, see the test sets below | soon ready |
| `gfn2` | GFN2-xTB, native | the accurate choice, about 100x slower than `gfnff` | tblite and xtb 6.7.1; 15 of 16 small reference molecules within 1e-8 Eh of tblite | soon ready |
| `gfn1` | GFN1-xTB, native | as `gfn2` | tblite and xtb 6.7.1; 14 of 16 small reference molecules within 1e-8 Eh of tblite | soon ready |
| `hf`, `lda`, `pbe`, `b3lyp`, `tpss`, `scan` (also with `-d4`), `hf-3c` | ab-initio QM, native, Gaussian basis | Hartree-Fock and Kohn-Sham with analytic gradients; open shell for `hf`, `hf-3c`, `lda`, `pbe`, `b3lyp` | ORCA 6.1 and PySCF on small molecules, see [docs/QM_STATUS.md](docs/QM_STATUS.md) | WIP |
| `gqc-rxn-3c` | ab-initio QM, native, Gaussian basis | range-separated hybrid meta-GGA + D4 + 1-SRB (GQC-Rxn-3c v1.3), closed shell and UKS, CPU, analytic gradient | PySCF with the reference plugin on six small molecules, see [docs/GQC_RXN_3C.md](docs/GQC_RXN_3C.md) | WIP |
| `mp2`, `ri-mp2`, `lmp2`, `ccsd`, double hybrids (`b2plyp`, `dsd-*`, ...) | correlated ab-initio QM, native | correlation on top of the native Hartree-Fock or Kohn-Sham | see [docs/QM_STATUS.md](docs/QM_STATUS.md) | WIP |
| `deltaml` | Delta-ML | a base method plus a learned correction; needs a trained model (`-deltaml.model`) | held-out tests on three molecules, [docs/DELTA_ML_SAMPLING_2026-10.md](docs/DELTA_ML_SAMPLING_2026-10.md) | WIP |
| `pm3`, `am1`, `mndo`, `pm6` | NDDO, native | semi-empirical | PM3/AM1/MNDO: 21 of 21 tests against Ulysses | |
| `eht` | extended Hückel, native | qualitative orbitals without SCF; single point only (no gradient) | not validated against a reference | not systematically tested |
| `uff`, `uff-d3`, `qmdff` | force fields, native (not Hückel) | generic force field UFF (with `-d3`) and QMDFF; QMDFF needs parameters fitted for the molecule (`curcuma -qmdfffit`) | | machine-tested only |
| `xtb-*`, `tblite-*`, `ugfn2`, `ipea1` | external backends | need `USE_XTB`, `USE_TBLITE`, `USE_ULYSSES` | production-quality interfaces | |

Status: "soon ready" marks the three methods that are being finished first; "WIP" is work in progress, where results have to be checked against an external program before research use.

**Performance and scaling** of the native `gfn1`, `gfn2` and `gfnff`. Timings: benchmark at commit `d35145bf` on RTX 5090, RTX 5080, 4x RTX A4500 and Radeon RX 9060 XT machines, and on the RTX 5070 Ti machine with build `18141b7c` (two further commits, not touching GFN1/GFN2/GFN-FF). The series is still running (Dec 2026); the numbers are those of the finished part and are replaced by the final ones.
- **GFN-FF on the CPU** is faster than xtb 6.7.1, and more so for larger systems: 3.5x at 231 atoms, 38x at 7320 atoms (16 threads; xtb from an earlier series on the RTX 5080 machine).
- **GFN2 on the CPU**, same thread count and xtb settings (`-scf_criterion xtb -scf_accuracy 2`): on a par with xtb 6.7.1 up to 8 threads (3 to 6 % faster at 231 and 309 atoms), 1.15 to 1.3 times faster at 1410 atoms (1 to 16 threads); xtb is faster for very small systems at many threads (117 atoms, 8 threads). With the default D4 cutoff of curcuma (tblite's) the energy of the 1410-atom system is 2.2 mEh above xtb's; `-xtb.d4_atm_cutoff 40.0` removes this (0.015 mEh).
- **Threads.** On the 231-atom test system the step time of `gfn2` stops falling above 8 threads on two of four CPU models (Ryzen 9 9950X3D: 127 to 256 ms from 8 to 16 threads; Core Ultra 9 285K: 194 to 231 ms), but still falls on the Core i9-10980XE and stays flat on the Core Ultra 5 225. Use `-threads 8` on the first two.
- **GPU, GFN-FF** (`-gpu cuda|rocm`): a step of the 7320-atom system takes 9.9 (RTX 5090), 16.4 (RTX 5080), 25.0 (Radeon) and 39.1 ms (RTX A4500), 4.9 to 12.7 times less than the CPU of the same machine with all threads; below about 900 atoms the GPU is not faster.
- **GPU, GFN2:** pays off from about 100 atoms on (2.0 to 3.2 times against the CPU at 231 atoms; against the best thread count 1.5 to 3.2). Mixed precision (`-scf_mixed_precision`, default) is 2.1 times faster than FP64 on the consumer NVIDIA cards and 1.3 times on the Radeon.
- **EEQ solver of GFN-FF.** `-gfnff.solve_method ppcg` with the local-inverse preconditioner replaces the dense factorisation (`auto` chooses it from 500 atoms on): for 7320 atoms and 1502 fragments a step takes 520 ms on one CPU thread against 3.8 to 6.4 s with the dense solvers, 120 ms on 16 threads against 0.55 to 1.0 s, and 18 ms on one GPU against 0.6 to 1.3 s (RTX 5070 Ti). The local inverse lowers the iterations from 69 to 15 and the step time 1.8 to 2.5 times against the diagonal preconditioner. Where the truncated local inverse is not positive definite (dense compact systems, e.g. H-terminated diamond crystals) a row-sum clamp (`eeq_localinv_clamp`, CPU and CUDA) repairs it before the solve falls back to the diagonal preconditioner. [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md)

**Test sets.** Largest deviation from the reference program, in kcal/mol (total energies; S30L: association energies).

| Set | GFN1 / GFN2 | GFN-FF, reference mode, against pprcht/gfnff | GFN-FF, reference mode, against xtb |
|---|---|---|---|
| MOR41 (95 structures, metal organic reactions) | tblite: below 1e-6 Eh | 0.061 (default settings) | 178.3 (default settings; pprcht/gfnff differs from xtb likewise) |
| `sqm_reference` (16 molecules, 2 to 231 atoms) | tblite: GFN2 7.3e-8 Eh (the 231-atom complex, the only case above 1e-8 Eh); GFN1: He2 and the complex are above 1e-8 Eh, values in [docs/SQM_VALIDATION.md](docs/SQM_VALIDATION.md) | not compared | not compared |
| GMTKN55 (about 2460 structures) | xtb: 0.011 / 0.017 | 0.044 | 84.5 |
| S30L (30 host-guest complexes) | not compared | 0.43 | 5.4 |

Where xtb and pprcht/gfnff differ from each other, curcuma follows pprcht/gfnff. The GFN-FF defaults deviate from both on purpose, see below.

**Deviations.** No deviation from the reference programs is known that is not listed here: the largest deviation per test set is in the table above, and the intended differences (the GFN-FF defaults, the D4 cutoffs of `gfn2`) are listed with their switches below. This covers the test sets named and does not exclude deviations on other systems. The native `gfn1`, `gfn2` and `gfnff` were written by AI agents under the rule set in `CLAUDE.md`; none of them is ✅ TESTED.

Use `gfnff` to explore and `gfn2` to decide. Details per method and per data set:
[docs/GFNFF_STATUS.md](docs/GFNFF_STATUS.md), [docs/SQM_VALIDATION.md](docs/SQM_VALIDATION.md),
[docs/GFNFF_THREEWAY_GMTKN55.md](docs/GFNFF_THREEWAY_GMTKN55.md), [docs/GFNFF_THREEWAY_MOR41.md](docs/GFNFF_THREEWAY_MOR41.md),
[docs/GFNFF_THREEWAY_S30L.md](docs/GFNFF_THREEWAY_S30L.md).
The figures are not updated automatically; the scripts in `scripts/` re-measure them.

**Where GFN-FF deviates from xtb and pprcht/gfnff by default.**

| Rule | curcuma default | Switch to the reference behaviour |
|---|---|---|
| Net charge of a charged system of several fragments (CPU) | chosen by chemistry, independent of the atom order; changes S30L association energies of charged complexes by up to 187 kcal/mol against xtb ([docs/FRAG_CHARGE_MODEL.md](docs/FRAG_CHARGE_MODEL.md)) | `-gfnff.frag_charge_model reference` |
| Two-coordinate N-H nitrogen with an angle above 160 degrees | not turned into an sp centre by the angle alone | `-gfnff.nh_linear_fix false` |
| Triple-bond torsions | all are summed | `-gfnff.storsion_reference_loop_bug true` |
| Neighbour sort of the inversion term (differs from pprcht/gfnff only) | as in xtb ([docs/GFNFF_ORDER_DEPENDENCE.md](docs/GFNFF_ORDER_DEPENDENCE.md)) | `-gfnff.inversion_sort_xtb false` |

In the test set table, "reference mode" means `-gfnff.frag_charge_model reference -gfnff.inversion_sort_xtb false`.

**Limits you should know.**

- GFN-FF is a force field. On the 41 MOR41 reactions it is 60 to 70 kcal/mol away from DLPNO-CCSD(T) in mean absolute deviation (GFN2: about 12). Port fidelity to the reference is high; the reference itself is not accurate for reaction energies of metal complexes.
- Periodic cells (orthorhombic, `unitcell a b c` in the XYZ comment line) work for GFN-FF (CPU; `-gpu cuda|rocm` with `-gfnff.gpu_periodic true`; Ewald Coulomb by default, `-gfnff.pme true` for large boxes; short guide: [docs/GFNFF_PERIODIC.md](docs/GFNFF_PERIODIC.md)), for native `gfn1`/`gfn2` and for native `hf`/DFT at the Gamma point; all 🤖 AI-implemented and machine-tested only, the other native QM methods refuse a cell: [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md), [docs/WP-PERIODIC-XTB.md](docs/WP-PERIODIC-XTB.md), [docs/QM_PERIODIC_2026-11.md](docs/QM_PERIODIC_2026-11.md), [docs/NPT.md](docs/NPT.md).
- Charge and spin (`-charge`, `-spin N`, N = number of unpaired electrons) act on `gfn1`, `gfn2` and the native ab-initio methods. The NDDO methods `pm3`, `am1`, `mndo`, `pm6`, as well as `eht` and `uff`, ignore both without a message and return the energy of the neutral closed-shell molecule (checked on water in Dec 2026: `-charge 1` and `-spin 2` give the energy of `-charge 0 -spin 0`). `gfnff` also gave the neutral energy for `-charge 1` on a single water molecule, but warns ("charge conservation"); its charge model for several fragments is described above.
- Open-shell systems work for `gfn1`/`gfn2` (`-spin N`) and for the native `hf`, `hf-3c`, `lda`, `pbe` and `b3lyp` (UHF/UKS); `tpss` and `scan` are closed shell only. `-spin N` alone fills one orbital set with two Fermi fillings; `-xtb.spin_polarization true` adds the tblite spin polarisation (two Fock matrices, CPU and Broyden only, AI-implemented, machine-tested): [docs/SPIN_POLARISATION.md](docs/SPIN_POLARISATION.md).
- GFN-FF on CUDA, opt-in `-gfnff.cuda_eeq_fp32` (🤖 AI-generated, machine-tested on one RTX 5080): the EEQ matrix in FP32 storage with an FP64 correction halves the largest device buffer; 54990 atoms run MD on a 16 GB card (FP64: 38070), charges equal to FP64 within 1e-10 e on the tested systems: [docs/GFNFF_GPU_EEQ_FP32_2026-12-15.md](docs/GFNFF_GPU_EEQ_FP32_2026-12-15.md).
- GFN-FF on the CPU, opt-in `-gfnff.eeq_matrix_free` (🤖 AI-generated, machine-tested on one Ryzen 9 9950X3D): the projected-PCG EEQ stores no matrix and forms its elements in FP64 on the fly; 50760 atoms: 9.8 GB less memory and about half the MD step at 8 threads, about a third slower at 1 thread; charges equal to the stored FP64 path within 1e-10 e on the tested systems: [docs/GFNFF_CPU_COULOMB_SIMD_MATRIX_FREE_2026-12-15.md](docs/GFNFF_CPU_COULOMB_SIMD_MATRIX_FREE_2026-12-15.md).
- GPU backends (`-gpu cuda|rocm|vulkan`) are optional and off by default. CUDA has been run on an NVIDIA H200, RTX 5090, RTX 5080, RTX A4500 and GTX 1660; ROCm on a Radeon 890M (gfx1150) and a Radeon RX 9060 XT (gfx1200); Vulkan is opt-in and brings no speed-up. A GPU run that falls back to the CPU says so after the run (`-gpu_strict true` stops instead).
- Results of the native methods can differ in the last digits from tblite/xtb in documented places (`-xtb.sto6g_legacy_4sp`, `-xtb.d4_atm_cutoff 40.0` reproduce xtb's choices).
- Molecular dynamics times recorded with versions before the fix of 2026-09 (`ef462fcf`) run 1.9516 times too long; multiply them by that factor.
- **NVE with GFN-FF:** equilibrate first and add `-gfnff.hb_update_force_every 1`. With the default (hydrogen-bond list rebuilt every 10 steps) the total energy drifts. Large periodic boxes: `-gfnff.pme true` (🤖 AI-generated, machine-tested on water boxes). See [docs/GFNFF_PME.md](docs/GFNFF_PME.md).
- GFN-FF writes its perceived topology to `<basename>.topo.json` next to the input and reads it again. Delete the file after changing the geometry file in a way that alters bonding.

**Capabilities** (`curcuma -help` lists them by category, each prints its options with `curcuma -<capability>` without arguments): single point `-sp`, optimisation `-opt`, Hessian `-hessian`, molecular dynamics `-md`, conformer search `-confsearch` and filtering `-confscan`, RMSD with atom reordering `-rmsd`, docking `-dock`, interaction energies `-interaction`, trajectory and structure analysis `-analysis`, implicit solvation ([docs/SOLVATION.md](docs/SOLVATION.md)).

## Download and install

> Native GFN1/GFN2 are validated against tblite to a 1e-8 Eh target — see [docs/SQM_VALIDATION.md](docs/SQM_VALIDATION.md). For explicit tblite or xtb backends use `tblite-gfn1`/`tblite-gfn2` or `xtb-gfn1`/`xtb-gfn2`.

Prebuilt binaries are on the [Releases page](https://github.com/conradhuebler/curcuma/releases): Linux x86_64 AppImages for AVX2 and AVX512 CPUs and a Windows x86_64 archive. Releases of the master branch are numbered `0.1.<n>` and marked as pre-releases; they are built by the CI from one commit. The releases named `Curcuma CI (feature/...)` are builds of development branches. The AppImages run on the CPU only; GPU runs need the plugin archive of the same CPU level next to the AppImage ([docs/RELEASE_BINARIES.md](docs/RELEASE_BINARIES.md), [docs/GPU_PLUGIN_STARTUP.md](docs/GPU_PLUGIN_STARTUP.md)). For BLAS/LAPACK the Linux binaries carry Intel oneMKL (since Dec 2026, licence in [docs/THIRD_PARTY_NOTICES.md](docs/THIRD_PARTY_NOTICES.md)); on AMD CPUs oneMKL runs its generic, not its AVX2/AVX-512 kernels. The Windows archive has no BLAS/LAPACK yet (Eigen's built-in code).

To build from source you need [CMake](https://cmake.org/download/) 3.18 or newer and a C++17 compiler (gcc, clang, MinGW). Dependencies are fetched by CMake (FetchContent); [Eigen](https://gitlab.com/libeigen/eigen) is not, the build scripts in `scripts/` fetch and update it. Optional: [xtb](https://github.com/grimme-lab/xtb) (`USE_XTB`), [tblite](https://github.com/tblite/tblite) (`USE_TBLITE`), [Ulysses](https://gitlab.com/siriius/ulysses) (`USE_ULYSSES`), [PLUMED](https://github.com/plumed/plumed2) (`USE_Plumed`, must be built manually). The native `gfn1`, `gfn2` and `gfnff` do not need xtb or tblite. Code libraries under `external/` carry their own licence files; data compiled into the binary (the built-in basis sets) and its terms: [docs/THIRD_PARTY_NOTICES.md](docs/THIRD_PARTY_NOTICES.md).

```sh
git clone --recursive https://github.com/conradhuebler/curcuma
```

```sh
cd curcuma
mkdir build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j4
```

BLAS/LAPACK (eigensolvers, EEQ, SCF): `-DUSE_MKL=ON` with `MKLROOT` pointing at oneMKL (links the threaded `mkl_gnu_thread`), or `-DUSE_BLAS=ON` for the library `find_package(BLAS)` finds (`-DBLA_VENDOR=OpenBLAS` to choose OpenBLAS); without either, Eigen's slower built-in code runs. The CI uses oneMKL for the Linux binaries and the OpenBLAS release zip for the MSVC compile check (`scripts/ci/`).

On Windows (MinGW) select the generator `-G "MinGW Makefiles"`; [w64devkit](https://github.com/skeeto/w64devkit) provides a GCC with OpenMP; the Windows nightly build uses `-DUSE_PORTABLE_MATH=ON` ([docs/PORTABLE_ERF.md](docs/PORTABLE_ERF.md)).

GPU backends (optional, one per build directory): `-DUSE_CUDA=ON` (run with `-gpu cuda`), `-DUSE_SYCL=ON` (`-gpu sycl`, Intel GPUs, gfnff, gfn1, gfn2 and native QM, needs oneAPI, [docs/GFNFF_SYCL.md](docs/GFNFF_SYCL.md), [docs/SQM_SYCL.md](docs/SQM_SYCL.md), [docs/QM_SYCL.md](docs/QM_SYCL.md)), `-DUSE_ROCM=ON -DCMAKE_PREFIX_PATH=/opt/rocm -DROCM_GPU_ARCH=gfxNNNN` (`-gpu rocm`), `-DUSE_VULKAN=ON` (`-gpu vulkan`). They are loaded at run time as plugins, so a CPU-only run does not touch them. Several GPUs, tuning and the EEQ solver choice: [docs/SQM_GPU.md](docs/SQM_GPU.md), [docs/MULTI_GPU.md](docs/MULTI_GPU.md), [docs/GPU_TUNING.md](docs/GPU_TUNING.md), [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md).

## Using curcuma

```sh
curcuma -sp water.xyz                       # single point, default method gfnff
curcuma -sp water.xyz -method gfn2          # accurate native GFN2-xTB
curcuma -opt water.xyz -method gfn2         # geometry optimisation
curcuma -hessian water.xyz -method gfn2     # frequencies
curcuma -md water.xyz -method gfnff         # molecular dynamics
curcuma -md mol.xyz -hold_atoms 1:4 -hold_bonds 8-11   # with held atoms and a held bond length (docs/HOLD_ATOMS_BONDS.md)
curcuma -rmsd a.xyz b.xyz                   # RMSD (reorders atoms if needed)
curcuma -confsearch mol.xyz -md_method gfnff -opt_method gfn2
```

### Getting help

| Command | Output |
|---|---|
| `curcuma -help` | all capabilities by category |
| `curcuma -help <category>` | detailed help of one category (e.g. `optimization`, `dynamics`) or capability (e.g. `sp`) |
| `curcuma -help methods` | every method: implementation, status, gradient, GPU ([docs/METHODS_OVERVIEW.md](docs/METHODS_OVERVIEW.md)) |
| `curcuma -help <method>` | one method (e.g. `gfn2`, `b2plyp`): restrictions and the parameters it reads, by topic |
| `curcuma -methods` | methods available in this build, GPU devices |
| `curcuma -list-modules` | modules with their parameter counts |
| `curcuma -help-module <module>` | every parameter of a module with type, default and description (e.g. `gfnff`) |
| `curcuma -export-config <module>` | the module's defaults as JSON |

The help text and the exported defaults come from the parameter definitions in the source, so they
describe the installed binary. The per-tool notes for RMSD, docking, ConfScan, trajectories,
optimisation, MD and ConfSearch (examples, options, convergence rules) are in
[docs/USAGE_TOOLS.md](docs/USAGE_TOOLS.md); its parameter lists date from 2025.

Any parameter can be given as a flat flag (`-cn_cutoff_bohr 5.5`) or scoped (`-gfnff.cn_cutoff_bohr 5.5`). A complete run, with the resolved parameters, can be captured and replayed ([docs/CLI_ROUND_TRIP.md](docs/CLI_ROUND_TRIP.md)):

```sh
curcuma -sp water.xyz -method gfnff -cn_cutoff_bohr 5.5 -export_run run.json
curcuma -import_config run.json                       # replay
curcuma -import_config run.json -cn_cutoff_bohr 7.0   # replay with override
```

Every command writes into a directory named `Basename.Method.Timestamp` with the output files and a `metadata.json`; `-bak FILE` copies a file back to the working directory, `-no_bmt` writes into the working directory. On Linux, Ctrl-C makes curcuma create an empty file `stop`; ConfScan and MD (and, with `-wf_save`, the SCF of the native xTB and QM methods) check for it, write a restart or state file and finish. A second Ctrl-C while `stop` exists ends the program at once.

Delta-ML (a cheap base method plus a learned correction, WIP): `-activelearn` fits, `-method deltaml:<model.json>` applies; start with [docs/DELTA_ML_QUICKSTART.md](docs/DELTA_ML_QUICKSTART.md). Saving and restarting the SCF state of the native xTB and QM methods (`-wf_save`, `-wf_restart`): [docs/WAVEFUNCTION_IO.md](docs/WAVEFUNCTION_IO.md). [docs/](docs/) holds one document per further feature. This README was shortened for 0.1.0; the longer earlier version (feature lists of the native QM engine, the GPU plugin steps, container walls, diagnostic switches) is kept in [docs/archive/README_before_0.1.0.md](docs/archive/README_before_0.1.0.md).

## For developers

New capabilities define their parameters with the Parameter Registry (`BEGIN_PARAMETER_DEFINITION` /
`PARAM` in the capability header); the build extracts them into the help, the JSON export and the
validation. See [docs/PARAMETER_SYSTEM.md](docs/PARAMETER_SYSTEM.md),
[docs/archive/PARAMETER_MIGRATION_GUIDE.md](docs/archive/PARAMETER_MIGRATION_GUIDE.md) and the reference
implementation `src/capabilities/analysis.h`. Each source directory has a `CLAUDE.md` with its design notes;
the root [CLAUDE.md](CLAUDE.md) holds the project rules, the open items and the validation traps, and
[docs/KNOWN_ISSUES_ARCHIVE.md](docs/KNOWN_ISSUES_ARCHIVE.md) the bug and validation history.

```sh
cd build && ctest --output-on-failure    # test suite
cd build && ctest -L structinv -j8        # generated property tests of the structure library (docs/STRUCTURE_TESTS.md)
```

## Please cite

Software: [conradhuebler/curcuma, Zenodo](https://doi.org/10.5281/zenodo.4302722).
For the conformer filter (`-confscan`): C. Hübler, *A conformational filter protocol for structures with topological symmetry*, ChemRxiv preprint (2026), [doi:10.26434/chemrxiv.15009180/v1](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15009180/v1).
For the native GFN1-xTB, GFN2-xTB and GFN-FF (validation against the Fortran references, governance, benchmarks): C. Hübler, *Agentic Reimplementation of Extended Tight-Binding and Force-Field Methods from Fortran: Validation, Governance, and Benchmarks in curcuma*, ChemRxiv preprint (2026), [doi:10.26434/chemrxiv.15013543/v1](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15013543/v1).
For the projected-CG charge equilibration of GFN-FF (`-gfnff.solve_method ppcg`): C. Hübler, *A Local-Inverse Constraint Preconditioner for Fragment-Constrained Charge Equilibration in GFN-FF*, ChemRxiv preprint (2026), [doi:10.26434/chemrxiv.15013542/v1](https://chemrxiv.org/doi/full/10.26434/chemrxiv.15013542/v1).
Please also cite the methods and programs you use; the most recent information is on their project pages.

- UFF: A. K. Rappe et al., J. Am. Chem. Soc. 114 (1992) 10024-10035. With the H4 hydrogen-bond correction (J. Chem. Theory Comput. 8, 141-151 (2012)), same parameters as for PM6-D3 for now.
- GFN-FF: S. Spicher and S. Grimme, Angew. Chem. Int. Ed. 59 (2020) 15665. DOI: 10.1002/anie.202004239
- GFN1-xTB: S. Grimme, C. Bannwarth and P. Shushkov, J. Chem. Theory Comput. 13 (2017) 1989.
- GFN2-xTB: C. Bannwarth, S. Ehlert and S. Grimme, J. Chem. Theory Comput. 15 (2019) 1652.
- D3: J. Chem. Phys. 132, 154104 (2010), https://doi.org/10.1063/1.3382344
- D4: E. Caldeweyher et al., J. Chem. Phys. 147 (2017) 034112, DOI: 10.1063/1.4993215; J. Chem. Phys. 150 (2019) 154122, DOI: 10.1063/1.5090222
- Atom reordering with molalign (optional, `-reorder -method molalign -molalignbin PATH`): [J. Chem. Inf. Model. 2023, 63, 4, 1157-1165](https://pubs.acs.org/doi/abs/10.1021/acs.jcim.2c01187)

Curcuma prints the references for the methods used in a run and writes them to `curcuma_citations.bib`.

## Licence

Curcuma is free software under the GNU General Public License, version 3 or later: see [LICENSE](LICENSE).

## Funding

The development of curcuma is funded by the Stiftung Innovation in der Hochschullehre.

![STIL Logo](https://github.com/conradhuebler/curcuma/raw/master/STIL_Funding.jpg)
