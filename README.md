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
| `gfn2-in-gfnff`, `gfn1-in-gfnff` | GFN2/GFN1-xTB for a region (e.g. a host-guest complex) inside a GFN-FF system (e.g. explicit solvent), subtractive QM/MM with mechanical embedding; AI-generated, one test droplet, closed shell, CPU | GFN-FF cost for the rest | see [docs/HYBRID_QM_FF.md](docs/HYBRID_QM_FF.md) | not production tested |
| `gfn2-pairs`, `gfn1-pairs` | native xTB as sum over single molecules and molecule pairs, for assemblies of separate molecules (also `-xtb.fragment_mode porth2` for `gfn2`); AI-generated, one test system class, closed shell, gas phase, CPU | parallel over pairs | see [docs/XTB_PAIRS.md](docs/XTB_PAIRS.md), [docs/XTB_FRAGMENTS.md](docs/XTB_FRAGMENTS.md) | not production tested |
| `gfn1` | GFN1-xTB, native | as `gfn2` | tblite and xtb 6.7.1; 14 of 16 small reference molecules within 1e-8 Eh of tblite | soon ready |
| `hf`, `lda`, `pbe`, `b3lyp`, `tpss`, `scan` (also with `-d4`), `hf-3c` | ab-initio QM, native, Gaussian basis | Hartree-Fock and Kohn-Sham with analytic gradients; open shell for `hf`, `hf-3c`, `lda`, `pbe`, `b3lyp` | ORCA 6.1 and PySCF on small molecules, see [docs/QM_STATUS.md](docs/QM_STATUS.md) | WIP |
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
- **EEQ solver of GFN-FF.** `-gfnff.solve_method ppcg` with the local-inverse preconditioner replaces the dense factorisation (`auto` chooses it from 500 atoms on): for 7320 atoms and 1502 fragments a step takes 520 ms on one CPU thread against 3.8 to 6.4 s with the dense solvers, 120 ms on 16 threads against 0.55 to 1.0 s, and 18 ms on one GPU against 0.6 to 1.3 s (RTX 5070 Ti). The local inverse lowers the iterations from 69 to 15 and the step time 1.8 to 2.5 times against the diagonal preconditioner. [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md)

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
- GFN-FF periodic boundary conditions (orthorhombic cell from a `unitcell a b c 90 90 90` comment line, CPU; `-gpu cuda` only as an opt-in hybrid with `-gfnff.gpu_periodic true`, gfnff and revgfnff, which also computes the virial for pressure and barostats and runs the Ewald sum on the device, [docs/REV_GFNFF_GPU.md](docs/REV_GFNFF_GPU.md) section 8) with Ewald electrostatics, pressure and Berendsen/C-rescale barostats (`-barostat`): 🤖 AI-implemented, machine-tested only, not human-tested; see [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) and [docs/NPT.md](docs/NPT.md). Native `gfn1`/`gfn2` with a unit cell give the periodic Gamma-point energy and gradient (image sums, Ewald Coulomb and multipoles; atomic virial, `-compute_pressure` and `-barostat` MD; 🤖 AI-implemented, machine-tested on a water dimer and water lattices only: gfn1 agrees with tblite, gfn2 deliberately deviates from tblite 0.4.0's alpha-dependent multipole Ewald; `-gpu cuda` runs the SCF eigensolve on the device with host-built periodic matrices, ROCm/Vulkan fall back to the CPU); see [docs/WP-PERIODIC-XTB.md](docs/WP-PERIODIC-XTB.md). Other methods ignore a unit cell. Native `hf`/DFT also run at the Gamma point with a cell (🤖 AI-implemented, machine-tested only; other native QM methods refuse a cell): [docs/QM_PERIODIC_2026-11.md](docs/QM_PERIODIC_2026-11.md).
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

> **GFN-FF inversion term and atom order (Oct 10, 2026):** `-gfnff.inversion_role_rule` controls the out-of-plane term's atom-order dependence. The PARAM default `reference` (plain `-method gfnff`) reproduces xtb/pprcht bit for bit, whose energies can differ by several kcal/mol between atom orders (a genuine symmetry bug in the reference, kept for port fidelity); `-method revgfnff`/`gfnff-rev` default to `orbit` instead (exactly order-independent and smooth, no measured accuracy cost). See [docs/GFNFF_INVERSION_ROLE_RULE.md](docs/GFNFF_INVERSION_ROLE_RULE.md).

Prebuilt binaries are on the [Releases page](https://github.com/conradhuebler/curcuma/releases): Linux x86_64 AppImages
for AVX2 and AVX512 CPUs and a Windows x86_64 archive. Every release is marked as a pre-release and is built by the CI
from one commit; the releases named `Curcuma CI (feature/...)` are builds of development branches.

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

```sh
cmake .. -DCMAKE_BUILD_TYPE=Release -G "MinGW Makefiles"
```

Standard MinGW has no OpenMP. [w64devkit](https://github.com/skeeto/w64devkit) provides a GCC with
OpenMP: install [CMake](https://cmake.org/download/), extract w64devkit, start `w64devkit.exe`, and
inside that terminal run `git clone --recursive ...`, `mkdir build`, `cd build`,
`cmake .. -DCMAKE_BUILD_TYPE=Release -G "MinGW Makefiles"`, `mingw32-make`. CMake then picks up
`-DUSE_OpenMP=ON` with the right `libgomp`. The Windows nightly build uses `-DUSE_PORTABLE_MATH=ON`,
see [docs/PORTABLE_ERF.md](docs/PORTABLE_ERF.md); native Windows runs have not been compared with Linux
results on a Windows machine.

### Bit-reproducible build (optional)

By default the compiler may fuse `a*b+c` into one FMA instruction (faster, results differ only in the last
bits). `-DCURCUMA_FP_CONTRACT_OFF=ON` compiles curcuma's own CPU code with `-ffp-contract=off`, so two
branches with the same arithmetic give bitwise equal results. Bitwise reference values hold only for the
build configuration they were made with. See [docs/FP_CONTRACTION.md](docs/FP_CONTRACTION.md).

### GPU acceleration (optional)

One backend per build directory (`release_cuda/`, `release_rocm/`, `release_vulkan/`); the default build
needs none of these. The backends are loaded at run time as plugins (`libcurcuma_{cuda,rocm,vulkan}.so`),
so a CPU-only run does not touch them.

- **CUDA** (`-DUSE_CUDA=ON`, run with `-gpu cuda`): NVIDIA CUDA toolkit (`nvcc`, cuSOLVER, cuBLAS, cudart). [docs/SQM_GPU.md](docs/SQM_GPU.md) `-method revgfnff -gpu cuda` runs as a host/device hybrid ([docs/REV_GFNFF_GPU.md](docs/REV_GFNFF_GPU.md); since Nov 17, 2026 with `hb_coop_term`/`hb_qassist` on the device, `-gfnff.rev_gpu_hb`; since Nov 29, 2026 also with `coulomb_14_oo_scale`, `rev_frag_soft_charge` and `rev_charge_state_ref`, section 10). `-gfnff.topology_mode react` joins the hybrid with the opt-in `-gfnff.rev_gpu_react true` (Dec 2026, 🤖 AI-generated, machine-tested; calls with a reaction in flight run on the CPU code, so hot reactive runs gain little: [docs/REV_GFNFF_REACT_GPU.md](docs/REV_GFNFF_REACT_GPU.md); since Dec 4, 2026 the react bond scan runs on a Verlet list (CPU-tested; the GPU wrapper calls the same host scan), bit-identical to the full scan, `-gfnff.react_scan_neighbor_list false` restores the O(N^2) loop, section 8).
- **ROCm / HIP** (`-DUSE_ROCM=ON -DCMAKE_PREFIX_PATH=/opt/rocm -DROCM_GPU_ARCH=gfxNNNN`): `hip-runtime-amd`, `rocm-llvm`, `rocm-device-libs`, `rocminfo`, `rocblas`, `rocsolver`. [docs/SQM_ROCM.md](docs/SQM_ROCM.md)
- **Vulkan** (`-DUSE_VULKAN=ON`): `vulkan-icd-loader`, `vulkan-headers` and a driver with `shaderFloat64`; no ROCm needed on AMD. [docs/SQM_VULKAN.md](docs/SQM_VULKAN.md)
- **Several GPUs**: `-gpu_device N` pins a run; batch runs spread over the visible devices (`-gpu_devices`, `-gpu_workers_per_device`); one large molecule can be split over several GPUs. [docs/MULTI_GPU.md](docs/MULTI_GPU.md), [docs/GPU_TUNING.md](docs/GPU_TUNING.md)
- **GFN-FF EEQ solver**: `-gfnff.solve_method auto|cholesky|ppcg|pcg|lu|ldlt|sytrf|batched` (flat `-solve_method`; the older `-eeq_solver.solve_method` and `-gfnff.solve` are still accepted) picks the charge solver; `auto` switches to `ppcg` at 500 atoms and never takes `sytrf`, the solve of the Fortran reference (dsytrf + dsytrs on the augmented matrix). The names mean the same on the CPU and with `-gpu cuda`; `-gpu rocm` accepts `auto`, `cholesky`, `ppcg` and `sytrf`. `batched` drops cross-fragment Coulomb (inexact). [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md)
- **revgfnff charge-state reference** (Nov 2026, 🤖 AI-generated, machine-tested, opt-in `-gfnff.rev_charge_state_ref true`): reference energy per charged EEQ group (first subset: anions F, Cl, O, N, C, S; PA26 cation elements), makes proton affinities and proton transfers between differently charged species comparable; CPU only. [docs/REV_GFNFF_CHARGE_STATE_REF.md](docs/REV_GFNFF_CHARGE_STATE_REF.md)
- **revgfnff preset B2** (Dec 6, 2026, operator decision, 🤖 AI-generated, machine-tested): `-method revgfnff` uses a shallower localised pi bond (`rev_well_strength_pi 0.555`) and removes the 4-ring stiffness premium from the bond depth (`rev_well_strength_ring4 0.074`) on top of B1s: Diels-Alder reaction energies (DARC) 53.2 -> 24.7 kcal/mol MAD, PArel 27.8 -> 31.0 worse; `-gfnff.rev_preset b1s` restores the Dec 1 default.
- **revgfnff preset B1s** (Dec 1, 2026, operator decision, 🤖 AI-generated, machine-tested): `-method revgfnff` now also sets the `strength` bond well (ionic depth 8, H-bond ring rule 7), the halogen-bond rules K2 and the proton-transfer rules P1-P3 and soft fragment charges; explicit flags win, `-gfnff.rev_preset b0` restores the earlier preset. [docs/REV_GFNFF_RULES_OVERVIEW.md](docs/REV_GFNFF_RULES_OVERVIEW.md)
- **revgfnff EEQ short-contact regularisation** (Dec 2026, 🤖 AI-generated, machine-tested, opt-in `-gfnff.eeq_phase2_reg true`): removes the Phase-2 EEQ charge pole at H...H/O-H contacts below about 0.65 A that let charged react MD collapse; CPU only (GPU falls back to the CPU). [docs/REV_GFNFF_EEQ_PHASE2_REG.md](docs/REV_GFNFF_EEQ_PHASE2_REG.md)
- **revgfnff soft fragment charges** (Nov 2026, 🤖 AI-generated, machine-tested, on in the revgfnff preset since Dec 1, 2026, `-gfnff.rev_frag_soft_charge`): touching fragments of a charged system exchange Phase-2 charge through a bond-order conductance (anionic SN2 transition states); CPU only. [docs/REV_GFNFF_FRAG_SOFT_CHARGE.md](docs/REV_GFNFF_FRAG_SOFT_CHARGE.md)
- **GFN-FF external charges** (Nov 2026, 🤖 AI-generated, machine-tested): `-gfnff.charge_source file -gfnff.charge_file q.json` or `-gfnff.charge_source method -gfnff.charges_method gfn2` replaces the EEQ charges (`-gfnff.charge_scope all|phase2|phase1`) for `gfnff` and `revgfnff`, CPU only; `-gfnff.charges_fragment_project eeq` shifts them per fragment onto the EEQ fragment charges (no transfer between fragments, ensemble kept); `scripts/make_charges.py` writes the file from a curcuma or ORCA output. [docs/EXTERNAL_CHARGES.md](docs/EXTERNAL_CHARGES.md)
- **revgfnff react with metals** (Nov 2026, 🤖 AI-generated, machine-tested, opt-in `-gfnff.rev_metal_form_guard true`): pairs with a metal end join the react bond list only at 1.31x the covalent sum, which removes most of the rebuild storm of metal clusters (Doebereiner Pt4: 714-1966 instead of 64911-168957 rebuilds per 20 ps); measure react dE_jump with `-gfnff.disp_c6_fused false` (same trajectory, no fused-D4 artifact); see [docs/REV_GFNFF_PT_STORM.md](docs/REV_GFNFF_PT_STORM.md).
- **revgfnff react, faster corner blend** (Dec 2026, 🤖 AI-generated, machine-tested, opt-in `-gfnff.react_skip_zero_weight_corners true`): topology corners with exactly zero blend weight are not evaluated; same trajectories bit for bit, 1.1-1.4x faster in hot reactive runs; profile of the react bookkeeping in [docs/REV_GFNFF_REACT_R5.md](docs/REV_GFNFF_REACT_R5.md).
- **revgfnff react fragment-charge ensemble, variant cap** (Nov 2026, 🤖 AI-generated, machine-tested): `-gfnff.react_frag_max_variants N` (opt-in) releases unused charge variants (least recently used, weight 0 in the step, energy unchanged); `-gfnff.react_frag_variant_limit` (default 256) stops a run whose variants would otherwise grow without bound (10 GB in 1 ps on a 96-atom water cluster). [docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md](docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md)
- **UFF/QMDFF external charges** (Nov 2026, 🤖 AI-generated, machine-tested): the same `-charge_source file|method` switches turn on a point-charge Coulomb term for `uff`, `uff-d3` and `qmdff` (which have none otherwise). [docs/EXTERNAL_CHARGES.md](docs/EXTERNAL_CHARGES.md#qmdffuff)
- **Tuning**: every performance knob is a CLI flag; `python scripts/tuning_sweep.py mol.xyz --method gfn2 [--gpu cuda]` measures them on your machine and checks that no setting changes the energy.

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

Every command writes into a directory named `Basename.Method.Timestamp`, for example
`water.opt.20261001_091303/`, with the output files and a `metadata.json`. `-bak FILE` copies a file back
to the working directory, `-no_bmt` writes into the working directory.

```sh
curcuma -opt water.xyz -method gfnff -bak water.opt.xyz
```

### Stopping a run

On Linux, Ctrl-C makes curcuma create an empty file `stop`. ConfScan and MD check for it,
write a restart file and finish. A second Ctrl-C while `stop` exists ends the program at once.

### Delta-ML: cheap method with a learned correction (experimental)

Learns `E_ref - E_base` for one molecule (ACSF descriptor, sparse kernel ridge) and adds it to a cheap base method, usually GFN-FF
with a GFN2 or DFT reference. Measured on four molecules (GFN2 reference unless noted): held-out forces 1.7x to 4.2x better than
GFN-FF (1.8x to 2.8x against r2SCAN-3c), conformer minima also from unseen basins ordered better, NVE dynamics conserves energy as
well as GFN-FF (n=1 per molecule) and samples at the GFN2 energy level. Not shown: that the lowest conformer is found more reliably,
that a pre-optimisation before GFN2 beats a GFN-FF pre-optimisation, that MD torsion populations are closer to GFN2, or that the
model energy at its own optimum can be trusted. Not tested: reactions or topology changes, charged and open-shell systems, other
molecules, transfer between molecules. Cost 10 to 20 times GFN-FF per step (3 to 5 per cent of a GFN2 step; two molecules, measured under load). The fit also writes an energy-only model
(`.deltaml.energy.json`, for `-sp` energies, not for `-opt`/`-md`).

```sh
curcuma -activelearn frames.xyz -method gfnff -ref_method gfn2 -threads 8          # fit
curcuma -activelearn other.xyz -al_mode test -model frames.deltaml.json           # check on fresh frames
curcuma -opt mol.xyz -method deltaml:frames.deltaml.json                          # use
```

AI-generated, machine-tested; human production testing pending. Start with [docs/DELTA_ML_QUICKSTART.md](docs/DELTA_ML_QUICKSTART.md)
(what works, worked example, failures); details in [docs/DELTA_ML.md](docs/DELTA_ML.md).

### More

[docs/](docs/) holds one document per feature: the SCF modes ([docs/SCF_MODES.md](docs/SCF_MODES.md)),
spin polarisation of native GFN1/GFN2 ([docs/SPIN_POLARISATION.md](docs/SPIN_POLARISATION.md)), the opt-in GFN1/GFN2 SCF preconditioner `-scf_precond frag`, with segmentation of large molecules ([docs/SCF_PRECOND.md](docs/SCF_PRECOND.md), experimental),
the CPU speed levers `-xtb.fast_cpu` of native GFN1/GFN2 (on by default since Nov 30, 2026, not bit-identical to the old path that `-xtb.fast_cpu false` restores; pdiag, place and icut opt-in; tested on few systems, [docs/SQM_THREADING.md](docs/SQM_THREADING.md)),
solvation ([docs/SOLVATION.md](docs/SOLVATION.md)), temperature ramps
([docs/TEMPERATURE_RAMP.md](docs/TEMPERATURE_RAMP.md)), large-system MD
([docs/MD_LARGE_SYSTEMS.md](docs/MD_LARGE_SYSTEMS.md)), the per-step MD CSV file ([docs/MD_CSV_OUTPUT.md](docs/MD_CSV_OUTPUT.md)), PLUMED ([docs/PLUMED_HELP.md](docs/PLUMED_HELP.md)),
reactive GFN-FF MD ([docs/GFNFF_REACT_TOPOLOGY.md](docs/GFNFF_REACT_TOPOLOGY.md), experimental; charged multi-fragment
systems with opt-in `-gfnff.react_frag_charge_ensemble`, [docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md](docs/REV_GFNFF_REACT_FRAG_ENSEMBLE.md)), counter-ions as closed-shell ions in the GFN-FF charge placement (opt-in `-gfnff.frag_charge_counterion`, [docs/REV_GFNFF_Q55_COUNTERION_PLACEMENT_2026-12-22.md](docs/REV_GFNFF_Q55_COUNTERION_PLACEMENT_2026-12-22.md), experimental), NEB-MD free-energy
barriers and rates (`-nebmd.pipeline`, [docs/NEB_MD.md](docs/NEB_MD.md), AI-generated, machine-tested, validated on ethane only), benchmark
sets ([docs/TESTSET_RETRIEVAL.md](docs/TESTSET_RETRIEVAL.md)).

Saving and restarting the SCF state of the native xTB and QM methods (`-wf_save`, `-wf_restart`): [docs/WAVEFUNCTION_IO.md](docs/WAVEFUNCTION_IO.md).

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
