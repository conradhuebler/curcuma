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

**Methods** (`-method NAME`; `curcuma -help methods` lists every method with implementation, status, gradient and GPU support, `curcuma -methods` what your build provides). Native methods are 🤖 ⚙️:

| Method | Kind | Use | What it was compared with | Status |
|---|---|---|---|---|
| `gfnff` | GFN-FF force field, native | **default of every capability**; fast (milliseconds per gradient) | pprcht/gfnff (the port source) and xtb 6.7.1, see the test sets below | soon ready |
| `gfn2` | GFN2-xTB, native | the accurate choice, about 100x slower than `gfnff` | tblite and xtb 6.7.1; 15 of 16 small reference molecules within 1e-8 Eh of tblite | soon ready |
| `gfn1` | GFN1-xTB, native | as `gfn2` | tblite and xtb 6.7.1; 14 of 16 small reference molecules within 1e-8 Eh of tblite | soon ready |
| `hf`, `lda`, `pbe`, `b3lyp`, `tpss`, `scan` (also with `-d4`), `hf-3c` | ab-initio QM, native, Gaussian basis | Hartree-Fock and Kohn-Sham with analytic gradients; open shell for `hf`, `hf-3c`, `lda`, `pbe`, `b3lyp` | ORCA 6.1 and PySCF on small molecules, see [docs/QM_STATUS.md](docs/QM_STATUS.md) | WIP |
| `mp2`, `ri-mp2`, `lmp2`, `ccsd`, double hybrids (`b2plyp`, `dsd-*`, ...) | correlated ab-initio QM, native | correlation on top of the native Hartree-Fock or Kohn-Sham | see [docs/QM_STATUS.md](docs/QM_STATUS.md) | WIP |
| `deltaml` | Delta-ML | a base method plus a learned correction; needs a trained model (`-deltaml.model`) | held-out tests on three molecules, [docs/DELTA_ML_SAMPLING_2026-10.md](docs/DELTA_ML_SAMPLING_2026-10.md) | WIP |
| `pm3`, `am1`, `mndo`, `pm6` | NDDO, native | semi-empirical | PM3/AM1/MNDO: 21 of 21 tests against Ulysses | |
| `eht`, `uff`, `qmdff` | Hückel, force fields | | machine-tested only | |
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
- GFN-FF periodic boundary conditions (orthorhombic cell from a `unitcell a b c 90 90 90` comment line, CPU; `-gpu cuda` only as an opt-in hybrid with `-gfnff.gpu_periodic true`, which also computes the virial for pressure and barostats) with Ewald electrostatics, pressure and Berendsen/C-rescale barostats (`-barostat`): 🤖 AI-implemented, machine-tested only, not human-tested; see [docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md) and [docs/NPT.md](docs/NPT.md). Native `gfn1`/`gfn2` with a unit cell give the periodic Gamma-point energy and gradient (image sums, Ewald Coulomb and multipoles; atomic virial, `-compute_pressure` and `-barostat` MD; 🤖 AI-implemented, machine-tested on a water dimer and water lattices only: gfn1 agrees with tblite, gfn2 deliberately deviates from tblite 0.4.0's alpha-dependent multipole Ewald; `-gpu cuda` runs the SCF eigensolve on the device with host-built periodic matrices, ROCm/Vulkan fall back to the CPU); see [docs/WP-PERIODIC-XTB.md](docs/WP-PERIODIC-XTB.md). Native `hf`, `lda`, `pbe`, `b3lyp`, `tpss` and `scan` with an orthorhombic cell give the Gamma-point RHF/RKS and UHF/UKS energy (DFT on an own periodic grid, compared with PySCF on the same points; charged cells only with `-qm.pbc_charged background`; virial, `-compute_pressure` and the barostats) (density-fitted J/K with the def2-universal-JKFIT aux, G = 0 removed, exxdiv ewald: PySCF's GDF convention, agreement <= 1e-10 Eh on 7 cells; analytic gradient (FD gate <= 1e-7 Eh/A), so `-opt`/`-md` run, no virial, Nov 2026, 🤖 AI-implemented, machine-tested only, [docs/QM_PERIODIC_2026-11.md](docs/QM_PERIODIC_2026-11.md); `-gpu cuda` runs the setup fit, the factorised J/K and most of the gradient on the device, Dec 2026, machine-tested on one RTX 5090); the other native QM methods refuse a cell. Other methods ignore a unit cell.
- Open-shell systems work for `gfn1`/`gfn2` (`-spin N`, N = number of unpaired electrons). `-spin N` alone fills one orbital set with two Fermi fillings; `-xtb.spin_polarization true` adds the tblite spin polarisation (two Fock matrices, CPU and Broyden only, AI-implemented, machine-tested): [docs/SPIN_POLARISATION.md](docs/SPIN_POLARISATION.md).
- GPU backends (`-gpu cuda|rocm|vulkan`) are optional and off by default. CUDA has been run on an NVIDIA H200, RTX 5090, RTX 5080, RTX A4500 and GTX 1660; ROCm on a Radeon 890M (gfx1150) and a Radeon RX 9060 XT (gfx1200); Vulkan is opt-in and brings no speed-up. A GPU run that falls back to the CPU says so after the run (`-gpu_strict true` stops instead).
- Results of the native methods can differ in the last digits from tblite/xtb in documented places (`-xtb.sto6g_legacy_4sp`, `-xtb.d4_atm_cutoff 40.0` reproduce xtb's choices).
- Molecular dynamics times recorded with versions before the fix of 2026-09 (`ef462fcf`) run 1.9516 times too long; multiply them by that factor.
- GFN-FF writes its perceived topology to `<basename>.topo.json` next to the input and reads it again. Delete the file after changing the geometry file in a way that alters bonding.

**Capabilities** (each prints its options with `curcuma -<capability>` without arguments): single point
`-sp`, optimisation `-opt`, Hessian and frequencies `-hessian`, molecular dynamics `-md` (thermostats,
RATTLE, temperature ramps, PLUMED metadynamics), conformer search `-confsearch` and filtering `-confscan`,
RMSD with atom reordering `-rmsd`, docking `-dock`, interaction energies `-interaction`, counter-ion placement `-ionize`, streaming trajectory properties `-trajprops`, implicit solvation
(ALPB/GBSA, ddCOSMO, tblite's CPCM and CPCM-X single points with the CPCM-X solvent database, AI-generated and machine-tested, for native GFN1/GFN2, ALPB for GFN-FF), trajectory and structure analysis `-analysis`.

## Download and requirements

**Native ab-initio QM is work in progress (WIP).** 🤖 AI-generated and ⚙️ machine-tested only, not tested by a human in production; check results against an external program: [docs/QM_STATUS.md](docs/QM_STATUS.md).

Native ab-initio QM engine (**WIP**; `hf`, `hf-3c`, `lda`, `pbe`, `b3lyp` and the methods below — no external dependency required; Gaussian-basis 1e integrals + 4-centre ERIs (McMurchie-Davidson, shell-quartet blocked, Schwarz-screened, OpenMP) and a closed-shell RHF SCF (open shell: UHF/UKS for `hf`, `hf-3c`, `lda`, `pbe`, `b3lyp` with `-spin <unpaired electrons>`, Nov 2026, [stage 5b](docs/NATIVE_QM_IMPLEMENTATION.md#stage-5b-open-shell-uhf-and-uks-nov-2-2026); with `-gpu cuda` J/K, V_xc and gradient on the device, SCF loop on the host, [stage 6a](docs/QM_GPU_ROADMAP.md#44-open-shell-uhf-and-uks-on-the-device-nov-2026-stage-6a)), integral-direct above ~150 basis functions (`-qm.scf_direct`); analytic gradient, so `-opt` works; H-Rn since Nov 2026, Rb-Rn with the def2-ECP):
- **hf** : closed-shell RHF, matches ORCA 6.1 HF/def2-SVP on 10/10 validation molecules within 4e-9 Eh; engine settings under `-qm.*` (e.g. `-qm.basis MINIX -qm.threads 4`; the old `-dft.*` scope still works); since Oct 25, 2026 a faster CPU integral kernel (Hermite-matrix McMurchie-Davidson, energies unchanged to 10 decimals): C80H162/def2-SVP 712 -> 213 s on 24 threads (ORCA 6.1: 471 s), anthracene 219 -> 48 s on one thread (ORCA: 43 s, at the tighter convergence test of the comparison), see [docs/QM_TIMING_ORCA_PYSCF_2026-10.md](docs/QM_TIMING_ORCA_PYSCF_2026-10.md)
- **Analytic Hessian for hf** (Nov 2026, opt-in `-hessian -method hf -hessian.analytic true`): closed-shell RHF second derivatives with coupled-perturbed HF (CPU, all-electron, s-f shells; other cases fall back to the numerical Hessian with a warning); vs the finite difference of the own analytic gradient <= 1.1e-8 Eh/Bohr^2 and vs PySCF 2.14 <= 9e-8 Eh/Bohr^2 (H2O, NH3, CH4, HF, H2CO, H2S, HCl, def2-SVP/TZVP), frequencies at the minima equal PySCF's to 1.4e-4 cm^-1; the numerical Hessian stays the default; AI-generated, machine-tested ([docs/QM_HF_HESSIAN.md](docs/QM_HF_HESSIAN.md))
- **hf-3c** : native HF-3c = HF/MINIX + D3(BJ) + gCP + SRB (Sure & Grimme 2013); every term matches PySCF + simple-dftd3 to ≤4e-11 Eh on 17 molecules, H2O total within 4.3e-10 Eh of ORCA 6.1; analytic gradient ≤2e-10 Eh/Bohr vs PySCF + simple-dftd3, `-opt -method hf-3c` reaches their minimum to 1e-6 Å. The external ORCA version is `orca-hf-3c`
- **DFT quadrature grid** (Oct 30 2026, used by `lda`, `pbe` and `b3lyp`): atom-centred Treutler-Ahlrichs x Lebedev grid with Becke partition (`-qm.grid sg0|sg1|sg2|sg3|<n_rad>x<n_ang>`, `-qm.grid_radial`, `-qm.grid_partition`, `-qm.grid_radii_adjust`), unpruned; points and weights match PySCF 2.14 to 8e-13, the HF density integrates to N_el within 1e-4 (sg1) to 2e-6 (sg3) up to benzene; AI-generated, machine-tested ([WP4](docs/DFT_ROADMAP/WP4_dft_grid_becke.md))
- **Basis-set citations** (Oct 27 2026): a native QM run registers the references of the basis sets it loads (def2, def2-universal-JFIT/JKFIT, MINIX, Basis Set Exchange) and prints them at the end; BibTeX in `curcuma_citations.bib`.
- **Built-in basis sets** (Nov 2026): all def2 orbital sets (def2-SVP ... def2-QZVPPD, def2-mTZVP/-mTZVPP), all def2 fitting sets (def2-universal-JFIT/-JKFIT, def2-SV(P)-JKFIT, def2-mTZVPP-RIJ, def2-*-RIFIT = ORCA def2-*/C) and the def2 ECP for every element the Basis Set Exchange has, plus MINIX and MINIX-ECP (H-Rn, as ORCA 6.1 composes them; Nov 2026), are compiled into the binary (BSD-3, [notices](docs/THIRD_PARTY_NOTICES.md)); a file of the same name in the search path wins. The engine runs H-Rn with s, p, d, f and g shells (f/g since Nov 2026; on the CPU the two-electron gradient of an f/g basis takes a Hermite-matrix kernel with the density screen of the device since Nov 4 2026, H2O/def2-QZVPP 2e gradient 14.7 -> 1.2 s on one thread, and stored-tensor J/K are one pass, [CPU f/g](docs/NATIVE_QM_IMPLEMENTATION.md#cpu-fg-speed-nov-4-2026), AI-generated, machine-tested; on `-gpu cuda` the ERI, J/K and gradient kernels take f/g shells too since Nov 3 2026, [stage 6b](docs/QM_GPU_ROADMAP.md#45-f-and-g-shells-on-the-device-nov-2026-stage-6b), AI-generated, machine-tested on one RTX 5090); Na-Kr all-electron and Rb-Rn with the semi-local def2-ECP (`-qm.ecp`, Nov 2026; HF energies vs PySCF <= 4e-11 Eh (XeF2: PySCF 2.7e-9 / 1.6e-6 Eh off curcuma and ORCA) and vs ORCA 6.1 <= 6.1e-8 Eh on 25 small closed-shell molecules, analytic gradients incl. the ECP, on `-gpu cuda` the ECP matrix and gradient run on the device since Nov 4 2026 (`-qm.gpu_ecp`, SnI4 def2-TZVP energy + gradient 27.5 -> 11.9 s, [4.6](docs/QM_GPU_ROADMAP.md#46-ecp-matrix-and-ecp-gradient-on-the-device-nov-2026)); AI-generated, machine-tested, [stage 4](docs/NATIVE_QM_IMPLEMENTATION.md#stage-4-elements-beyond-ne-and-def2-ecp-nov-1-2026)).
- **SCF convergence** (default changed Oct 25 2026): the RHF stops when the energy change (< 1e-8 Eh), the orbital gradient (< 1e-5; 3e-7 for gradients and mp2/ri-mp2/lmp2/ccsd) and the density change (< 1e-4) are all small (`-qm.scf_convergence auto`); before only `||dP||_F < 1e-6` (`-qm.scf_convergence density -qm.scf_threshold 1e-6`). 30-37 % fewer iterations, HF energies unchanged to 1e-10 Eh on benzene..C80H162; AI-generated, machine-tested ([docs/QM_SCF_CONVERGENCE_2026-10.md](docs/QM_SCF_CONVERGENCE_2026-10.md)); since Oct 27, 2026 the shared SCF flags of the semi-empirical methods also reach the native QM methods (`-scf_threshold`, `-scf_max_iterations`, `-scf_mode diis|adiis|plain`, `-scf_damping`, `-scf_diis_start`, `-scf_diis_subspace`, `-scf_allow_unconverged`; `-qm.<name>` wins, see [docs/SCF_MODES.md](docs/SCF_MODES.md)), `-qm.diis_start`/`-qm.diis_subspace` are now `-qm.scf_diis_start`/`-qm.scf_diis_subspace` (old names still accepted), and an unconverged HF/HF-3c SCF is an error unless `-scf_allow_unconverged true`; `-scf_extrapolation aspc` predicts the start density of fixed-step MD from the last densities (about 9 % fewer SCF iterations on a methanol MD; [doc](docs/QM_SHARED_SCF_INFRA_2026-10-27.md)); energy-only HF skips the final J/K build when the last full build already meets the test (`-qm.scf_verified_stop`, default on, 5-6 % less wall time, energies within 1e-10 Eh)
- **SCF robustness** (Nov 2026, opt-in, AI-generated, machine-tested): level shift `-qm.scf_level_shift <Eh>` (also `-scf_mode level-shift`; converged result independent of the shift) and wavefunction stability analysis `-qm.scf_stability check|follow` (lowest eigenvalue of the real orbital Hessian for RHF -> RHF, RHF -> UHF and UHF -> UHF; `follow` rotates along an unstable mode and re-runs the SCF, e.g. stretched H2 to the broken-symmetry UHF); eigenvalues and followed energies match PySCF on the test set, [docs/QM_SCF_LEVEL_SHIFT_STABILITY_2026-11.md](docs/QM_SCF_LEVEL_SHIFT_STABILITY_2026-11.md).
- **GPU** (`-gpu cuda`): ERI tensor and J/K on the device; when the tensor does not fit, integral-direct J/K on the device (`-qm.gpu_direct auto|on|off`); from 200 basis functions the whole SCF loop stays on the device (`-qm.gpu_scf auto|on|off`, small gain, J/K dominate); both parts of the analytic gradient run on the device too (`-qm.gpu_grad auto|on|off` two-electron, `-qm.gpu_grad1e auto|on|off` one-electron; benzene HF/def2-SVP `-opt` 10 s vs 77 s on 24 CPU threads); exact integral-direct SCF of C80H162 (1930 functions) in 130 s and C120H242 (2890) in 306 s on one RTX 5090 (Oct 19, 2026: sorted shell-pair lists, `-qm.scf_guess atom` start density, `-qm.scf_early_screening`, `-qm.eri_prim_density`; energies unchanged to 10 decimals); since Oct 20, 2026 thread-per-quartet McMurchie-Davidson kernels for all integral classes (SCF loop 4.2x faster, C120H242 116 s, energies unchanged to 10 decimals) and FP32 integrals in the early SCF phase (`-qm.gpu_eri_precision fp64|fp32|mixed|auto`, `-qm.gpu_fp32_switch`; auto = mixed on GeForce-class cards from 150 functions; convergence and the final energy from FP64 builds, within 2e-10 Eh of FP64; another 10-23 % of the SCF loop, C120H242 112 s); since Oct 25, 2026 the default `-gpu cuda` path checks the tensor size against the card before building any table (C80H162 197 -> 30 s without `-qm.gpu_direct on`); since Oct 30, 2026 `lda`/`pbe`/`b3lyp` run V_xc, the SCF loop and the gradient on the device too (`-qm.gpu_xc`, caffeine b3lyp SCF 12.6 -> 3.2 s, gradient 82 -> 5.2 s vs 8 CPU threads); AI-generated, machine-tested on one RTX 5090, see the GPU roadmap below
- **Density fitting** (`-qm.ri j|jk`, default off): RI-J (Coulomb fitted, exchange exact) or RI-JK (both fitted) with def2/J resp. def2/JK (H-Ne); a method variant (RI error 5e-6 to 4e-5 Eh per atom on the test molecules), energies match PySCF to 1e-10 Eh and ORCA 6.1 to 2e-9 Eh; RI-JK makes HF several times faster on the CPU (naphthalene 25 vs 406 ms per Fock build on 16 threads) with O(n^2 N_aux) memory (3-index tensor stored as packed n(n+1)/2 pairs); analytic RI gradient for `-opt` (vs PySCF <= 6.1e-11 Eh/Bohr, anthracene RI-JK 2e gradient 0.6 s vs 43 s exact on 16 threads); contractions on the GPU with `-gpu cuda` (metric solve optionally too, `-qm.gpu_ri_fit on`); heptacene (510 basis functions) 19 s on 16 threads, 12 s with the GPU, C40H82 (970) 62 s with the tensor on a 32 GB card; resource-saving modes since Oct 19 2026: `-qm.ri_storage batched` (automatic above `-qm.ri_max_memory_mb`; recomputed 3-index integrals, K from half-transformed integrals, same energies to 1e-10 Eh, several times slower per build), `-qm.gpu_ri_stream` (tensor in host memory, streamed to the card), `-qm.ri_mixed_precision` (FP32 tensor, FP64 corrections, final energy FP64) and `-qm.ri_fit_radius` (local exchange fit, an approximation with a measured error); since Oct 25 2026 the RI memory limit `-qm.ri_max_memory_mb` defaults to 0 = available host memory minus max(8 GB, 15 %) (was 16000 MB), so the stored tensor and RI-MP2 run by default where the machine holds them (C40H82 RI-JK 177 -> 74 s CPU, RI-MP2 C40H82 no longer stops; [timing doc](docs/QM_TIMING_ORCA_PYSCF_2026-10.md)); AI-generated, machine-tested ([WP10](docs/DFT_ROADMAP/WP10_korrelation_ri_mpn_ccsd.md)); CPU J/K loop `-qm.ri_kernel blocked` (Nov 2026; the default since Nov 8 2026, `classic` = the old loop): same J/K in another order, 1.4x-1.6x faster per build at 24 threads (C16H34/TZVP 519 -> 319-337 ms), 1.1x-1.2x at 8, tuned on one machine ([doc](docs/QM_RI_KERNEL_2026-11.md)); since Nov 8 2026 also a thread-count-independent dynamic schedule (`-qm.ri_schedule dynamic`, J/K bitwise the same at 1-24 threads, 5-6 % per build on the 8P+16E machine) and an idempotent start density for RI-JK (`-qm.scf_guess_idempotent`, first build at the cost of a steady-state one): C32H66/def2-SVP 1957 -> 1120-1180 ms per build, 29.4 -> 20.4-21.2 s wall, C16H34/def2-TZVP 533 -> 298 ms, 9.1 -> 6.6 s, C64H130/def2-SVP 474 -> 327 s (exact integral-direct 110 s), energies within 1e-10 Eh of the old default; AI-generated, machine-tested ([doc](docs/QM_RI_SPEED_2026-11.md)); RI-JK setup (Nov 19 2026): tensor zero-fill and normalisation no longer single-threaded passes, `-qm.ri_fit_solve skip` (default, same bits) leaves all-zero column chunks out of the fit solve, opt-in `compact` solves only the non-zero columns (last bits differ): C64H130/def2-SVP setup 100 -> 59 s (default) / 25 s (compact), one machine, AI-generated, machine-tested ([doc](docs/QM_RI_SETUP_2026-11.md)); since Nov 19 2026 the CPU RI-JK build stores and multiplies only the non-zero columns of the fitted tensor (`-qm.ri_colcompact auto|true|false`, exact, default `auto`: orbital shells reordered so that the non-zero pairs form a band; measured on one machine at 24 threads: C64H130/def2-SVP 19.8 -> 9.3 s per build and 68 -> 11 GB, C32H66 1.15 -> 0.77 s, (H2O)20 -9 %, benzene unchanged; C64H130/def2-TZVP, 218 GB packed, runs stored with 36 GB); AI-generated, machine-tested ([doc](docs/QM_RI_COLCOMPACT_2026-11.md)); since Nov 20 2026 the rank update K += X X^T runs in column panels (`-qm.ri_rank_tile`, default 160, 0 = one SYRK) and the row blocks of the compact kernel follow the band (`-qm.ri_row_blocks band|fixed`), both exact: C32H66 and C64H130/def2-SVP -11 % per build, smaller systems -2 to -7 %, one machine with MKL, AI-generated, machine-tested ([doc](docs/QM_RI_RANKUPDATE_2026-11.md)); opt-in sparse fitted tensor `-qm.ri_sparse_threshold` (Nov 2026, an approximation: tiles of B below the threshold dropped; at 1e-8 <= 2.3e-8 Eh from the dense RI-JK on alkanes to C64H130 and water clusters, C64H130/def2-SVP 19 % of the tensor stored, 1.9x per build, 69 -> 16 GB; compact molecules gain little); AI-generated, machine-tested ([doc](docs/QM_RI_SPARSE_2026-11.md)); two measured-and-rejected experiments stay in the code for transparency, off by default and not recommended: occ-RI-K `-qm.ri_occ_threshold` ([doc](docs/QM_RI_OCCK_2026-11.md)) and Q-index compression `-qm.ri_qcomp_threshold` ([doc](docs/QM_RI_QCOMP_2026-11.md)) Opt-in `-qm.ri_k_local true` (Nov 21 2026, an approximation): local RI-K with a set of exchange blocks fixed after the second SCF build (`-qm.ri_k_tau`, default 1e-6: |dE| <= 2e-10 Eh/atom vs dense RI-JK on five test systems, same iteration count); HF/def2-SVP at 24 threads C64H130 64.7 s against 120.1 s dense RI-JK and 99.7 s exact, (H2O)40 40.8 s against 46.4 s and 40.1 s (no gain over the exact path there); with Boys orbitals in the selection (`-qm.ri_k_loc boys`, the default since Nov 22 2026; `pm` before) 60.3 s and 36.7 s (|dE| <= 7e-10 Eh/atom); after the kernel work of Nov 22 2026 (tile order of the tensor, J summed in the batches, in-place pair kernel; same energies) 55.0 s against 99.6 s exact and 116.1 s dense for C64H130 and 31.7 s against 39.7 s exact and 42.7 s dense for (H2O)40 (n = 3, one machine); closed shell only, AI-generated, machine-tested ([doc](docs/QM_RI_LOCALK_2026-11.md)); gradients (Nov 22 2026): without further options the gradient is the dense RI gradient at the truncated density (within 1.0e-7 Eh/Angstrom of the dense RI-JK gradient at tau 1e-6 on five systems, up to 7.3e-6 at 1e-5, refused above 1e-6); `-qm.ri_k_polish true` ends each SCF on dense builds and returns the dense RI-JK energy and gradient at any tau (3-6 more dense SCF iterations per gradient SCF; C64H130 gradient run 338 s against 382 s dense, no gain on C32H66 or (H2O)40). RI setup since Nov 22 2026: table-driven kernel for the 3-index integrals (`-qm.ri_3c_kernel tables`, default; `reference` = the earlier kernel, integrals equal to rounding) and the metric Cholesky beside the integrals, setup 19-27 % shorter on four test systems (C64H130/def2-SVP 18.4 -> 14.5 s), same energies to 1e-10 Eh; AI-generated, machine-tested ([doc](docs/QM_RI_SETUP_2026-11.md), section 7). `auto` applies to Hartree-Fock only (not Kohn-Sham: it slowed b3lyp RI-JK, see docs/QM_B3LYP_RI_CONVERGENCE_2026-11.md); `-qm.scf_guess_idempotent true|false` forces it on or off. GPU RI-JK (Nov 28 2026, opt-in, AI-generated, machine-tested on one RTX 5090): `-qm.gpu_ri_kernel compact` (the column-compact tensor on the device), `-qm.gpu_ri_emulation on` (cuBLAS FP64 emulation of the exchange GEMMs) and `-qm.gpu_ri_fit on` together: HF/def2-SVP (H2O)40 36.7 -> 17.0 s, C64H130 134.9 -> 53.0 s (68 GB streamed -> 11 GB resident), same energies; the exact integral-direct GPU path stays faster (6.3 / 14.6 s); local RI-K stays CPU-only ([doc](docs/QM_RI_GPU_2026-11.md)).
- **Seminumerical exchange COSX / RIJCOSX** (Nov 2026, opt-in `-qm.exchange_method cosx`, with `-qm.ri j` = RIJCOSX; `-qm.cosx_grid`, default 35x110): chain-of-spheres K (Neese et al. 2009) for closed-shell `hf` and `b3lyp`, analytic potential integrals on an unpruned grid, overlap fitting; an approximation: vs the exact exchange HF <= 76 micro-Eh, B3LYP <= 16 micro-Eh on H2O..C6H6/C4H10 (def2-SVP/TZVP), growing with size (C20H42 HF/SVP +454 micro-Eh); matches PySCF with the same expression on the same grid to 1.4e-9 Eh; energy only (gradients, open shell, ECP, GPU, correlated methods are refused or a counted fallback); on 4 cores slower than the exact integral-direct J/K in every measured case up to C20H42/def2-SVP and C16H34/def2-TZVP (RIJCOSX at 35x110: 7-13x per Fock build with def2-SVP, 2.5-4.5x with def2-TZVP; 25x86: down to 1.5x) and slower and less accurate than RI-JK; AI-generated, machine-tested ([docs/QM_COSX.md](docs/QM_COSX.md))
- **ri-mp2**, **scs-ri-mp2**, **sos-ri-mp2** : density-fitted closed-shell MP2 on the native RHF with def2-universal-JKFIT (default) or -JFIT as correlation fitting basis (`-qm.ri_mp2_aux`; the default is a method variant, not RI-MP2/def2-SVP/C; the RI-MP2 sets def2-<X>-RIFIT = def2-<X>/C are built in since Nov 2026); within 1.7e-9 Eh of PySCF (same aux files) and 1.8e-9 Eh of ORCA 6.1 (AuxC def2/JK); RI error vs canonical 3e-6 to 3e-5 Eh per atom; anthracene correlation part 0.75 s vs 3.7 s canonical (16 threads) with <1 GB instead of 31 GB; `-qm.ri jk` for an RI SCF, `-gpu cuda` for the energy step; energy only; AI-generated, machine-tested ([WP10/WP11 doc](docs/DFT_ROADMAP/WP10_korrelation_ri_mpn_ccsd.md))
- **lmp2** (alias `local-ri-mp2`) : local PNO-based RI-MP2 on the native RHF (Pipek-Mezey or Boys orbitals, Boughton-Pulay + 7 Bohr PAO domains, T_CutPNO 1e-8 with semicanonical correction, 15 Bohr pair cut with dipole estimate; `-qm.lmp2_*`, aux `-qm.ri_mp2_aux`); with complete spaces identical to RI-MP2 (2e-12 Eh); default thresholds 3.7e-6 to 2.4e-5 Eh per atom against RI-MP2 on alkanes C4-C40, water clusters up to 20 and acenes up to anthracene (tetracene/pentacene need `-qm.lmp2_pair_cut 25`); faster than RI-MP2 from about C16H34 (C40H82 12 s vs 696 s on 24 threads), since Oct 18 2026 local density fitting with integral-direct 3-index integrals by default (`-qm.lmp2_fit local|global`, `-qm.lmp2_fit_radius` 8 Bohr, `-qm.lmp2_fit_domain orbital|pair`, `-qm.lmp2_ao_cut`; adds <= 1e-6 Eh per atom on the test sets), no stored RI tensor: C80H162 (1930 basis functions) LMP2 in 39 s and 7 GB with an exact GPU direct SCF (`-qm.ri off -gpu cuda`, 1521 s), before 93 s on a 133 GB RI-JK tensor (the SCF limits the size); localisation sweeps `-qm.lmp2_localizer_algo fast|classic` (fast default since Oct 19 2026, same energies, C80H162 7.8 s -> 0.4 s); energy only, closed shell; AI-generated, machine-tested, see [WP15](docs/DFT_ROADMAP/WP10_korrelation_ri_mpn_ccsd.md)
- **ccsd** : canonical closed-shell CCSD (RCCSD) on the native RHF, exact integrals, CPU (`-qm.frozen_core`, `-qm.cc_*`); prints E_corr(CCSD), the MP2 energy of iteration 0, iterations and the T1 diagnostic; def2-SVP correlation energies within 3.5e-10 Eh of PySCF and 1.5e-9 Eh of ORCA 6.1 on 7 molecules up to benzene (full and frozen core); energy only, no RI, needs memory for the v^4 integrals; AI-generated, machine-tested, see [WP13](docs/DFT_ROADMAP/WP10_korrelation_ri_mpn_ccsd.md)
- **mp2**, **scs-mp2**, **sos-mp2** : canonical closed-shell MP2 on the native RHF (no RI, `-qm.frozen_core true` for the chemical frozen core, `-gpu cuda` runs the transformation on the device); def2-SVP correlation energies within 1.8e-9 Eh of PySCF and 2.0e-9 Eh of ORCA 6.1 on 8 molecules (full and frozen core); analytic gradient (relaxed density via Z-vector, frozen core, `-sp -gradient`, `-opt`; 2e derivative part also on CUDA) within 1.4e-9 Eh/Bohr of the finite difference of PySCF's MP2 energy and 7.7e-8 of ORCA 6.1; AI-generated, machine-tested, see [WP11](docs/DFT_ROADMAP/WP10_korrelation_ri_mpn_ccsd.md)
- **lda** (Oct 30 2026): closed-shell Kohn-Sham LDA, Slater exchange + VWN correlation (`-qm.vwn_variant vwn5` default, `vwn_rpa` = the VWN of Gaussian-style B3LYP / ORCA VWN3), on the WP4 grid (`-qm.grid`, default sg1); matches PySCF 2.14 / libxc on the identical grid to <= 5e-12 Eh (10 molecules H2O..benzene incl. RI-J), ORCA 6.1 `LSD` to <= 5.4e-8 Eh (benzene 4e-7) at converged grids; analytic gradient (`-opt` works, [WP8](docs/DFT_ROADMAP/WP8_analytischer_gradient.md)), closed shell, H-Ne; AI-generated, machine-tested ([WP5](docs/DFT_ROADMAP/WP5_lda_vwn5.md))
- **pbe** (Oct 30 2026): closed-shell Kohn-Sham PBE (GGA, PBE exchange + PBE correlation with PW92, libxc constants) on the WP4 grid; matches PySCF 2.14 / libxc on the identical grid to <= 4e-12 Eh (11 cases H2O..benzene incl. RI-J), ORCA 6.1 to <= 7e-8 Eh when ORCA uses libxc's mu (ORCA's default mu 0.21952 gives 4e-6..5.5e-5 Eh, benzene 1e-6 from ORCA's angular grid); analytic gradient (`-opt` works, [WP8](docs/DFT_ROADMAP/WP8_analytischer_gradient.md)), closed shell, H-Ne; AI-generated, machine-tested ([WP6](docs/DFT_ROADMAP/WP6_pbe_gga.md))
- **b3lyp** (Oct 30 2026): closed-shell Kohn-Sham B3LYP hybrid (0.08 Slater + 0.72 B88 + 0.20 HF exchange, 0.19 VWN + 0.81 LYP) on the WP4 grid; the VWN variant follows `-qm.vwn_variant`: `vwn5` (default) = ORCA `B3LYP` / PySCF `B3LYP5`, `vwn_rpa` = Gaussian and libxc/PySCF `B3LYP` / ORCA `B3LYP/G` (0.04-0.15 Eh apart, the result line names the variant); matches PySCF 2.14 / libxc on the identical grid to <= 3e-11 Eh (19 cases H2O..benzene, both variants, incl. RI-J with exact K and RI-JK), ORCA 6.1 to <= 5.3e-8 Eh (benzene 6.2e-7 from ORCA's angular grid); analytic gradient (`-opt` works, [WP8](docs/DFT_ROADMAP/WP8_analytischer_gradient.md)), no dispersion correction, closed shell, H-Ne; AI-generated, machine-tested ([WP7](docs/DFT_ROADMAP/WP7_b3lyp_hybrid.md))
- **tpss**, **scan** (Oct 30 2026): closed-shell meta-GGAs (libxc TPSS and SCAN, kinetic energy density tau) on the WP4 grid; `-gpu cuda` runs V_xc, the KS SCF loop and the XC gradient on the device too (stage 3, RTX 5090 only, vs CPU same density <= 1.7e-15 relative); energies vs PySCF 2.14 / libxc on the identical grid <= 1.4e-11 Eh, analytic gradient vs PySCF <= 9.7e-12 Eh/Bohr (`-opt` works); SCAN is very grid-sensitive (energies up to 3e-3 Eh between sg1-sg3, gradients scatter by ~1e-5 Eh/Bohr even at 300x1454, use fine grids and keep the grid response on); closed shell, H-Ne; AI-generated, machine-tested ([WP11](docs/DFT_ROADMAP/WP11_meta_gga.md))
- **b2plyp**, **b2gp-plyp**, **dsd-blyp**, **dsd-pbep86**, **revdsd-pbep86**, plus **b2plyp-d3bj**, **b2gp-plyp-d3bj**, **dsd-blyp-d3bj**, **dsd-pbep86-d3bj**, **dsd-pbeb95-d3bj** and **revdsd-pbep86-d4**, **b2plyp-d4**, **b2gp-plyp-d4** (Oct 31 2026): closed-shell double hybrids, hybrid KS SCF + spin-component-scaled PT2 on the KS orbitals (RI with def2-universal-JKFIT by default, `-qm.dh_pt2 canonical`) + D3(BJ) for the `-d3bj` names; **changed defaults since Oct 31 2026**: frozen core for the double hybrids (as ORCA; `-qm.frozen_core false` turns it off, mp2/ri-mp2 keep no frozen core) and P86 on VWN5 (as ORCA; `-qm.p86_lda pz81` = libxc/PySCF GGA_C_P86, the local part the revDSD parameters were fitted with); KS and PT2 parts vs PySCF 2.14 on the identical grid <= 1.5e-11 Eh, vs ORCA 6.1 with matched settings <= 4e-8 Eh (small molecules), D3(BJ) <= 5.6e-10 Eh; analytic gradient since Oct 31 2026 (Z-vector of the KS response incl. the XC kernel, RI and canonical PT2, frozen core; `-opt` works; vs FD of the own energy <= 1.7e-10 Eh/Bohr with P86 on VWN5, vs ORCA 6.1 EnGrad <= 1.8e-6 Eh/Bohr; PZ81-P86 energies have small jumps at r_s = 1), `-gpu cuda` (Oct 31 2026, RTX 5090 only): energies entirely on the device (P86/B95 included, no fallback), gradient on the device except the PT2 intermediates (counted `qm_dh_grad_pt2` fallback), D4 (WP12 stage 4, Oct 31 2026): the native D4 of GFN2 with dftd4's EEQ(2019) charges and ATM, energy and gradient (incl. the charge response) on the CPU, also for **pbe-d4**, **b3lyp-d4**, **tpss-d4**, **scan-d4** and `-qm.dispersion d4`; D4 term vs dftd4 4.3.1 <= 1e-17 Eh, vs ORCA 6.1 at its 9 printed decimals; H-Ne; AI-generated, machine-tested ([WP12](docs/DFT_ROADMAP/WP12_doppelhybride.md))
- see [docs/NATIVE_QM_IMPLEMENTATION.md](docs/NATIVE_QM_IMPLEMENTATION.md), the [DFT roadmap](docs/DFT_ROADMAP/) and the [performance/GPU roadmap](docs/QM_GPU_ROADMAP.md)

> Native GFN1/GFN2 are validated against tblite to a 1e-8 Eh target — see [docs/SQM_VALIDATION.md](docs/SQM_VALIDATION.md). For explicit tblite or xtb backends use `tblite-gfn1`/`tblite-gfn2` or `xtb-gfn1`/`xtb-gfn2`.
Prebuilt binaries are on the [Releases page](https://github.com/conradhuebler/curcuma/releases): Linux x86_64 AppImages
for AVX2 and AVX512 CPUs and a Windows x86_64 archive. Every release is marked as a pre-release and is built by the CI
from one commit; the releases named `Curcuma CI (feature/...)` are builds of development branches.

**GPU plugins (CUDA, ROCm).** The AppImages and the executable archives run on the CPU only. The GPU code is in two
separate archives per CPU level, `curcuma-<v>-plugin-cuda-<level>.tar.gz` (about 1.1 GB) and
`curcuma-<v>-plugin-rocm-<level>.tar.gz` (about 1.0 GB). They are built only by a manually started CI run
(Actions > AutomaticBuild > Run workflow), so a release may contain none.

1. Pick `<level>`: `avx512` if `grep -c avx512f /proc/cpuinfo` is above 0, otherwise `avx2`. AppImage and plugin must have the same level; a plugin of the other level is refused with a warning and the run continues on the CPU.
2. Unpack the plugin archive next to the AppImage: `tar -xzf curcuma-<v>-plugin-cuda-<level>.tar.gz --strip-components=1`.
3. Select the backend: `./curcuma-<v>-<level>-x86_64.AppImage -sp mol.xyz -method gfn2 -gpu cuda` (or `-gpu rocm`). `-gpu_strict true` stops at the first CPU fallback.

Plugins are looked up in `$CURCUMA_PLUGIN_DIR`, the executable's directory, the directory of the `.AppImage` file and `~/.local/share/curcuma/plugins`.
CUDA needs the NVIDIA driver. ROCm needs the `amdgpu` driver and a card of the types `gfx1100`, `gfx1150` or `gfx1200`; other cards fall back to the CPU.
Checked by the operator on one machine each for CUDA and ROCm (GPU models not recorded); other distributions and ROCm cards are untested. Details: [docs/RELEASE_BINARIES.md](docs/RELEASE_BINARIES.md), [docs/GPU_PLUGIN_STARTUP.md](docs/GPU_PLUGIN_STARTUP.md).

To build from source:

```sh
git clone --recursive https://github.com/conradhuebler/curcuma
```

You need [CMake](https://cmake.org/download/) 3.18 or newer and a C++17 compiler (gcc, clang, icc, MinGW).
Dependencies are fetched by CMake (FetchContent); nothing needs to be initialised by hand.

- [LBFGSpp](https://github.com/conradhuebler/LBFGSpp), a fork of [yixuan/LBFGSpp](https://github.com/yixuan/LBFGSpp/) (the fork allows single-step optimisation without resetting the history)
- [simple-d3](https://github.com/dftd3/simple-dftd3) (D3) and [cpp-d4](https://github.com/conradhuebler/cpp-d4) (D4, fork)
- [CxxThreadPool](https://github.com/conradhuebler/CxxThreadPool), [fmt](https://github.com/fmtlib/fmt), [nlohmann/json](https://github.com/nlohmann/json)
- [Eigen](https://gitlab.com/libeigen/eigen) is not downloaded automatically; the build scripts in `scripts/` fetch and update it
- Optional: [xtb](https://github.com/grimme-lab/xtb) (`USE_XTB`), [tblite](https://github.com/tblite/tblite) (`USE_TBLITE`), [Ulysses](https://gitlab.com/siriius/ulysses) (`USE_ULYSSES`), [PLUMED](https://github.com/plumed/plumed2) (`USE_Plumed`, must be built manually). The native `gfn1`, `gfn2` and `gfnff` do not need xtb or tblite.

A C++/Eigen implementation of the Munkres algorithm (Hungarian method) based on [this workshop](https://brc2.com/the-algorithm-workshop/) is included.

### Build (Linux, macOS)

```sh
cd curcuma
mkdir build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j4
```

### Build (Windows)

Clone outside the Windows system folders. Add the `bin` directory of your MinGW installation to `PATH`
and select the generator explicitly:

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

### GPU acceleration (optional)

One backend per build directory (`release_cuda/`, `release_rocm/`, `release_vulkan/`); the default build
needs none of these. The backends are loaded at run time as plugins (`libcurcuma_{cuda,rocm,vulkan}.so`),
so a CPU-only run does not touch them.

- **CUDA** (`-DUSE_CUDA=ON`, run with `-gpu cuda`): NVIDIA CUDA toolkit (`nvcc`, cuSOLVER, cuBLAS, cudart). [docs/SQM_GPU.md](docs/SQM_GPU.md)
- **ROCm / HIP** (`-DUSE_ROCM=ON -DCMAKE_PREFIX_PATH=/opt/rocm -DROCM_GPU_ARCH=gfxNNNN`): `hip-runtime-amd`, `rocm-llvm`, `rocm-device-libs`, `rocminfo`, `rocblas`, `rocsolver`. [docs/SQM_ROCM.md](docs/SQM_ROCM.md)
- **Vulkan** (`-DUSE_VULKAN=ON`): `vulkan-icd-loader`, `vulkan-headers` and a driver with `shaderFloat64`; no ROCm needed on AMD. [docs/SQM_VULKAN.md](docs/SQM_VULKAN.md)
- **Several GPUs**: `-gpu_device N` pins a run; batch runs spread over the visible devices (`-gpu_devices`, `-gpu_workers_per_device`); one large molecule can be split over several GPUs. [docs/MULTI_GPU.md](docs/MULTI_GPU.md), [docs/GPU_TUNING.md](docs/GPU_TUNING.md)
- **GFN-FF EEQ solver**: `-gfnff.solve_method auto|cholesky|ppcg|pcg|lu|ldlt|sytrf|batched` (flat `-solve_method`; the older `-eeq_solver.solve_method` and `-gfnff.solve` are still accepted) picks the charge solver; `auto` switches to `ppcg` at 500 atoms and never takes `sytrf`, the solve of the Fortran reference (dsytrf + dsytrs on the augmented matrix). The names mean the same on the CPU and with `-gpu cuda`; `-gpu rocm` accepts `auto`, `cholesky`, `ppcg` and `sytrf`. `batched` drops cross-fragment Coulomb (inexact). [docs/EEQ_SOLVER_CONTROL.md](docs/EEQ_SOLVER_CONTROL.md)
- **Tuning**: every performance knob is a CLI flag; `python scripts/tuning_sweep.py mol.xyz --method gfn2 [--gpu cuda]` measures them on your machine and checks that no setting changes the energy.

## Using curcuma

```sh
curcuma -sp water.xyz                       # single point, default method gfnff
curcuma -sp water.xyz -method gfn2          # accurate native GFN2-xTB
curcuma -opt water.xyz -method gfn2         # geometry optimisation
curcuma -hessian water.xyz -method gfn2     # frequencies
curcuma -md water.xyz -method gfnff         # molecular dynamics
curcuma -rmsd a.xyz b.xyz                   # RMSD (reorders atoms if needed)
curcuma -confsearch mol.xyz -md_method gfnff -opt_method gfn2
```

Further ConfSearch options (convergence presets, ConfGen, diverse seeding, per-cycle output, polar-H release pass, Rg flooding, route move) are described in [docs/USAGE_TOOLS.md](docs/USAGE_TOOLS.md#confsearch-additions-jul-sep-2026).
**Container walls**: `-md.wall_potential harmonic|logfermi|pbc`. The first two push an
escaping atom back and do work on it; the harmonic force constant is `wall_temp * kB`, far
too soft at its 298 K default to hold a hot gas. `pbc` exerts no force and instead moves a
whole molecule that left the container back in on the opposite side, so it neither heats nor
lets anything out. It is a container, not a periodic cell: the energy has no minimum image,
so interactions are not continued across the boundary (see
[docs/WP-PERIODIC-NONBONDED.md](docs/WP-PERIODIC-NONBONDED.md)).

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

### Parameters, JSON, reproducible runs

Any parameter can be given as a flat flag (`-cn_cutoff_bohr 5.5`) or scoped (`-gfnff.cn_cutoff_bohr 5.5`).
Diagnostic GFN-FF switches: `-gfnff.hb_scale s` multiplies the hydrogen-bond term, `-gfnff.repulsion_scale`,
`-gfnff.dispersion_scale` and `-gfnff.coulomb_scale` the repulsion, D4 dispersion and electrostatic terms (default 1.0 = the
reference; CPU only), [docs/REV_GFNFF_TODO.md](docs/REV_GFNFF_TODO.md) #19.
Periodic GFN-FF pressure (`-md -compute_pressure true`, barostats): `-gfnff.pressure_lrc` (default true) adds the
long-range correction of the D4 pairs crossing the evaluation radius, `-gfnff.pressure_hb_crossing` (default true)
the crossing term of the HB/XB search radii, [docs/NPT.md](docs/NPT.md).
`-export-config <module>` prints a module's defaults as JSON to the standard output (the program banner
may precede the JSON; remove the lines before the first `{` when saving it).

A complete run, with the resolved parameters, can be captured and replayed
([docs/CLI_ROUND_TRIP.md](docs/CLI_ROUND_TRIP.md)):

```sh
curcuma -sp water.xyz -method gfnff -cn_cutoff_bohr 5.5 -export_run run.json
curcuma -import_config run.json                       # replay
curcuma -import_config run.json -cn_cutoff_bohr 7.0   # replay with override
```

### Output directories (BMT)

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
spin polarisation of native GFN1/GFN2 ([docs/SPIN_POLARISATION.md](docs/SPIN_POLARISATION.md)), saving and restarting the native GFN1/GFN2 SCF state (`-wf_save`, `-wf_restart`, GFN1/GFN2 on CPU and CUDA, native QM on the CPU, machine-tested only, [docs/WAVEFUNCTION_IO.md](docs/WAVEFUNCTION_IO.md)), the opt-in GFN1/GFN2 SCF preconditioner `-scf_precond frag`, with segmentation of large molecules ([docs/SCF_PRECOND.md](docs/SCF_PRECOND.md), experimental),
the CPU speed levers `-xtb.fast_cpu` of native GFN1/GFN2 (on by default since Nov 30, 2026, not bit-identical to the old path that `-xtb.fast_cpu false` restores; pdiag, place and icut opt-in; tested on few systems, [docs/SQM_THREADING.md](docs/SQM_THREADING.md)),
solvation ([docs/SOLVATION.md](docs/SOLVATION.md)), temperature ramps
([docs/TEMPERATURE_RAMP.md](docs/TEMPERATURE_RAMP.md)), large-system MD
([docs/MD_LARGE_SYSTEMS.md](docs/MD_LARGE_SYSTEMS.md)), the per-step MD CSV file ([docs/MD_CSV_OUTPUT.md](docs/MD_CSV_OUTPUT.md)), PLUMED ([docs/PLUMED_HELP.md](docs/PLUMED_HELP.md)),
reactive GFN-FF MD ([docs/GFNFF_REACT_TOPOLOGY.md](docs/GFNFF_REACT_TOPOLOGY.md), experimental), NEB-MD free-energy
barriers and rates (`-nebmd.pipeline`, [docs/NEB_MD.md](docs/NEB_MD.md), AI-generated, machine-tested, validated on ethane only), benchmark
sets ([docs/TESTSET_RETRIEVAL.md](docs/TESTSET_RETRIEVAL.md)).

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
Please also cite the methods and programs you use; the most recent information is on their project pages.

- UFF: A. K. Rappe et al., J. Am. Chem. Soc. 114 (1992) 10024-10035. With the H4 hydrogen-bond correction (J. Chem. Theory Comput. 8, 141-151 (2012)), same parameters as for PM6-D3 for now.
- GFN-FF: S. Spicher and S. Grimme, Angew. Chem. Int. Ed. 59 (2020) 15665. DOI: 10.1002/anie.202004239
- GFN1-xTB: S. Grimme, C. Bannwarth and P. Shushkov, J. Chem. Theory Comput. 13 (2017) 1989.
- GFN2-xTB: C. Bannwarth, S. Ehlert and S. Grimme, J. Chem. Theory Comput. 15 (2019) 1652.
- D3: J. Chem. Phys. 132, 154104 (2010), https://doi.org/10.1063/1.3382344
- D4: E. Caldeweyher et al., J. Chem. Phys. 147 (2017) 034112, DOI: 10.1063/1.4993215; J. Chem. Phys. 150 (2019) 154122, DOI: 10.1063/1.5090222
- Atom reordering with molalign (optional, `-reorder -method molalign -molalignbin PATH`): [J. Chem. Inf. Model. 2023, 63, 4, 1157-1165](https://pubs.acs.org/doi/abs/10.1021/acs.jcim.2c01187)

Curcuma prints the references for the methods used in a run and writes them to `curcuma_citations.bib`.

## Funding

The development of curcuma is funded by the Stiftung Innovation in der Hochschullehre.

![STIL Logo](https://github.com/conradhuebler/curcuma/raw/master/STIL_Funding.jpg)
