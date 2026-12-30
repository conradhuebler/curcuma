# Speed levers of gfn1/gfn2/GFN-FF and their state in native HF/DFT (audit, Dec 30, 2026)

> AI-generated (Claude). A code reading at commit `9c0f3db1` (branch `devel/methods`), **no new measurements, nothing built, nothing run**.
> Every number below is quoted from the named document; the machine is the one named there. Human review is pending.

Question: which speed levers that exist for native gfn1/gfn2 (and GFN-FF) are coded for the native HF/DFT path (`QMEngine`, `-qm.*`),
per backend, and which are not.

## How to read this

- Evidence codes: **C** = read in the code at the cited place; **P** = read in the PARAM help text of the header (code, but the run-time
  path behind it was not traced); **D** = from documentation, not checked in the code.
- File names without a directory are in `src/core/energy_calculators/qm_methods/` (device sources in its subfolder cuda, SYCL runtime
  in `src/core/energy_calculators/sycl/`). xTB switches: `src/core/energy_calculators/qm_methods/native_xtb_method.h` (module `xtb`),
  GFN-FF: `src/core/energy_calculators/ff_methods/gfnff.h`, QM: `src/core/energy_calculators/qm_methods/qm_engine.h` (module `qm`),
  device lists: `src/core/global_params.h`. "L69" is a line number in the header of that side.
- "not tried" = no code and no measurement found. It is not a judgement on the lever.

## Not checked

- The run-time path behind most xTB and GFN-FF switches (their rows are P or D); xTB defaults that are set in code rather than in the PARAM.
- Whether the CUDA sources of HEAD compile with nvcc; the documents say the files changed in Dec 2026 were compiled for SYCL only.
- MP2, RI-MP2, LMP2, CCSD and the periodic path beyond their switches; the Vulkan backend; Windows and macOS.
- The vault notes and the git history. `AIChangelog.md` and `TODO.md` were searched by keyword, not read in full.
- No statement here says a default is the best choice; defaults are reported, not rated.

## 1. Backends of the HF/DFT path

| Backend | State | Evidence |
|---|---|---|
| CPU | everything; OpenMP in integrals, V_xc, RI; BLAS through Eigen | C |
| CUDA | 20 device sources (qm_gpu_*.cu), including the periodic one | C: `CMakeLists.txt` 1216-1255 |
| SYCL | the same sources rewritten by `scripts/cuda2sycl.py`, without qm_gpu_pbc.cu, plus an own two-electron gradient kernel | C: `CMakeLists.txt` 1663-1667 |
| ROCm | no QM offload: no `curcuma_rocm_create_qm_*` entry point exists in `src/` | C (grep) |
| Vulkan | no QM offload | C (grep), not looked at further |

Because ROCm has nothing, the tables below have no ROCm column for HF/DFT: every QM entry is "absent" there.

## 2. Precision

| Lever | gfn1/gfn2, GFN-FF (switch, default) | HF/DFT CPU | HF/DFT CUDA | HF/DFT SYCL |
|---|---|---|---|---|
| FP32 eigensolve far from convergence | `-scf_mixed_precision` true; CUDA with full-rate FP64 and Vulkan false; ROCm always (L69, P) | absent: solveFock is FP64 (qm_scf.cpp:2212, C) | absent: device loop calls cusolverDnDsyevd only (qm_gpu_scf.cu:245, C) | absent (same source) |
| FP32 switch point, stall guard | `-scf_fp32_threshold` 1e-4 (L70), `-scf_fp32_stall_patience` 3, `-scf_fp32_false_fixpoint_factor` 10 (L95-96, P) | n/a | `-qm.gpu_fp32_switch` 1e-3, leaves FP32 after 3 steps without progress (L376, P); no false-fixed-point test found (grep) | same |
| FP32 integrals | CPU: far gfn2 multipole integrals and D4 three-body term in FP32 (`-xtb.fast_cpu`, L92; `docs/SQM_THREADING.md`, D) | absent: no `float` in qm_integrals.cpp, qm_xc.cpp, qm_scf.cpp (C, grep) | `-qm.gpu_eri_precision` auto = mixed when FP32:FP64 >= 16 and >= 150 functions (qm_scf.cpp:1807, C); direct J/K only, s/p/d classes, cold start | same rule; the ratio is 16 only for the two Battlemage architectures, 0 for other Intel GPUs (syclrt.cpp:250, C) |
| FP32 matrix products in V_xc | no counterpart | absent | `-qm.gpu_xc_fp32` auto = **off** (qm_scf.cpp:1834, C); compiled, not measured (D) | auto = on from 150 functions, closed shell, AO screening, cold start (C) |
| FP32 for small J contributions (J engine) | no counterpart | absent | off with the J engine (below) | on, bound 1e-7 Eh, tighter for a strict SCF (qm_scf.cpp:2043-2062, C) |
| FP32 stored quantity | GFN-FF `eeq_fp32` false (CPU, L319), `cuda_eeq_fp32` auto = SYCL true, CUDA false (L559, P) | `-qm.ri_mixed_precision` false; auto = only when the FP64 tensor does not fit (L255, P) | same switch, FP32 GEMM/SYRK with FP64 accumulation (P) | compiled (qm_gpu_ri.cu); not found measured |
| 16-bit products (bf16 on matrix units) | Intel GPU: FP32 products of the SCF as 1-3 bf16 parts (xtb_gpu_context.cu:6860, C); Zen 5: bf16 for rotation angles (avx512_product.h, C); GFN-FF EEQ prototype: no gain (D) | absent | absent | absent: the FP32 products of QM run in the standard mode, only the xTB context sets parts (syclrt_mkl.cpp:374-382, C) |
| FP64 emulated on integer tensor cores | CUDA periodic: `-xtb.gpu_eigen_strategy` auto (L72); ROCm: `-xtb.rocm_ozaki_slices` 0 (L121, P) | n/a | `-qm.gpu_ri_emulation` off (RI-JK, L252), `-qm.gpu_pbc_emulation` auto (periodic, L439, P); not in the SCF loop, V_xc or MP2 products | absent: the SYCL BLAS layer has no emulation mode (C, grep) |
| FP32 solve + FP64 refinement of the eigenvectors | CUDA periodic only (`refineEigenFP64`, xtb_gpu_context.cu:990, C) | absent | absent | absent |
| Two-float ("FP32 pair") arithmetic | GFN-FF CUDA/ROCm opt-ins (`dev_cuda_coulomb_xe`, `dev_rocm_coul_pairs`, L462, L487, P) | absent | J engine coordinates only (qm_gpu_direct_j.cu:96, C) | same |
| Fixed-point sums (order-independent) | `-xtb.rocm_fixed_point` true (L116), GFN-FF CUDA D4 kernel (L412, P) | n/a | absent: J/K digest by FP64 atomicAdd (qm_gpu_direct_md_impl.cuh:421, C) | same |

FP16 as a storage or compute type (IEEE half) is used nowhere in the repository; "FP16" in the code base means bf16 factors with FP32 sums.

## 3. Eigensolver and density matrix

| Lever | gfn1/gfn2 (switch, default) | HF/DFT CPU | HF/DFT CUDA / SYCL |
|---|---|---|---|
| Own divide-and-conquer solver with AVX-512/AVX2 kernels | xtb_eigen_split.cpp, default from 200 functions (D) | used since Dec 28, 2026 through `eigsolver::solveSymmetric` (qm_scf.cpp:2219, C): FP64, all orbitals, from 100 functions | not applicable (device library) |
| Wanted orbitals only, triangular reduction with L^-1, FP32 variant | part of the solver above (D) | absent: Lowdin X with two full products per solve (qm_scf.cpp:2212-2223, C) | absent |
| Rotation of the occupied orbitals instead of a diagonalisation (FP64 steps) | `-scf_refine_max_angle` 0.02, on by default where the own kernels run (L78, P) | `-qm.scf_refine` **off**, closed shell, host loop (qm_scf.cpp:471-592, C) | host loop only; in the device-resident loop a warning says it has no effect (qm_scf.cpp:442, C) |
| Pseudo-diagonalisation in FP32 steps | `-scf_pseudo_diag` true on CUDA and ROCm (L74); `-scf_pseudo_diag_fp64` false CUDA, true ROCm, Intel from 250 functions (L82); CPU `-scf_pseudo_diag_cpu` false (L75, P) | absent (no FP32 steps) | absent |
| Occupied eigenpairs only on the device | `-scf_gpu_partial_diag` false (L73, P) | n/a | absent |
| Orbitals carried over geometries, no eigensolve | `-scf_carry_orbitals` false on the CPU (L77); on by design on Intel GPUs (D) | warm start from the last orbitals (`-qm.scf_warm_start` true, L394), but every iteration diagonalises | same |
| Density purification | `-xtb.eigensolver purify` (L68), `-large_system_mode sparse` (L166, P) | absent, not tried | absent, not tried |
| Localised occupied orbitals | `-large_system_mode local` (CPU, L166, P) | absent for the SCF; listed in `TODO.md` as "after the rotation steps" | absent |
| One SCF per molecule | `-large_system_mode fragments` (L166, P) | absent, not tried | absent |
| Eigensolve on several GPUs | `-gpu_eigensolver_devices`, on above 4000 functions (`src/core/global_params.h` L51, `docs/GPU_TUNING.md`, D) | n/a | absent: one device index per engine (qm_engine.h:820, C) |
| Density split over GPUs | `-gpu_density_devices` (`src/core/global_params.h` L57, D) | n/a | absent |
| Density as a rank-k update | ROCm `-xtb.rocm_density_syrk` (L101, P) | threaded product (buildDensity, qm_scf.cpp, C) | cublasDsyrk (qm_gpu_scf.cu:251, C) |
| Small eigensolves on the shared solver | all | absent: six direct Eigen solver calls in qm_scf.cpp (lines 76, 355, 361, 1097, 1186, 1234, C), more in qm_ri.cpp (D) | n/a |

## 4. SCF convergence

| Lever | gfn1/gfn2 | HF/DFT (all backends, host side) |
|---|---|---|
| Start guess | `-scf_guess` eeq, h0, fragments (L54, P) | `-qm.scf_guess` atom, sad, h0 (L359); `-qm.scf_guess_idempotent` auto (L362, P); fragment guess absent (`docs/QM_SHARED_SCF_INFRA_2026-10-27.md`, D) |
| Warm start | `-xtb.warm_start` true (L66) | `-qm.scf_warm_start` true (L394); the FP32 phases are skipped on a warm start (P) |
| Extrapolation over geometries | `-scf_extrapolation` none, aspc, gauss, local; `xlbomd` (L152-155, P) | `-qm.scf_extrapolation` none, aspc, gauss on densities, same weights (charge_extrapolation.h included by qm_scf.cpp, C); `local` and XL-BOMD absent |
| Mixer | Broyden default, DIIS, level shift | DIIS default, ADIIS, level shift (L326-333, P). Broyden does not transfer: it mixes the charge vector, the HF/KS loop mixes Fock matrices |
| Fragment preconditioner | `-scf_precond frag` (L132, P) | does not transfer for the same reason (acts on the SCC charge vector) |
| History kept over geometries | `-xtb.keep_diis` false (L67, P) | absent, not tried |
| Restart from a file | `-xtb.wf_restart` | `-qm.wf_restart` (L391, P) |

## 5. Screening, sparsity, memory layout

| Lever | gfn1/gfn2, GFN-FF | HF/DFT |
|---|---|---|
| Screened pair storage on the device | `-gpu_sparse_integrals` auto (`src/core/global_params.h` L50, P) | RI: column-compact tensor, CPU `-qm.ri_colcompact` auto (L231), device `-qm.gpu_ri_kernel` packed, compact is opt-in (L249, P); V_xc: AO screening per block, `-qm.xc_ao_threshold` (L118, P) |
| Stored against rebuilt on the fly | `-gpu_multipole_otf` auto (L98); GFN-FF `eeq_matrix_free` false (L320, P) | `-qm.scf_direct` auto (stored tensor until `eri_max_memory_mb`, L140); SYCL: direct from 110 functions (qm_scf.cpp:1864, C); `-qm.ri_storage` auto (L216, P) |
| Streaming a quantity that does not fit the device | GFN-FF tiles (D) | `-qm.gpu_ri_stream` auto, pinned host memory, two streams (L243, P) |
| Pair lists and tables kept over geometries | `-gpu_pair_kernels` auto = Intel on, CUDA off (L97, P) | not found; not checked whether shell-pair tables survive a geometry step |
| Distance cut of integrals | `-xtb.fast_cpu_levers icut` opt-in (L93-94, P) | Schwarz and density-weighted primitive screening (`-qm.eri_screening`, `-qm.eri_prim_density`, L137, L379, P) |
| Linear-scaling SCF approximations | `-large_system_mode` (L166) | absent. RI-K approximations exist as opt-ins (`-qm.ri_k_local`, `-qm.ri_sparse_threshold`, `-qm.ri_fit_radius`, L261-270, P) |
| Far-field (multipole) J | GFN-FF PME `-gfnff.pme` false (L409, P) | absent, "not implemented" (`docs/QM_GPU_ROADMAP.md` section 2, D) |
| Solver start vector from earlier steps | GFN-FF `eeq_extrapolation` none (L337, P) | see extrapolation above |

## 6. GPU residency, kernel shape, several GPUs

| Lever | gfn1/gfn2, GFN-FF | HF/DFT CUDA | HF/DFT SYCL |
|---|---|---|---|
| Whole SCF iteration on the device | default (`-xtb.scf_gpu_gfn1_resident`, `-xtb.rocm_resident_loop`, L71, L107, P) | `-qm.gpu_scf` auto from `gpu_scf_min_nbf` 200, closed shell (L158-161, P); open shell: host loop, counted `qm_uhf_scf` (qm_uscf.cpp:382, C) | compiled (qm_gpu_scf.cu); eigensolve through the oneMKL layer (syclrt_mkl.cpp:440, C) |
| Integrals on the device | default | stored tensor (`-qm.gpu_eri` true) or direct (`-qm.gpu_direct` auto) (L146, L152, P) | same; the thread-per-quartet stored kernel is switched off (wrong integrals, D) |
| Gradient on the device | default on CUDA/ROCm | `-qm.gpu_grad`, `-qm.gpu_grad1e`, `-qm.gpu_ecp`, `-qm.gpu_ri_grad` auto (L164-212, P); PT2 intermediates of double hybrids on the host (D) | same; own kernel up to d functions (D) |
| Setup on the device | CN, D3/D4, potentials (ROCm switches L104-118, P) | RI setup solve on the host by default: `-qm.gpu_ri_fit` off (L209, P) | same; 7 s at 636 functions on the host (`TODO.md`, D) |
| Values kept on the device between SCF steps | resident matrices | `-qm.gpu_xc_ao_cache` -1 = **0** (qm_scf.cpp:1521, C) | 0.3 of the free memory (C) |
| Coulomb without exchange for pure functionals | n/a | `-qm.gpu_j_engine` auto = **off** (qm_scf.cpp:2050, C); J and K built, K discarded | on |
| Kernel shape tuned to the device | SYCL kernels, then ported back: GFN-FF to CUDA and ROCm (`docs/GFNFF_CUDA_SYCL_TECHNIQUES_2026-12.md`, `docs/GFNFF_ROCM_SYCL_TECHNIQUES_2026-12.md`, D); xTB pair kernels on CUDA compiled, never run | shared kernels; the SYCL variants sit behind `USE_SYCL` (10 places in qm_gpu_direct_md_impl.cuh, C). Not ported back, not tried | 16 lanes, 256 registers, Boys without division, quartets sorted by contraction length (`docs/QM_SYCL.md`, D) |
| Ahead-of-time compilation | Intel (D) | n/a | 7 parts for the J/K kernels (`CMakeLists.txt` 1736, C) |
| One calculation on several GPUs | xTB eigensolve and density; GFN-FF `gpu_split_devices` auto (L555), `rocm_multi_gpu_split` false (L578, P) | absent, not tried | absent, "not tested" in `docs/QM_SYCL.md` |
| Work shared between CPU threads and device | GFN-FF `dev_eeq_cpu_share` (L422, P) | periodic gradient only: `-qm.gpu_pbc_real_share` 0.4 (L442, P) | absent (no periodic port) |
| Device linear algebra | cuSOLVER/rocSOLVER/oneMKL plus own rotation steps | cuBLAS and cuSOLVER only; own kernels for integrals and V_xc | oneMKL |

## 7. CPU: threads, vector instructions, linear algebra

| Lever | gfn1/gfn2, GFN-FF | HF/DFT |
|---|---|---|
| Own matrix products (AVX-512 on AMD, AVX2 elsewhere) instead of MKL | avx512_product.h, used by the eigensolve in parts and the carried orbitals (C: include list) | only inside `solveSymmetric`. Products of the SCF loop go through Eigen to BLAS in column blocks per thread (`gemmThreaded`, qm_scf_internal.h:33, C); RI-JK through BLAS. Listed as candidate in `TODO.md`, not tried |
| Vector instructions chosen at run time | simd_level.h, used by the own products, the tile products and the GFN-FF EEQ rows (C: include list) | absent: no intrinsics or `omp simd` in qm_integrals.cpp, qm_xc.cpp, qm_grid.cpp; one compile-time AVX2 block in qm_ri.cpp:4609 (C) |
| Products on atom-pair blocks | tile_products.h (local density), pair blocks in the SCF (D) | absent |
| BLAS thread count held at `-threads` | yes | yes since Dec 29, 2026 (`docs/SQM_THREADING.md`, D) |
| Thread placement, eigensolve thread cap | `-xtb.eigensolver_max_threads` 0 (L87), lever `place` (L93, P) | absent; solveSymmetric gets `-threads` (C) |
| Short OpenMP wait | `src/openmp_wait.cpp`, process-wide | applies; effect on HF/DFT not measured (`TODO.md`, D) |
| Reduction with bits independent of the thread count | xTB at a fixed thread count | RI-JK `-qm.ri_schedule dynamic` (L222, P), solveSymmetric (D); host direct J/K sums in `omp critical`, order random (`TODO.md`, D) |

## 8. Levers that exist only on the HF/DFT side

Incremental Fock builds with a full rebuild rule (qm_scf.cpp:93-105, C); loose screening early in the SCF (`-qm.scf_early_screening`);
verified stop that saves one J/K build (`-qm.scf_verified_stop`); three-condition convergence test with a tight variant only before
gradients; density fitting RI-J/RI-JK with the kernel switches `ri_kernel`, `ri_schedule`, `ri_fit_solve`, `ri_3c_kernel`,
`ri_colcompact`, `ri_rank_tile`, `ri_row_blocks`; seminumerical exchange `-qm.exchange_method cosx` (CPU, measured slower than exact
in every case of `docs/QM_COSX.md`); periodic factorised exchange `-qm.pbc_k_screen`; idempotent start density. Measured not
beneficial and kept inactive: `-qm.ri_occ_threshold`, `-qm.ri_qcomp_threshold`, `-qm.ri_k_blocks atom` (all P).

## 9. Measured gains quoted from the documents

| Lever | Gain | Source, machine |
|---|---|---|
| FP32 phase of the device direct J/K | 10-23 % of the SCF loop; +2 iterations for KS on caffeine | `docs/QM_GPU_ROADMAP.md` section 2, `TODO.md`; one RTX 5090 |
| FP32 products in V_xc | tpss, C18H32O16: run 32.5 to 18.2 s; caffeine tpss 4.6 to 2.6 s | `docs/QM_SYCL.md`; one Arc Pro B70, one run each |
| J engine | J/K builds of pbe: caffeine 1.03 to 0.15 s, C18H32O16 8.16 to 0.95 s | `docs/QM_SYCL.md`; one Arc Pro B70 |
| `-qm.scf_refine on` | eigensolves 196 to 145 ms at 636 functions; SCF loop 1-4 %, near the scatter | `docs/QM_SCF_REFINE_2026-12.md`; 8 CPU threads, J/K on one Arc Pro B70 |
| Shared eigensolver | solve alone at 1600 functions, 8 threads: 584 to 43 ms; whole run caffeine/def2-TZVP RI-JK 10.5 to 10.2 s | `docs/SQM_THREADING.md`; Ryzen 9 9950X3D |
| Density extrapolation | MD: 10.08 to 9.21 iterations per SCF (aspc); optimisation: more iterations | `docs/QM_SHARED_SCF_INFRA_2026-10-27.md`; methanol |
| For comparison, gfn2 FP32 iteration on the CPU | 157 against 292 ms per iteration at 1410 atoms | `docs/SQM_THREADING.md`; Ryzen 9 9950X3D |
| For comparison, bf16 products on Intel GPUs | gfn2 MD step at 2910 atoms 1231 to 1023 ms | `AIChangelog.md`, `docs/SQM_SYCL.md`; Arc Pro B70 |
| For comparison, own products against MKL on Zen 5 | FP64 302 to 565, FP32 420 to 1190 GFLOP/s on 4 cores | `docs/SQM_THREADING.md` |

Expectation, not a measurement: the Oct 27, 2026 review put the eigensolve at 6.7-7.0 % of the device RHF loop at 1930-2890 functions
(one RTX 5090) and concluded a pseudo step could save about 4 % there. That share was taken with exact J/K; with RI-J or the J engine
the J part is several times cheaper, so the share is expected to be larger now. Nobody has measured it.

## 10. Missing levers worth trying next

Order: large systems first, then cost. Effort: small = switch or a few call sites, medium = new kernel or loop variant, large = new
subsystem. No gain is promised; the last column says what decides.

| # | Lever | Effort | Measure to decide |
|---|---|---|---|
| 1 | Three levers that are default on SYCL and off on CUDA: `-qm.gpu_j_engine on`, `-qm.gpu_xc_fp32 on`, `-qm.gpu_xc_ao_cache 0.3` | small (compile with nvcc, `ctest -L qm_gpu`) | per lever: J and V_xc time per build, iterations, energy against FP64, on a consumer and a full-rate FP64 card; pbe/tpss at 600 and 2000+ functions |
| 2 | Coulomb-only direct build on the CPU for pure functionals (today J and K are digested and K dropped, qm_scf.cpp:1735 and qm_integrals.cpp:4043) | medium | J build time against the J/K digest for pbe, `-qm.scf_direct on`, alkanes to C64H130; compare with `-qm.ri j` |
| 3 | Eigensolve share at large n after 1 and 2: profile first, then FP32 solves in the early iterations and rotation steps in the device-resident loop (xTB has both on CUDA, ROCm, SYCL) | small (profile), medium (port) | eigensolve and X^T F X share of the loop for pbe with RI-J or J engine at 2000-6000 functions on CPU and device; iterations with FP32 solves |
| 4 | CPU: FP32 full solves early, triangular L^-1 reduction, occupied orbitals only (`SymmetricSolver<float>` exists); default of `-qm.scf_refine`; `-opt`/`-md` | medium | same profile as 3 on 8 and 24 threads; energy and gradient against the FP64 path at tight thresholds |
| 5 | Emulated FP64 products (cuBLAS fixed point) for the n^3 products of the device SCF loop and for the FP64 V_xc products on FP64-weak NVIDIA cards; the helper exists in `src/core/energy_calculators/qm_methods/cuda/qm_gpu_emulation.cuh` | small | time per call against native FP64 at 1000-4000 functions, energy difference; the periodic document reports calls that are slower emulated |
| 6 | bf16 parts for the FP32 products of V_xc on Intel GPUs (the mode is one scope object in the SYCL runtime) | small | V_xc error per number of parts, iterations to the FP32 switch, time per build for a meta-GGA at 636 functions |
| 7 | Own AVX-512/AVX2 products for the n^3 products of the SCF loop, the RI-JK rank update and MP2 on AMD processors | small to medium | time per RI-JK build at C32H66 and C64H130 against MKL and OpenBLAS; bits over thread counts (nine tests demand them) |
| 8 | One calculation on several GPUs: split the quartet task lists of direct J/K and the grid blocks of V_xc over devices | large | scaling on two Arc Pro B70 and on four CUDA cards at 1000-3000 functions; transfer cost of the density and of J/K partials |
| 9 | Open shell: device-resident UHF/UKS loop and FP32 phases | medium | iterations and loop time against the host loop on a radical with 300+ functions |
| 10 | SYCL kernel shapes for CUDA (J/K lanes and registers, the two-electron gradient kernel: 7.57 to 0.82 s on caffeine on the Arc card) | medium | J/K build and gradient time on an RTX card, gradient against the CPU; the GFN-FF back-port is the precedent |
| 11 | Fragment start density for molecular clusters | small to medium | iterations on urea-water and water clusters for hf and b3lyp against `atom` |
| 12 | Deterministic device J/K sums (fixed point instead of FP64 atomics) | medium | cost per build; removes the run-to-run iteration scatter that makes one test flicker (`TODO.md`) and is a precondition for bitwise checks of 1-10 |
| 13 | Vector instructions in the CPU integral and V_xc kernels, FP32 for far quartets on the CPU | large | first a profile of the direct J/K digest by class at def2-SVP and def2-TZVP; no explicit vector code exists there to build on |
| 14 | Linear-scaling density (purification or localised orbitals) for HF/DFT | large | only after 3 shows the n^3 part dominating; core orbitals, larger basis sets and the range of exchange are the open points named in `TODO.md` |
| 15 | ROCm offload of HF/DFT | large | none before a port; `TODO.md` notes that the XC point kernels are written to compile with hipcc, not built |

Levers that do not transfer as they are: the Broyden mixer and its fragment preconditioner (they work on a charge vector), the
D3/D4 device tables (milliseconds next to the two-electron part, `docs/QM_SHARED_SCF_INFRA_2026-10-27.md`), GFN-FF list techniques
(no pair-list force field in HF/DFT; the far-field idea returns as multipole J, which is "not implemented", not "tried").
