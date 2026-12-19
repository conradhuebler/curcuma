# GFN-FF on CUDA: EEQ matrix in FP32 storage (`-gfnff.cuda_eeq_fp32`, Dec 15, 2026)

Claude Generated. 🤖 AI-generated, ⚙️ machine-tested on one RTX 5080 (16303 MiB); human review and production testing
pending. Opt-in, default false; changes results when on (class C). Off: bitwise the former code (gate below).

## What it does

The device projected PCG (WP7-E, the default EEQ for large systems) multiplies with the dense N x N Coulomb matrix
`d_A` (FP64, both triangles). With the switch on, `EEQSolverGPU` keeps that matrix only as `d_Af` (float, N^2 x 4 B);
no FP64 copy is allocated for the projected PCG (a dense direct path, e.g. Cholesky below `eeq_ppcg_min_atoms`,
allocates the FP64 `d_A` on first use as before). Elements are formed in FP64 by the statements of
`k_eeq_build_matrix` (`eeq_offdiag_f64`) and rounded once when written (`k_eeq_build_matrix_f32`).

- Matvec on `d_Af`: own kernel `k_eeq_matvec_f32` (one block per column, FP64 vectors, FP64 products and sums, fixed
  tree; no cuBLAS local-memory stack). `CURCUMA_EEQ_FP32_MATVEC=ssymv` uses `cublasSsymv` on float vector copies
  instead (measurement switch).
- Local-inverse preconditioner: `k_li_blocks<float>` gathers its blocks from `d_Af` (`k_li_blocks<double>` has the
  SASS of the former kernel).
- True residual in FP64 without a stored matrix: `k_eeq_matvec_free_tiles` forms every lower-triangle element once
  (`eeq_offdiag_rsqrt`: reciprocal square root, 1 ulp, so the FP64 matrix to rounding, not bit for bit), adds it to row
  and column, writes per-tile partials (ceil(N/128) x N doubles) that `k_eeq_free_reduce` sums in a fixed order.
  `CURCUMA_EEQ_FP32_FREE=rows` selects the first form (one block per row, sqrt and division, both triangles).

Variants (`CURCUMA_EEQ_FP32_VARIANT`, measurement switches; the defect correction is the round logic that the
multi-GPU split uses with `gpu_eeq_mixed_precision`):

| variant | CG matvec | FP64 check | stop |
|---|---|---|---|
| V1 (`1`) | FP32 | none | recursive residual <= tol (charges of the FP32 matrix) |
| V2 (`2`) | FP32 | rounds end at rho x start residual (`CURCUMA_EEQ_FP32_RHO`, default 1e-3), true residual by the matrix-free matvec, restart | true residual <= tol |
| V3 (`3`) | FP32 | as V2 with rho = 0 (each round runs to tol, FP64 check at its end) | true residual <= tol |
| `CURCUMA_EEQ_FP32_MAXFREE=n` | | after n matrix-free matvecs a round ending at tol is accepted unchecked | recursive residual <= tol |

Measurement hook: `CURCUMA_GFNFF_EEQ_NO_REUSE=1` makes the first call solve the device EEQ (a single point otherwise
reuses the set-up CPU charges, so it never reaches the device EEQ).

## Accuracy against FP64 (switch off), single points

Same binary, `-sp -gpu cuda -gpu_strict true` with `CURCUMA_GFNFF_EEQ_NO_REUSE=1`, n = 1 per entry. caffeine,
polystyrene20, ammonium (+1) and hydronium-water2 (+1, `frag_charge_model reference`) need `-gfnff.solve_method ppcg
-gfnff.eeq_ppcg_min_atoms 1` (both runs), else they never reach the device projected PCG. Charges from
`-dump_atomic_charges` (10 decimals: 1e-10 is the resolution). V2m1 = V2 with `CURCUMA_EEQ_FP32_MAXFREE=1` = the default of the switch (checked: same numbers without the variables on caffeine, polystyrene20, ammonium, peo_38k).
max |dq| (e) / max |dG| (Eh/Bohr) / CG iterations (FP64: 7, 11, 1, 5, 15, 23, 28, 27); |dE| <= 7.3e-12 Eh
(<= 2e-16 Eh/atom) in every case, V1 included (the energy is stationary in q):

| system (atoms) | V1 | V2 | V3 | V2m1 |
|---|---|---|---|---|
| caffeine (24) | 4.0e-8 / 3.3e-9 / 7 | 0 / 1.1e-12 / 7 | 1e-10 / 1.4e-12 / 9 | 0 / 1.0e-12 / 7 |
| polystyrene20 (325) | 1.0e-8 / 1.7e-10 / 11 | 0 / 7.2e-14 / 13 | 1e-10 / 9.9e-14 / 14 | 1e-10 / 1.4e-13 / 12 |
| ammonium (5) | 4.3e-7 / 1.2e-8 / 1 | 0 / 5.3e-15 / 2 | 0 / 5.3e-15 / 2 | 0 / 5.3e-15 / 2 |
| hydronium-water2 (10) | 9.3e-8 / 3.0e-8 / 5 | 1e-10 / 9.4e-12 / 7 | 1e-10 / 9.4e-12 / 7 | 1e-10 / 1.2e-11 / 6 |
| peo201-water500 (2910) | 1.5e-7 / 2.3e-8 / 15 | 1e-10 / 8.8e-13 / 17 | 1e-10 / 4.9e-13 / 21 | 1e-10 / 1.7e-12 / 16 |
| peo_12k (12690) | 1.2e-7 / 1.3e-8 / 23 | 1e-10 / 6.8e-14 / 28 | 1e-10 / 1.1e-13 / 32 | 1e-10 / 7.7e-13 / 25 |
| peo_25k (25380) | 1.5e-7 / 9.5e-9 / 28 | 1e-10 / 8.5e-14 / 31 | 1e-10 / 7.4e-14 / 39 | 1e-10 / 7.5e-13 / 29 |
| peo_38k (38070) | 1.4e-7 / 1.2e-8 / 27 | 1e-10 / 4.7e-14 / 32 | 1e-10 / 6.2e-14 / 39 | 1e-10 / 7.4e-13 / 29 |

Matrix-free FP64 matvecs per single point: V2 3-4, V3 2, V2m1 1. V2/V3/V2m1 give the FP64 charges to the file
resolution; V1 gives the charges of the FP32-rounded matrix (1e-8 to 4e-7 e off), and its gradient error (up to
3e-8 Eh/Bohr) is first order in that charge error, because the Coulomb gradient assumes converged charges.

Finite differences of the fully assembled surface (`-dump_gradient` against central differences of `-sp` energies,
same flags and hook): the 2-point stencil is dominated by its h^2 truncation in every mode (caffeine all 24 atoms:
max 3.18e-7 Eh/Bohr at h = 5e-4 A, 3.18e-5 at 5e-3; peo201-water500 6 atoms 1.92e-7 / 1.92e-5; peo_12k 4 atoms
6.6e-8 / 6.6e-6; FP64 and all variants equal to two digits), so it cannot see the V1 error. A 4-point stencil
(h, 2h; h = 5e-4 A) can: caffeine 8 atoms max 7.7e-11 (FP64), 3.3e-9 (V1), 6.5e-11 (V2m1), 7.5e-11 Eh/Bohr (V3);
peo201-water500 4 atoms median 1.6e-10 (FP64), 1.8e-9 (V1), 1.5e-10 (V2m1), 1.5e-10 (V3), max 1.2e-8 (FP64, V2m1,
V3; set by the FP64 surface itself) and 1.8e-8 (V1). n = 1 per entry; atoms drawn at random (seed 7).

## NVE MD

`-md -md.thermostat none -md.temperature 300 -md.time_step 1`, seeds 42 and 43 (n = 2 per mode, a conjecture, not a
statistic), observables from `<name>.md.csv` (6 decimals, every 10 steps): drift = slope of a linear fit of E_tot
after the first 10 %; Epot mean and standard deviation over the second half. Trajectories diverge chaotically, so only
observables are compared.

| system, steps | mode | drift (Eh/ps), seed 42 / 43 | Epot mean (Eh), 42 / 43 | Epot std (Eh), 42 / 43 | CG iterations (median) |
|---|---|---|---|---|---|
| peo_12k, 5000 | FP64 | -7.4e-4 / -5.5e-4 | -1852.5859 / -1852.5758 | 0.106 / 0.120 | 23 |
| | V1 | -6.7e-4 / -6.6e-4 | -1852.5806 / -1852.5617 | 0.100 / 0.117 | 22-23 |
| | V2m1 | -6.7e-4 / -5.0e-4 | -1852.5945 / -1852.5676 | 0.100 / 0.124 | 24 |
| | V3 | -7.3e-4 / -5.4e-4 | -1852.5961 / -1852.5754 | 0.109 / 0.119 | 33-34 |
| caffeine, 20000 (device ppcg forced) | FP64 | 3.4e-7 / -9.7e-7 | -4.65984 / -4.65954 | 0.0022 / 0.0028 | 6 |
| | V1 | 6.4e-7 / -1.3e-6 | -4.65934 / -4.65890 | 0.0024 / 0.0027 | 6 |
| | V2m1 | 1.8e-7 / -2.1e-7 | -4.65989 / -4.65884 | 0.0023 / 0.0031 | 6 |
| | V3 | 6.5e-7 / -4.5e-7 | -4.65985 / -4.65900 | 0.0022 / 0.0028 | 8 |

Within these two seeds no variant differs from FP64 by more than the seed-to-seed spread: peo_12k Epot means span
0.034 Eh over all 8 runs (std 0.10-0.12 Eh), E_tot rises by 0.13-0.14 Eh in every run (the unrelaxed start
structure), drifts -5e-4 to -7.4e-4 Eh/ps. Not checked: longer runs, thermostats, other systems.

## Speed and device memory

PEO bulk, `-md -gpu cuda -gpu_strict true`, 20 steps, median of the step wall times from step 3 on; VRAM = "this
method" of the `CURCUMA_GFNFF_VRAM=1` report / nvidia-smi peak (20 ms sampling). n = 3 runs at 12690 and 25380 atoms
(spread <= 0.5 ms), n = 1 at 38070.

| atoms | mode | step (ms) | CG iterations (median) | FP64 matrix-free matvecs | VRAM this method / peak (MiB) |
|---|---|---|---|---|---|
| 12690 | FP64 | 53.0 | 20 | - | 3762 / 4324 |
| | V1 | 48.4 | 20 | 0 | 1410 / 1972 |
| | V2m1 | 53.1 | 22 | 1 | 1420 / 1982 |
| | V3 | 63.9 | 30 | 2 | 1420 / 1982 |
| 25380 | FP64 | 222.4 | 24 | - | 8314 / 8876 |
| | V1 | 181.9 | 24 | 0 | 4100 / 4662 |
| | V2m1 | 200.1 | 26 | 1 | 4140 / 4702 |
| | V3 | 246.8 | 36 | 2 | 4140 / 4702 |
| 38070 | FP64 | 444.7 | 23 | - | 15038 / 15600 |
| | V1 | 366.0 | 23 | 0 | 7754 / 8316 |
| | V2m1 | 404.9 | 25 | 1 | 7842 / 8404 |
| | V3 | 507.6 | 35 | 2 | 7842 / 8404 |

The saving is half of `d_A` (4 N^2 bytes) plus the cuBLAS dsymv stack (1.7 GB from about 11.6k atoms on). The
matrix-free FP64 product costs about 17 ms at 25380 atoms (estimated from step times: V2 with 3 of them 235 ms per step, n = 1;
the first form with sqrt/division and both triangles about 37 ms). V3 needs two per solve (the first FP32 round always leaves a true
residual of about |A - A32| |q| > tol) and 10-12 more CG iterations.

cuBLAS: a standalone test (`cublasSsymv`, LOWER, lda = N) raises `cudaLimitStackSize` from 1024 to 14624 B (+1738 MiB)
from 23171 atoms on (4 N^2 > 2^31 bytes), but not at every N (35250, 38070 and 46341: no growth). In the solver
(`CURCUMA_EEQ_FP32_MATVEC=ssymv`, V1, peo_25k, n = 1) the stack appeared (peak 6400 MiB instead of 4662) and the run
stopped in step 1: the float copies of the vectors put the residual of the local-inverse acceptance test at 5.2e5 x
tol (absolute tol 1e-10), so the solve fell back to Jacobi, which `-gpu_strict` stops. The own kernel with FP64 vectors
has neither problem.

## Reach of the RTX 5080 (default variant V2m1)

MD 250 steps (NVE), D4 list rebuilt during the run, n = 1 per size; inputs from `build_systems_g3.py` (copy of
`build_systems_38k.py`, 30/32/34 chains) and `curcuma_large_systems/peo_50k.xyz`.

| atoms | 38070 | 39480 | 42300 | 45120 | 47940 | 50760 |
|---|---:|---:|---:|---:|---:|---:|
| step median (ms) | 411.9 | 439.6 | 508.9 | 589.8 | 661.4 | 736.8 |
| D4 builds | 3 | 4 | 3 | 4 | 4 | 3 |
| this method (MiB) | 7842 | 8286 | 9344 | 10614 | 11734 | 12980 |
| nvidia-smi peak (MiB) | 8404 | 8848 | 9906 | 11176 | 12296 | 13542 |
| model `estimateGFNFFGPUMemoryFP32Eeq` (MiB) | 7757 | 8268 | 9339 | 10472 | 11667 | 12925 |

FP64 reference: 38070 atoms 15600 MiB peak, 39480 refused. Above 46340 atoms these runs use the 64-bit indices of GA3 on
a device for the first time (`k_eeq_build_matrix_f32`, the D4/CN/repulsion pair kernels); only the FP32 matrix fits
there. Balance at 50760 atoms: d_Af 9830 + tile partials 154 MiB, D4 pair list (8 B/pair, 207.9 M pairs) 1590,
`d_A_blocks` 546, non-bonded repulsion 501, the rest < 150 MiB.

Above 50760 atoms (switch on without variables = V2m1, 250 steps, n = 1; inputs `build_systems_g3b.py`, 38/39/40
chains): 53580 atoms 814.7 ms/step, 4 D4 builds, this method 14266 MiB (model 14246), peak 14828 MiB; 54990 atoms
856.3 ms/step, 4 D4 builds, 14918 MiB (model 14930), peak 15480 MiB of 16303; 56400 atoms refused by the estimate
(model 15629 MiB > free memory). **Limit of the RTX 5080 with the switch: 54990 atoms run MD, 56400 are refused**
(FP64: 38070 / 39480). Balance at 54990 atoms: d_Af 11535 + tile partials 181 MiB, D4 pair list 1729 (8 B/pair),
`d_A_blocks` 592 (FP64, sum N_f^2, not modelled), non-bonded repulsion 516, everything else < 200 MiB, context 561.
The next item after the matrix is the D4 pair list (1.7 GB); `d_A_blocks` in FP32 would free about 300 MiB, the
repulsion list is the next (0.5 GB).

## Memory estimate with the switch

`GPUUtils::estimateGFNFFGPUMemoryFP32Eeq` / `checkGPUMemoryAvailableFP32Eeq` (CUDA, `cuda/gpu_utils.cpp`): the model
of `estimateGFNFFGPUMemory` with 4 N^2 + 8 N ceil(N/128) for the matrix and the tile partials and no cuBLAS stack;
the wrapper calls it when `-gfnff.cuda_eeq_fp32` is set (ROCm: unchanged call). Switch off: the former function and
values (shared body `checkGPUMemoryAvailableModel(..., false)`). Model vs measured: -0.6 % to +0.1 % at 38070-54990
atoms, -1.3 % at 45120, -6.6 % / -8.9 % at 25380 / 12690 (missing `d_A_blocks`, far below the limit).

## Recommendation (proposal, the operator decides)

- If the switch is used, the default V2m1: charges FP64 within 1e-10 e, gradients within 1.2e-11 Eh/Bohr of FP64 on
  the 8 systems (n = 1 each), 4-point FD equal to FP64, NVE observables within the seed spread (n = 2), 9-10 % faster
  than FP64 at 25-38k atoms (equal at 12k), half the memory: 54990 instead of 38070 atoms on 16 GB.
- V3 checks the FP64 residual at the end of every solve (the only variant whose acceptance is a measured FP64
  residual): +11 to +14 % step time over FP64 at 25-38k. V2m1 accepts its last round without that check; in every
  single point here both stayed within 1.2e-11 Eh/Bohr of FP64 (within 7.7e-13 at 12k-38k atoms).
- V1 is the fastest (-18 % at 25k/38k) but its gradient is 1e-8..3e-8 Eh/Bohr off FP64 and the 4-point FD sees it:
  not recommended where FD-level consistency matters.
- `cublasSsymv` (float vectors) is not usable at the absolute tolerance 1e-10.

## Tested, not tested, not implemented

- Tested: one RTX 5080, PEO bulk 12690-54990 atoms without a cell, caffeine, polystyrene20, ammonium (+1),
  hydronium-water2 (+1, `frag_charge_model reference`), peo201-water500; single points, FD, NVE MD; default
  `localinv` preconditioner (device build), one GPU.
- Switch off, gate against the reference binary (e1041040): energy/gradient md5 of 5 structures, 5-step MD
  trajectories and Epot, CPU md5, SASS of all 656 former device functions identical (`k_li_blocks<double>` = former
  `k_li_blocks`); ctest -R "gfnff|structinv|gradient|method_catalog|param": 386 of 386 (1 skipped).
- Not tested: ROCm (not built; the HIP trait `has_eeq_fp32_matrix = false` keeps its calls), Vulkan, RTX 5090/H200,
  multi-GPU split (the switch is ignored when the split is active), periodic cells (the hybrid never uses the device
  projected PCG), the Jacobi preconditioner alone, other solve methods (Cholesky etc. allocate the FP64 matrix as
  before), dilute systems, long MD (> 5 ps), thermostats.
- Not implemented: FP32 `d_A_blocks`, an FP64 check after the last V2m1 round at no cost, the ROCm side.
- 🤖 AI-generated, ⚙️ machine-tested only; human production testing pending.
