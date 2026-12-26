# GFN-FF on ROCm: projected PCG without the EEQ matrix (`-gfnff.rocm_eeq_no_matrix`, Dec 17, 2026)

Claude Generated. 🤖 AI-generated, ⚙️ machine-tested on one RX 9060 XT (gfx1200, 16 GiB); human review and
production testing pending. Opt-in, default false; changes results when on (class C). Off: bitwise the former code
(gate below).

## What it does

The ROCm projected PCG (`rocm/eeq_solver_hip.hiph`, the default EEQ from `eeq_ppcg_min_atoms` = 500 atoms on) holds the
dense FP64 matrix `d_A` (8 N^2 bytes, 4.3 GiB at 24000 atoms) for the residual product, the local-inverse blocks and the
diagonal; the CG product itself is matrix-free in FP32 since K9 (`-gfnff.rocm_eeq_matfree`). With the switch the
projected PCG keeps no N x N buffer:

- At each matrix (re)build an O(N) snapshot of the operator is stored: `(x, y, z, alpha)` per atom and the diagonal
  `gam + sqrt(2/pi)/sqrt(alpha)` (`k_eeq_nm_prepare`), plus the FP32 operator of the K9 kernels.
- FP64 product (initial residual, reliable-update residuals, acceptance check of the local inverse):
  `k_eeq_nm_matvec_tiles` forms every lower-triangle entry once per 128 x 128 tile with the expressions of
  `k_eeq_build_matrix_hip` in its rsqrt form, adds it to row and column, writes per-tile partials (ceil(N/128) x N
  doubles) that `k_eeq_nm_reduce` sums in a fixed order. Workgroup barriers only, no wavefront-width assumption, no
  atomics. The entry depends on squared coordinate differences and `alpha_i + alpha_j` only, so the operator is exactly
  symmetric; against `d_A` it agrees to rounding (contraction choices of the compiler), not bit for bit.
- FP32 CG product: the K9 kernels, also when `rocm_eeq_matfree` is false.
- Local-inverse device build: `k_li_blocks_nm_hip`, a copy of `k_li_blocks_hip` whose gather forms the entries from the
  snapshot (a copy, so the ISA of the default kernel is unchanged). Jacobi diagonal from alpha/gam (`k_eeq_diag_inv_hip`).
- Paths that still need `d_A` allocate it on first use as before and print a warning once: the dense
  Cholesky/LU solve (below `eeq_ppcg_min_atoms`, or as a fallback), the dense residual check that belongs to it.
  `solve_method sytrf` has its own buffers. The multi-GPU EEQ split is not used with the switch (warning once).
- Convergence test unchanged: only the FP64 residual |P(b - A q)| <= tol ends a solve.

Why an own switch instead of mapping `-gfnff.cuda_eeq_fp32` onto the ROCm constructor: the CUDA mode stores the matrix
in FP32 (4 N^2 bytes), this mode stores none, and ROCm had its matrix-free FP32 CG product already (K9). The constructor
argument `fp32_matrix` of `EEQSolverHip` still refuses (the CUDA trait `has_eeq_fp32_matrix` stays false on ROCm).
Reading: `RocmGfnffOptions::eeq_no_matrix` (`GFNFFHipComputationalMethod::readRocmOptions`).

## Gate (same build, `-sp -gpu rocm -gpu_strict true -gfnff.cache_topology false`, fresh directory)

(a) Switch off against the plugin of 0f9cf627: gradient md5 w1k (3000 atoms) `a14c83bc...` and caffeine `3ca426ea...`
equal, also with an explicit `-gfnff.rocm_eeq_no_matrix false`; w4k (12288 atoms) MD 200 steps (csvr, seed 42):
`.md.csv` columns 1-14 (all but remaining and wall time) and `final.json` identical.

(b) Switch on against off, single points with `-gfnff.dev_eeq_no_reuse 1` (the single point solves the device EEQ);
caffeine, polymer, polymer_2x with `-gfnff.solve_method ppcg -gfnff.eeq_ppcg_min_atoms 1` in both runs. Charges from
`-dump_atomic_charges` (10 decimals, resolution 1e-10). n = 1 per entry:

| system (atoms) | max \|dq\| (e) | max \|dG\| (Eh/Bohr) | \|dE\| (Eh) | CG iterations off / on | FP64 / FP32 products per solve |
|---|---|---|---|---|---|
| caffeine (24) | 0 | 2.2e-16 | 7.1e-15 | 7 / 7 | 4 / 7 |
| polymer (1410) | 0 | 1.3e-15 | 8.5e-14 | 15 / 15 | 4 / 15 |
| polymer_2x (7320) | 0 | 4.0e-15 | 0 | 19 / 19 | 4 / 19 |
| w1k (3000) | 0 | 2.4e-15 | 2.3e-13 | 10 / 10 | 4 / 10 |
| w4k (12288) | 0 | 3.3e-15 | 2.3e-13 | 11 / 11 | 4 / 11 |
| w8k (24000) | 1e-10 | 2.6e-14 | 1.4e-12 | 11 / 11 | 4 / 11 |

(c) Finite differences of the assembled surface (`-dump_gradient` against central differences of `-sp` energies,
h = 1e-4 A, polymer with ppcg forced and the hook above, 6 components drawn with seed 7): max deviation 2.26e-9 Eh/Bohr
with the switch, 2.18e-9 without; both at the level set by the printed energy (1e-12 Eh / 2h).

(d) MD (csvr, seed 42), step time = median of the `-gfnff.dev_stepphase` totals from call 3 on, n = 3 runs per entry
(spread <= 0.7 ms); VRAM peak = rocm-smi every 0.3 s, process included:

| water lattice | step off / on (ms) | VRAM peak off / on (MiB) |
|---|---|---|
| w4k, 12288 atoms, 200 steps (VRAM: 20 steps) | 59.6 / 73.8 | 3167 / 2023 |
| w8k, 24000 atoms, 30 steps | 184.2 / 242.1 | 8557 / 4126 |

w4k 200 steps: `.md.csv` energies (6 decimals) of the run with the switch equal to those without; no drift
comparison beyond that. The extra time is the FP64 product: 37 ms per product at 24000 atoms (rocprofv3), 4 per solve;
a kernel with the entry reduced to its squared distance still took 18 ms, so the gfx1200 FP64 rate bounds it (an FP32
seed with two FP64 Newton steps instead of `rsqrt` was slower, 42 ms). Before, the 4 products were `rocblas_dsymv` on
the stored matrix plus one matrix build per step.

Reach, MD 5 steps, compact D4 list, n = 1 per size:

| atoms | switch | result | VRAM peak (MiB) | D4 pairs (M) | step median (ms) | model (MiB) |
|---|---|---|---:|---:|---:|---:|
| 24000 | off / on | runs / runs | 8557 / 4126 | 84.1 | 184 / 242 | - / 4164 |
| 31944 | off / on | runs / runs | 13422 / 5574 | 119.7 | 314 / 402 | - / 5696 |
| 41472 | off / on | refused by the former estimate / runs | - / 7416 | 164.1 | - / 643 | - / 7579 |
| 52728 | on | runs | 9695 | 218.4 | 1093 | 9843 |
| 65856 | on | runs | 12481 | 283.9 | 1657 | 12523 |
| 81000 | on | runs | 15620 | 360.1 | 2350 | 15655 |
| 98304 | on | refused by the estimate (19279 MiB) | - | - | - | 19279 |

Limit of the 16 GiB RX 9060 XT for water: 31944 atoms without the switch (41472 refused; d_A alone would be 12.8 GiB),
81000 atoms with it. At 81000 atoms the VRAM report lists the compact D4 list (idx_i + idx_j 2747 MiB, gather CSR
8242 MiB: 71 % of the method's 15500 MiB), non-bonded repulsion 737 MiB, the FP64 tile partials 391 MiB, the local
inverse 47 MiB and about 3.3 GiB not itemised; the D4 pair list is what runs out first. Sizes between 81000 and 98304
were not tried; above 46340 atoms these runs use the 64-bit pair indices on a ROCm device.

## Memory estimate

`GPUUtils::estimateGFNFFGPUMemoryEeqNoMatrix` / `checkGPUMemoryAvailableEeqNoMatrix` (`rocm/gfnff_rocm.hip`), called by
the wrapper when the switch is set and the run has no cell (ROCm otherwise: the former estimate, unchanged).
Model: 32 B per D4 pair with min((N - 1)/2, 5000 N / (N + 10000)) pairs per atom, the tile partials 8 N ceil(N/128),
50 kB per atom and 400 MiB; refused when the estimate exceeds the free memory, a warning above 80 % of it. The pair
term is a fit to the water lattices above (0.7 % to 1.8 % above their D4 lists from 24000 to 65856 atoms, 0.1 % at 81000) and is
2 % above the PEO bulk list of the CUDA measurement (207.9 M pairs at 50760 atoms); the CUDA form 7000 N / (N + 16400)
is 19-31 % higher on the water lattices and would refuse runnable sizes at 32 B/pair. Against the rocm-smi peaks of the reach table:
+0.2 % to +2.6 % (24000: 4164 vs 4058-4126). Calibrated on water lattices only; a dilute system or a system with more
D4 pairs per atom is not covered (the estimate can be low there).

## Tested, not tested, not implemented

- Tested: one RX 9060 XT, water lattices 3000-81000 atoms without a cell, caffeine, polymer, polymer_2x; single
  points, FD (one system), MD up to 200 steps; default local-inverse preconditioner built on the device; one GPU.
  ctest `gfnff_rocm_eeq_nomatrix` (polymer_2x, switch on against off, no `d_A` in the VRAM report).
- Not tested: `eeq_distance_cutoff` (the switch-off reference run already stops under `-gpu_strict` with a 30 Bohr
  cutoff: indefinite local blocks, CPU fallback), the host-built local inverse, Jacobi only, charged systems and charge
  groups, `dev_rocm_eeq_fp32 0` (every product in FP64), periodic cells (the hybrid solves its EEQ on the host),
  long MD, thermostats other than csvr, other AMD GPUs (wave64), CUDA (not affected: own switch).
- Not implemented: an FP64 product cheaper than O(N^2) FP64 work per call; the split with the switch.
- 🤖 AI-generated, ⚙️ machine-tested only; human production testing pending.
