# GFN-FF on CUDA: device memory balance for large systems (Dec 14, 2026)

Claude Generated, AI-generated measurement, machine-tested on one RTX 5080 (16303 MiB); human review pending.
PEO bulk without a cell (`/m2scratch/.../curcuma_large_systems/peo_*.xyz`), `-md -method gfnff -gpu cuda
-gpu_strict true`, defaults (ppcg + localinv, device D4 build), n = 1 per size unless stated.

## Switch

`CURCUMA_GFNFF_VRAM=1` (or verbosity >= 3) prints `GFNFF-VRAM` lines: every device buffer group of the workspace
and the EEQ solver in MiB, the device memory in use (cudaMemGetInfo) after the set-up, after calls 1 and 2 and at
every later new maximum, and the D4 sort temporaries during a D4 list build. Output only; the gate run with and
without the switch gave the same energy and gradient md5. ROCm (Dec 17, 2026): `-gfnff.dev_vram 1`, the pair-list
groups of `FFWorkspaceHip::deviceMemoryReport` itemised, the EEQ solver not.

## Balance (MiB)

| buffer | 12690 atoms | 25380 atoms |
|---|---:|---:|
| D4 pair list, 64 B/pair (2 int + 7 double: C6, r4r2ij, r0_sq, zetac6, r_cut, dc6dcn_ij/ji) | 2365 (38.75 M pairs) | 6587 (107.9 M pairs) |
| EEQ dense matrix `d_A`, N x N, both triangles | 1229 | 4914 |
| cuBLAS dsymv per-thread stack (local memory), appears once 8 N^2 > 1 GiB | 1738 | 1754 |
| EEQ per-fragment blocks `d_A_blocks` (nfrag = 18) | 137 | 273 |
| non-bonded repulsion pairs | 122 | 265 |
| all other listed buffers (localinv, H-bond scratch, CN list, terms, per-atom vectors) | 59 | 101 |
| library handles, kernel images, thrust (not itemised) | ~190 | ~190 |
| **used above the context** (context + other processes: 561) | **5838** | **14090** |
| D4 rebuild transient: key + permutation + gather buffer (20 B/pair) + thrust sort scratch (~12.4 B/pair) | +1196 | +3330 |

- The EEQ runs on the device: `EEQ solver (final charges): ppcg (auto) [GPU CUDA, WP7-E projected PCG]`. The timer
  "CPU EEQ (parallel to GPU)" is the host thread waiting for it. At 25380 atoms per step (`CURCUMA_PPCG_GPU_TIMING=1`,
  n = 3 steps): matrix build 30.6 ms (every step), CG 147-152 ms for 23-24 iterations (cublasDsymv on the lower
  triangle 4.6 ms each), true-residual check 4.6 ms.
- The cuBLAS stack: a standalone dsymv test raises `cudaLimitStackSize` from 1024 to 14624 B at N = 11586
  (11585: no change); `cublasSetWorkspace` does not remove it, and a 4 MiB workspace changes the result bits.
- Peak: the set-up peak (D4 build with sort temporaries, before `d_A`) is lower than the state after call 2. The D4
  list is rebuilt during MD (skin 10 Bohr, rebuild at 5 Bohr displacement: step 97 at 300 K for peo_25k); the rebuild
  allocates the sort temporaries on top of everything: 25380 atoms need about 17.4 GB and stop with
  `cudaMalloc failed: out of memory` at step 97 (reference binary 07e148fb, n = 1). Short runs (6 steps) pass.
- Many fragments: `d_rhs_constraint_cols` and `d_Z2_persistent` were N x nfrag each (peo_water_12k, 12498 atoms:
  2 x 263 MiB); the projected PCG reads neither. Since the second change of this date they are allocated on first use
  by the paths that read them (WP7-A Cholesky/general Schur, WP7-C pcg, ldlt; `ensureConstraintCols`, same values).
  n = 3 each, reference vs new, VRAM peak / step median: peo_water_12k 6594 MiB / 57.0 ms -> 6066 MiB / 57.2 ms,
  peo_water_25k (24999 atoms) 13380 MiB / 260.4 ms -> 11452 MiB / 260.6 ms; peo_25k (18 fragments) 14650 -> 14642 MiB.
  peo_water_25k MD 250 steps: reference out of memory at the first D4 rebuild (step 67), new 250 steps with 4 rebuilds.

## GA1: D4 rebuild without the sort temporaries (Dec 14, 2026)

Without a cell the device D4 list was built by the two-pass kernel (atomic slot per row) and then key-sorted into
(i, j) order: key + permutation + gather buffer (20 B/pair) and thrust's sort scratch on top of the list. The ordered
row build of L1 (`k_disp_rows_*`, one block per row, block prefix sum) writes the same list in its final order; it now
runs with and without a cell (`list_fast_rebuild`, default true; false = former two-pass + sort). Same list:
`CURCUMA_GFNFF_LISTHASH=1` hashes equal over 25 builds (caffeine, 3000 steps at 1500 K) and 7 builds (peo201-water500,
400 steps); 5-structure SP/MD md5 and both trajectories identical to the reference binary (e91ae61c).
- peo_25k MD 250 steps: reference out of memory at the first rebuild (call 96); now 250 steps with 2 rebuilds, VRAM
  peak (nvidia-smi every 20 ms) 14644 MiB = the steady state. peo_12k: peak 7120 -> 6396 MiB. n = 1 each.
- Build time per rebuild (n = 2-3): peo_12k count + build + sort 60 ms -> count + rows build 9.6 ms; peo_25k 175 ->
  31 ms. MD step median unchanged (12k 54.2 / 54.2 ms, 25k 223.9 / 224.2 ms, n = 3).

## GA2: compact D4 list on the device (Dec 15, 2026)

Without a cell, with the per-step C6 refresh on the tabulated dc6dcn path (defaults) and without a multi-GPU split,
the device keeps per D4 pair only (i, j), 8 B instead of 64 B. `k_dispersion_compact` evaluates per pair inside r_cut:
C6 and dC6/dCN with the statements of `k_dc6dcn_per_pair_tab` from the partner tables A/W of the step, r4r2ij and R0^2
from tables per ordered element-type pair, zetac6 = zeta_i zeta_j (`k_disp_atom_zeta`), the one r_cut, then the
statements of `k_dispersion`. Energy, gradient and dE/dCN are fixed-point sums, so only the per-pair value has to be the
same double. Checks: at every build the type-pair tables are compared bit for bit with what `k_disp_rows_build` itself
writes for a test system holding every ordered type pair (failure: full list, warning); `CURCUMA_GFNFF_LISTHASH=1`
hashes the compact list expanded to the full columns: equal to the full build at all 32 gate builds; energy/gradient
and trajectory md5 identical (5 structures, caffeine 3000 steps 1500 K, peo201-water500 400 steps); ctest subset 386/386.
Full list kept (reason in the `GFNFF-VRAM d4-build` line): cell, `list_fast_rebuild false`, frozen CN, C6 refresh off,
`CURCUMA_DC6DCN_TABLES=0`, > 48 element types, helper devices (a compact set-up list is expanded when they are
configured; never run, one GPU here), `CURCUMA_GFNFF_D4_COMPACT=0`. The small charged gate systems (ammonium,
hydronium-water2) build no device D4 list and are not covered by the compact path.

| buffer (MiB) | 12690 before | 12690 after | 25380 before | 25380 after |
|---|---:|---:|---:|---:|
| D4 pair list | 2365 | 296 | 6587 | 823 |
| device used, nvidia-smi peak over 6 steps (n = 3, equal in all runs) | 6396 | 4324 | 14642 | 8874 |
| same over 250 MD steps with 2 D4 rebuilds (n = 1) | 6396 | 4324 | 14644 | 8876 |
| MD step median, 6-step runs (n = 3) | 54.2 | 52.5 | 224.2 | 219.5 |

## GA2 on ROCm (Dec 17, 2026)

Claude Generated, machine-tested on one RX 9060 XT (gfx1200, 16 GiB); human review pending. The ordered ROCm list
holds per pair (i, j) and the gather CSR (partner, pairidx, is_i per directed edge), plus C6, r4r2ij, R0^2, zetac6,
r_cut and dC6/dCN(i), dC6/dCN(j): 88 B/pair. The compact list keeps (i, j) and the CSR, 32 B/pair; r4r2ij and R0^2
come from tables per ordered element-type pair, zetac6 from a per-atom zeta, r_cut is one number. Readers: the default
gradient kernel `k_dispersion_halfgather_uv_shfl_compact` (C6 and dC6/dCN from `d_disp_uv` per edge, as before) and
the energy-only `k_dispersion_compact_energy` (C6 with the statements of `k_dc6dcn_per_pair_uv`).
- Built only without a cell, on the fused uv path (C6 refresh on, symmetric C6 table, `rocm_dc6dcn_tables` off), with
  the default kernel switches (`rocm_fixed_point`, `rocm_disp_half`, `rocm_gather_shfl`), CN not frozen, no helper
  devices, <= 48 element types; otherwise the full list, the reason in the `GFNFF-VRAM d4-build` line
  (`-gfnff.dev_vram 1`). `-gfnff.dev_d4_compact false` keeps the full list (default on, as CUDA).
- Every build runs `k_disp_pairs_static`, the writer of the full columns, over the list in chunks of 2^21 pairs and
  compares r4r2ij, R0^2, zetac6, r_cut bit for bit with the compact values; a difference keeps the full list with a
  warning. Helper devices configured after a compact set-up build expand it to the full list.
- The virial needs a cell, the compact list is built without one: the virial path refuses a compact list (error).
- Above 2^31 directed edges (2^30 pairs) the build stops with an error instead of overflowing the int CSR indices.

Checks (same binary): `-sp` gradient dumps of w1k (3000 atoms) and caffeine and their 20-step MD diagnostics equal the
md5 of the binary before the change; energy-only `-sp` (no gradient dump) prints every energy term to 16 digits
equal with and without `dev_d4_compact` (w1k, caffeine); w4k (12288 atoms) MD 1500 steps with 18 D4 builds: `.md.csv`
energies, 32 trajectory frames and the final geometry identical to the full-list run (only the wall-time column
differs).

| water lattice, no cell, MD | w4k 12288 atoms, 35.4 M pairs | | w8k 24000 atoms, 84.1 M pairs | |
|---|---:|---:|---:|---:|
| | full | compact | full | compact |
| D4 seven double columns (MiB, VRAM report) | 1889 | 0 | 4490 | 0 |
| D4 idx_i + idx_j and CSR (MiB, both) | 270 + 810 | 270 + 810 | 641 + 1924 | 641 + 1924 |
| VRAM peak, rocm-smi every 0.3 s (MiB, n = 3, spread < 0.1) | 5035 | 3145 | 12982 | 8490 |
| step median of calls 3-9 (ms, median of n = 3) | 61.37 | 61.33 | 184.87 | 184.61 |

Not run: cells, the multi-GPU D4 split (expansion path only through the one-device ctest), more than 2^30 pairs,
non-default kernel switches (they keep the full list).

## GA3: 64-bit indices above 46340 atoms (Dec 15, 2026; not run on a device)

- Pair kernels over N (N-1)/2 linear indices (CN pair list, D4 two-pass build, non-bonded repulsion build, H-bond
  A-B pairs): 64-bit thread index and row offsets, grid from `getLaunchConfig64`; before, the index and
  `i (2N-i-1)/2` overflowed int above 46341 atoms (the repulsion and CN builds are the default path without a cell).
- EEQ (`eeq_solver_gpu.cu`): `d_A` is a `CudaBufferBig` (64-bit element count; CUDA only); `k_eeq_build_matrix` uses
  64-bit tid, triangle offsets and element indices, `k_pcg_extract_diag_inv` a size_t index; above 2^31 elements the
  ppcg matvec calls `cublasDsymv_64`. The constructor tries to allocate d_A above 46340 atoms (empty if the device
  lacks the memory); the projected PCG without a split now refuses an empty d_A (before: writes through a null
  pointer); the direct paths (Cholesky, LU, Schur, ldlt, sytrf, mixed FP32) still refuse above 2^31 elements.
- Checked: bitwise below the limit (5-structure SP/MD md5, both long trajectories, all 351 + 118 list hashes, the
  two-pass list path `list_fast_rebuild false` over 300 steps); a host copy of both index maps gives the inverse at
  every row boundary for N = 1000 ... 200000 (3.06 M checks). Not run above 46340 atoms: d_A alone needs 20 GB at
  50k atoms (RTX 5080: 16 GB). `cublasDsymv_64` on > 2^31 elements and the ROCm solver (own buffers) are unchecked.

## Triangular storage of d_A: not done

The ppcg matvec is `cublasDsymv(LOWER, lda = N)`: it reads only the lower triangle, but in the full column-major
layout. A packed or block-triangular matrix needs another matvec (`cublasDspmv` or an own kernel) whose summation
order is not that of cuBLAS, so the result is not bitwise the current one. Mapping only the needed pages of the full
layout (CUDA virtual memory) frees nothing: the unused part of column j is 8 j bytes < 2 MiB granularity. Besides,
`k_li_blocks` (device local inverse) reads A(idx[r], idx[c]) in block order, i.e. both triangles, and the Cholesky,
LU and sytrf paths factorise the full matrix. Gain if the bit identity is given up: 4 N^2 bytes (2457 MiB at 25380
atoms) plus the cuBLAS stack (1.7 GB) with an own kernel; would need a tolerance gate decided by the operator.

## Memory estimate (GA4, recalibrated Dec 15, 2026)

`GPUUtils::estimateGFNFFGPUMemory` (CUDA) models the balance after GA1/GA2: D4 pairs per atom 7000 N / (N + 16400)
(fit to the PEO bulk inputs at 2820-25380 atoms, exact there; the new inputs at 19740-38070 atoms have 19-25 % fewer
pairs, 3212-3963 per atom, so the D4 term is 92-270 MiB high there), 8 B/pair (compact list), no
rebuild transient, 8 N^2, the cuBLAS stack (14624 B x SMs x threads per SM above 1 GiB), 14 kB/atom, 200 MiB.
`checkGPUMemoryAvailable` refuses when the estimate exceeds the free memory and warns above `threshold` (0.8) of it.
Model vs measured ("this method", VRAM report, n = 1, PEO bulk, 250-step MD each with 2-3 D4 builds):

| atoms | 12690 | 19740 | 25380 | 28200 | 31020 | 35250 | 38070 | 39480 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| model (MiB) | 3697 | 5818 | 8084 | 9404 | 10849 | 13246 | 14998 | 15921 |
| measured (MiB) | 3762 | 5828 | 8312 | 9452 | 10914 | 13262 | 15038 | refused |
| nvidia-smi peak, 20 ms sampling (MiB) | 4324 | 6390 | 8876 | 10014 | 11476 | 13824 | 15600 | - |
| MD step median (ms) | 52.9 | 117.4 | 220.2 | 256.0 | 310.0 | 390.9 | 455.3 | - |

The model lacks `d_A_blocks` (sum N_f^2, 5.6 % of d_A for PEO chains): 2-3 % low at 12-25k; at 19-38k the high D4
term compensates it (agreement within 0.6 %, by cancellation). Limit of the RTX
5080 (16303 MiB, 561 MiB context): 38070 atoms run MD (peak 15600 MiB); 39480 atoms are refused (estimate 15921 MiB
> 15350 MiB free; with the context 16.5 GB, more than the card). Before GA1/GA2: 25380 atoms stopped at the first D4
rebuild, 27.3k atoms was the modelled limit without a rebuild. Intermediate inputs: `build_systems.py` copy with 14,
20, 22, 25, 27, 28 chains, written to `/m2scratch/.../gpu_work/systems/` (not in the repository).

## Fix: dc6dcn skip check wrote past its buffer above 8192 atoms (Dec 15, 2026)

`k_check_dc6dcn_skip` writes one per-block maximum per 256-atom block into `d_dc6dcn_block_max`, which had 32 slots
since May 2026: above 8192 atoms it wrote past the allocation. At 28200 atoms this ended in
`cudaErrorInvalidAddressSpace` in the first step (compute-sanitizer: invalid global write in k_check_dc6dcn_skip);
at 12690/25380 atoms the writes landed in unused memory (energy and gradient md5 equal before/after the fix). The
buffer now grows to the grid size. The skip flag it feeds is not read (`shouldSkipDc6dcn` has no caller); its final
reduction reads only the first blockDim slots (> 65536 atoms), left as is.

Not modelled or not tested: dilute systems (fewer D4 pairs, estimate high), periodic cells (Ewald tables), the
multi-GPU split, Cholesky/LU/sytrf paths, other GPUs (RTX 5090, H200), ROCm (own estimate unchanged).
