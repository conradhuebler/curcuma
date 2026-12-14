# GFN-FF on CUDA: device memory balance for large systems (Dec 14, 2026)

Claude Generated, AI-generated measurement, machine-tested on one RTX 5080 (16303 MiB); human review pending.
PEO bulk without a cell (`/m2scratch/.../curcuma_large_systems/peo_*.xyz`), `-md -method gfnff -gpu cuda
-gpu_strict true`, defaults (ppcg + localinv, device D4 build), n = 1 per size unless stated.

## Switch

`CURCUMA_GFNFF_VRAM=1` (or verbosity >= 3) prints `GFNFF-VRAM` lines: every device buffer group of the workspace
and the EEQ solver in MiB, the device memory in use (cudaMemGetInfo) after the set-up, after calls 1 and 2 and at
every later new maximum, and the D4 sort temporaries during a D4 list build. Output only; the gate run with and
without the switch gave the same energy and gradient md5. ROCm has no report (no `deviceMemoryReport`).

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
- Many fragments: `d_rhs_constraint_cols` and `d_Z2_persistent` are N x nfrag each (peo_water_12k, 12498 atoms:
  2 x 263 MiB); the projected PCG reads neither.

## Memory estimate

`GPUUtils::estimateGFNFFGPUMemory` (CUDA) models the balance above: D4 pairs per atom 7000 N / (N + 16400) (fit to
PEO bulk at 2820-25380 atoms), 64 B/pair + 33 B/pair rebuild transient, 8 N^2, the cuBLAS stack (14624 B x SMs x
threads per SM above 1 GiB), 14 kB/atom, 200 MiB. `checkGPUMemoryAvailable` refuses when the steady part exceeds the
free memory and warns when the rebuild peak exceeds `threshold` (0.8) of it. Model vs measured: 12690 atoms 5767 vs
5838 MiB, 25380 atoms 13848 vs 14090 MiB (both lack `d_A_blocks`); peo_water_12k 5671 vs 6032 MiB (N x nfrag
buffers not modelled). Limits on this card from the model (PEO-like density, 15350 MiB free): 27.3k atoms for a run
without a D4 rebuild, 23.3k atoms for MD. 50760 atoms: 37.8 GB steady, refused ("missing 22.8 GB"); before, the
estimate formed N*N in int and refused by overflow.

Not modelled or not tested: dilute systems (fewer D4 pairs, estimate high), periodic cells (Ewald tables), the
multi-GPU split, Cholesky/LU/sytrf paths, other GPUs (RTX 5090, H200), ROCm (own estimate unchanged).
