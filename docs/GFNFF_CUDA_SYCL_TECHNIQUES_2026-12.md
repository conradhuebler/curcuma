# GFN-FF on CUDA: techniques from the SYCL kernels (Dec 24, 2026)

🤖 AI-generated, ⚙️ machine-tested on one RTX 5090 (32 GB); no human production testing. Source of the techniques:
[GFNFF_SYCL.md](GFNFF_SYCL.md), section "Candidates for CUDA and ROCm". Branch `feature/gfnff-cuda-sycl-techniques`.

## Result

The pair and H-bond lists without a cell are now built one row per warp, with a sphere test around 32 consecutive atoms
first. This gives the same lists and the same bits, and saves 47 ms per MD step at 41472 atoms (274.6 -> 227.8 ms).
Two rounding-changing opt-ins together take the step at 41472 atoms to 126 ms with the matrix-free EEQ:

- FP32 coordinates relative to the tile in the matrix-free EEQ product
- FP32-pair Coulomb tiles

No default was changed.

## What was kept

| Technique (switch, `-gfnff.<name>`) | Default | Bits | Measured, 41472 atoms, wall per MD step |
|---|---|---|---|
| Row-per-warp lists with spheres (`dev_cuda_row_lists`, bit mask: 1 CN, 2 D4, 4 repulsion, 8 HB donor-acceptor pairs, 16 hydrogens near each atom) | on (31) | same | 274.6 -> 227.8 ms |
| Forces on j in three fixed-point arrays, D4 compact rows and repulsion; repulsion force on i summed per warp (`dev_cuda_soa_forces`) | on | same | 228.8 -> 227.8 ms, within noise (see below) |
| H-bond forces on A and H summed in the warp before the atomic (`dev_cuda_hb_shared`) | on | same | 228.5 -> 227.8 ms; kernel 22.7 -> 19.5 ms (default), 55.0 -> 30.4 ms (matrix-free) |
| Eight loads in flight in `k_eeq_free_reduce`, `k_li_csr_spmv` (`dev_cuda_eeq_loads`) | on | same | 229.0 -> 227.8 ms |
| Matrix-free FP32 product: coordinates relative to the row tile in FP32, no FP64 per element (`dev_cuda_eeq_free_rel`) | on inside the opt-in `dev_eeq_gpu_free 1` | rounding of the approximate CG matrix | 229.6 -> 164.7 ms (matrix-free opt-in) |
| Coulomb tiles in FP32 pairs (two floats), near pairs afterwards in FP64 (`dev_cuda_coulomb_xe 1`) | off (opt-in) | rounding | 227.8 -> 189.8 ms (default), 164.7 -> 126.3 ms (matrix-free) |

All A/B numbers are n = 2, median.

## Bit-identical techniques: acceptance

Reference: a worktree build of `d890d8f7` plus the fix `9f87c099`, with identical CMake options.

The md5 of `-dump_gradient`, `md.csv` and `.diag.jsonl` is identical to the reference on every case run:

- no-cell `-sp`: caffeine, glucopyranoside, water8, urea197, peo201-water500, 7320 and 20736 atoms
- no-cell MD: peo201-water500 for 200 steps, 7320 atoms for 100 steps, 20736 atoms for 20 steps
- gate B, 14 cases: cell NVE/NPT/Berendsen, PME NVE/NPT, `wbox8`, `wrect`
- skewed-cell gate, 16 cases: s8/s14/t14/s18, with and without PME

The list hashes (`-gfnff.dev_listhash 1`, now with the CN pair list) are equal to the reference and to mask 0.

The SASS of all 740 pre-existing functions of `libcurcuma_cuda.so` is unchanged; 19 new functions were added.

The CN row kernel first gave different bits. The cause was that nvcc contracts `rcov_i + rcov_j` of
`k_generate_cn_pairs_write` into `fma(rcov_d3[zi], scale, rcov_d3[zj] * scale)`. The new kernel writes that fused
multiply-add out with `__fma_rn`. Only the md5 gate found this; the energies did not show it.

Negative control of the sphere test (`TW_SPHERE_MARGIN` in `cuda/gfnff_kernels_tuned.cuh`):

- margin -100: lists still equal. The sphere radius is large, so the margin hardly matters.
- margin -20000 (radius below the pair cutoff): D4 list 3038582 -> 3030495 pairs on peo201-water500, 9484482 -> 9389278
  at 7320 atoms. The list hash catches the loss.
- Reverted to 1.0f.

## Rounding-changing opt-ins: accuracy

The `-sp` energy and gradient on 26 structures of `test_cases/structures` are within these limits of the CPU:

| Variant | max dE (Eh) | max dg (Eh/A) |
|---|---|---|
| CUDA default | 7.0e-12 | 1.5e-13 |
| `dev_cuda_coulomb_xe 1` | 6.5e-12 | 1.5e-13 |

`-sp` takes the charges of the set-up, which come from the CPU EEQ. A device EEQ therefore runs only after a move. The
second test is 10 NVE steps from the same start, compared step by step with the CPU (all 26 structures):

| Variant | max dE (Eh) | max dq (e) |
|---|---|---|
| CUDA default | 9.9e-12 | 4.2e-11 |
| `coulomb_xe` | 9.9e-12 | 4.2e-11 |
| matrix-free, former product (`free_rel 0`) | 9.9e-12 | 1.5e-10 |
| matrix-free, new product | 1.8e-11 | 2.6e-10 |

The matrix-free runs used ppcg on every structure. Their charge deviation is set by the CG tolerance.

The other checks passed:

- **FD gate** of the assembled `-sp` gradient, 12 components, h = 1e-4 A: caffeine 7.1e-9 Eh/A, urea197 2.2e-7 Eh/A. The
  values are equal with and without `coulomb_xe`; the urea197 deviation is known (TODO.md).
- **NVE, 2 ps** at 7320 atoms (not equilibrated, so it heats by 3.2e-2 Eh in every variant): the fitted drift is
  1.180e-2 Eh/ps for the former kernels and 1.161e-2 to 1.181e-2 Eh/ps for all opt-ins. The end energies differ by
  4.4e-4 Eh at most, which is the divergence of the trajectories.
- **Two runs** (200 steps at 7320 atoms) give bitwise the same `.diag.jsonl` and `md.csv`, without the wall-clock
  column, for `coulomb_xe`, matrix-free, and both together.

## Timing on one RTX 5090

Water boxes without a cell (7320 atoms: polymer in water), wall time per MD step from two run lengths, n = 2, median, ms.
"Before" is the merge `d890d8f7`. Matrix-free = `-gfnff.cuda_eeq_fp32 true -gfnff.dev_eeq_gpu_free 1 -gfnff.dev_eeq_f32_acc 1`.

| Atoms | default before | default after | matrix-free before | matrix-free after | matrix-free + `coulomb_xe` | B70 (SYCL) |
|---|---|---|---|---|---|---|
| 7320 | 10.7 | 10.2 | 12.6 | 9.1 | 7.6 | 7.3 |
| 20736 | 80.2 | 69.3 | 82.1 | 55.2 | 45.4 | 40 |
| 41472 | 273.8 | 228.7 | 276.0 | 165.1 | 126.0 | 115 |
| 77760 | fails (memory) | fails (memory) | 845.1 | 450.9 | 324.2 | 300 |

At 77760 atoms, `-gfnff.cuda_eeq_fp32 true` alone (stored FP32 matrix, 24 GB) also fits: 668.7 ms.

**Matrix-free FP32 EEQ as a default (evidence only, not changed).** After this change the matrix-free opt-in is faster than
the default at every size measured, by 11 % at 7320 atoms and by 28 % at 41472 atoms. Of the two, it is the only one that
runs 77760 atoms in 32 GB. Its charges agree with the CPU to 2.6e-10 e over 10 MD steps on 26 structures. It is class C:
the FP32 matrix is an approximation that the FP64 residual corrects. A default switch above about 7000 atoms is supported
by these numbers from one card. Before such a switch, it needs a run on a card with a high FP64 rate (H200) and the
GMTKN55/S30L checks, which were not run here.

Per kernel, CUPTI, 41472 atoms, ms per step (kernels on several streams overlap, so the times are durations, not shares
of the wall time):

| Kernel | default before | default after | matrix-free before | matrix-free after |
|---|---|---|---|---|
| FP64 `symv` (cuBLAS) | 83.2 | 83.4 | - | - |
| FP32 product without a matrix | - | - | 97.9 | 34.7 |
| FP64 check product | - | - | 18.8 | 18.8 |
| repulsion | 46.4 | 45.6 | 23.6 | 8.3 |
| Coulomb tiles | 45.6 | 45.5 | 45.5 | 45.5 |
| EEQ matrix build | 38.9 | 38.9 | - | - |
| D4 compact rows | 38.0 | 39.9 | 44.2 | 29.1 |
| H-bond detection | 27.5 | 4.1 | 27.5 | 4.1 |
| H bonds | 22.7 | 19.5 | 55.0 | 30.4 |
| H-bond donor-acceptor pairs | 17.3 | 0.7 | 17.3 | 0.7 |
| wall (CUPTI run) | 269.5 | 224.5 | 270.9 | 162.7 |

At 20736 atoms (default): H-bond detection goes from 7.2 to 1.9 ms, donor-acceptor pairs from 4.3 to 0.19 ms, and H bonds
from 5.5 to 5.7 ms. The wall time goes from 75.9 to 66.5 ms.

The SoA forces have no clear gain on this card. With them switched off (`dev_cuda_soa_forces 0`, 41472 atoms, CUPTI), D4
takes 38.0 ms instead of 39.9 ms and repulsion 46.9 ms instead of 45.6 ms. The wall time is 223.1 ms against 224.5 ms
there, but the n = 2 A/B runs gave 228.8 against 227.8 ms. They stay on because they are bitwise and cost nothing; this
is within noise.

## Review limits (Dec 25, 2026, independent review, one RTX 5090)

An independent review (47 A/B runs, no arithmetic error found in the new code) narrows three statements of this page:

- **The default-flag gain needs `-gfnff.hb_update_force_every 1`.** `bench.py` sets it; the parameter default is 10, where the H-bond search runs every tenth step. With the default the gain is 4 % at 20736 atoms (n = 2) and 5 % at 41472 atoms (n = 1), with `1` it is 13 % and 16 %.
- **The 77760-atom times are not reliable.** The difference of two wall times assumes equal set-up time; three identical 5-step runs took 65.7, 64.9 and 85.2 s, against a signal of about 18 s. At 20736 atoms the same configuration varied between 38 and 79 ms with machine load. Treat the 77760 row as a rough size only; `-md.md_diagnostics_timing` would give per-step times from the process itself.
- **The accuracy of the rounding-changing opt-ins is shown for small systems.** Charge deviation against the CPU in MD, matrix-free product (new / former): 2.6e-10 / 1.5e-10 e at urea-water 197 atoms, 2.1e-9 / 4.6e-10 e at 41472 atoms, 2.4e-9 / 4.6e-10 e at 77760 atoms (3 steps). The new product is 5 to 8 times less exact at large N and depends on the atom order (coordinates relative to the first atom of a tile); the energy stays within 1e-13 relative. The matrix-free speed-up was about 20 % on a slightly distorted 20736-atom lattice, not 33 %. No default change above about 7000 atoms is supported by this.

Also open: no ctest covers the six new switches (task `feature/gfnff-cuda-tuned-tests`); `compute-sanitizer initcheck` still reports reads of `thrust::exclusive_scan` outputs (a tool artefact according to a stand-alone reproduction, not shown for every report); the negative control with margin -100 does not change the lists, so the sphere bound rests on the error estimate (re-done in an FP32 emulation: reserve factor 2.5 to 5), not on that control.

## Not done or no gain

- **Fixed point with one addition** (`xe_fix_half`): not tried. `fix_add` is shared by every kernel, so the change would
  touch every kernel's SASS.
- **D4 queue, single reciprocal, FP32 damping**: not tried. D4 runs parallel to the EEQ (streams), and the SoA forces
  alone already did not shorten the step.
- **One-kernel fragment projection**: not tried (`k_frag_sum_warp` about 2.9 ms per step at 41472 atoms).
- **H-bond roots and exponentials once**: not tried; the shared-atomic kernel is no longer on the critical path.
- **Local-inverse neighbour kernel, FP32 blocks, threads**: not tried. The local-inverse build is 0.3-1.6 ms per step
  (rebuilt every few steps) at these sizes on CUDA, against 69 ms on the B70.
- **FP32 EEQ matrix build in FP32 pairs**: not tried. The matrix-free route replaces the matrix build.

## ROCm

Nothing was mirrored, for these reasons:

- The row-list kernels rely on 32-lane warps (`__ballot_sync`, `__reduce_max_sync`).
- ROCm has its own cell-list builds (`dev_cn_cells`, `dev_rep_cells`).
- The other bit-identical items gained at most 1 ms on CUDA.

## SYCL build

The SYCL plugin is built from the same `.cu` files. All new kernels are in `cuda/gfnff_kernels_tuned.cuh`,
`cuda/eeq_kernels_tuned.cuh` and `cuda/gfnff_kernels_tuned.h`, included only under `#ifndef USE_SYCL`.

The SYCL machine must rebuild and run `ctest -L sycl` because of these shared changes:

- `cuda/ff_workspace_gpu.cu`: new code in `#ifndef USE_SYCL` / `#else` regions. Two changes reach SYCL: the CN pair
  `LISTHASH` line, and the `d_cn_d4_ref` initialisation of `9f87c099`.
- `cuda/gfnff_kernels.cu`: an `SH` template argument of `k_hbonds_body`, only in the non-SYCL branch, and the include at
  the end.
- `cuda/eeq_solver_gpu.cu`: the include and the helpers under `#ifndef USE_SYCL`.

None of this was compiled with icpx here.

## Untested

- Only one GPU type (RTX 5090) was used; the lists with a cell are unchanged and still use the former path.
- Multi-GPU paths are unchanged and were not run.
- ROCm and SYCL were not built.
- Human production testing is pending.
