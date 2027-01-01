# GFN-FF on Intel GPUs (`-gpu sycl`)

🤖 AI-generated, ⚙️ machine-tested on one machine (2x Intel Arc Pro B70, Ryzen 9 9950X3D, Linux 6.18 `xe`, compute-runtime
26.44, oneAPI 2026.2), Dec 23, 2026. Human production testing is pending.

## Build and use

```bash
cmake -DUSE_SYCL=ON .. && make -j4          # icpx and oneMKL SYCL from /opt/intel/oneapi or -DONEAPI_ROOT=...
./curcuma -md x.xyz -method gfnff -gpu sycl
./curcuma -md x.xyz -method gfnff -gpu sycl -gfnff.gpu_split_devices 0,1   # two GPUs
```

The plugin is `libcurcuma_sycl.so`, loaded at run time like the CUDA and ROCm ones; the rest of curcuma keeps its compiler.
`-DSYCL_GPU_TARGETS` lists the devices compiled ahead of time (default `intel_gpu_bmg_g31,spir64`). Any other Intel GPU uses
the `spir64` form, which the driver compiles in every run (about 6 s). The GPU needs FP64, 64-bit atomics and sub-group size 32.

## Structure

Most kernels have no third copy. `scripts/cuda2sycl.py` rewrites the launch and storage syntax of
`ff_methods/cuda/*.cu` at build time; `src/core/energy_calculators/sycl/` supplies the CUDA names on SYCL and oneMKL.

| File | Content |
|---|---|
| `syclrt.h`, `syclrt.cpp` | runtime API, device helpers, kernel launch, copies between GPUs |
| `syclrt_mkl.*`, `syclrt_algo.h`, `compat/` | cuBLAS, cuSOLVER, cuFFT, thrust and cub subset |
| `gfnff_sycl.cpp`, `gfnff_sycl_method.*`, `gpu_plugin_entry_sycl.cpp` | device unit, wrapper traits, C entry points |

Five hot kernels have their own version for Intel GPUs in `sycl/gfnff_kernels_sycl.cu` (list `SYCL_KERNELS` in the script):
`k_coulomb_tiles`, `k_dispersion_compact_rows`, `k_repulsion`, `k_eeq_build_matrix_f32_tiles`, `k_eeq_matvec_f32_tiles`. Same
arguments, formulas, cutoffs and FP64 arithmetic; a change of a formula in the CUDA version must be repeated there.
A change of any other CUDA kernel changes SYCL as well. Constructs the rewriter does not know fail at compile time.

- `-fp-model=precise` is required: the icpx default is fast-math and removes the NaN checks.
- Every GPU has its own context. The two B70 have no peer access, and a shared context failed or hung; copies between GPUs
  go through pinned host memory.
- The EEQ matrix of the projected PCG is stored as packed lower triangle (4 N^2 bytes in FP64, 2 N^2 in FP32).
  On CUDA since Jan 1, 2027 (FP64, one device; not with the column split). One RTX A4500, NVE MD, 50 steps, 8 threads,
  n = 3, dense -> packed: 2910 atoms 1.81 -> 1.77 s, 463 -> 433 MiB; 7320 atoms 4.6 -> 4.3 s, 885 -> 693 MiB;
  21960 atoms 25.9 -> 22.6 s, 4419 -> 2629 MiB (peak of `nvidia-smi`). Energy, charges and gradient norm of every step
  equal to <= 2e-12. The shared `.cu` files compile with nvcc (`5966e835`); CUDA GFN-FF tests on that state and on the
  packed matrix: only `gfnff_gpu_tuned_ab_small`/`_large` fail, which failed before. Not measured: other cards.
- `-gfnff.cuda_eeq_fp32 auto|true|false`: `auto` = FP32 on SYCL, FP64 on CUDA. The residual is checked with an FP64 product.
- `-gfnff.dev_li_threads` (blocks in FP64; the FP32 blocks choose the group size by local memory, see "Local inverse"): threads per atom block of the local-inverse build, GPU-specific (256 on SYCL, 128 on CUDA, ROCm has
  its own constant). Changes the time only. Arc Pro B70, 7320 atoms: 64: 11.3 ms, 128: 7.4, 192: 6.2, 256: 5.9, 384: 5.6,
  512: 6.0, 1024: 8.7 ms per build; same order at 309 and 1410 atoms. Other Intel GPUs not measured.
  One FP64 product takes 423 instead of 827 microseconds at 7320 atoms, because oneMKL `symv` reads the full matrix.

## Measured

Wall time per MD step from the difference of a 600- and a 100-step run (7320 atoms, 16 CPU threads, n = 2 each, range below
0.5 ms), so list rebuilds and the integrator are included:

| Matrix | before the tuning | after |
|---|---|---|
| FP64 (`cuda_eeq_fp32 false`) | 24.0-24.3 ms | 14.0 ms |
| FP32, residual checked in FP64 (default) | 22.2-22.3 ms | 7.8-7.9 ms (n = 3) |

"Before" already contains the first tuned pair kernels. The CPU needs 145 ms. README numbers for this system: RTX 5090 9.9 ms,
RTX 5080 16.4 ms, Radeon 25.0 ms, RTX A4500 39.1 ms, commit `d35145bf` on
other machines; CUDA uses the FP64 matrix by default, so the 5090 number has to be compared with the FP64 row as well.

Kernel times per step (each launch waited for, FP64), first version against tuned:

| Kernel | before | after | change |
|---|---|---|---|
| Coulomb tiles | 4.7 ms | 1.1 ms | far pairs in FP32 pairs, near pairs evaluated together, constants kept in registers, far forces summed per sub-group without atomics |
| D4 dispersion | 4.5 ms | 1.4 ms | forces on j in separate x, y, z arrays, pairs within the cutoff collected into full groups of 32, fewer FP64 operations, reordered tables |
| Repulsion | 2.3 ms | 0.34 ms | gradient of atom i added once per sub-group, forces on j in separate arrays |
| Repulsion list | 1.8 ms | below 0.2 ms | row by row, as with a cell |
| EEQ matrix | 1.7 ms | FP32: none from 3200 atoms on, 0.44 ms below | near elements evaluated together, FP32 pairs |
| EEQ products | 7.1 ms | 7.0 ms (FP32: 1.6) | FP64: limited by the memory bandwidth, about 540 GB/s; FP32: elements formed in the kernel |

Traps found on the way: a default-constructed `sycl::context` costs 2 ms (it was in `cudaFree`, about 30 ms per hydrogen-bond
list), `device_global` constants are read again in every loop pass, FP64 to int64 conversion and FP64 `sqrt` are slow on Xe2.
The large register file (256 GRF) did not help.

Dispersion, steps tried on the list kernel (7320 atoms, about 9.4 million list pairs): one reciprocal instead of two and the
energy rounded once per thread 2.78 -> 2.65 ms; fixed-point rounding with one addition (`v + 1.5`, exact at the scale 2^52)
2.54; W and dgw reordered 2.49; queue of the pairs within 50 Bohr (the list reaches 60) 2.29. Slower and dropped: 128 x 128 atom
tiles (4.7 ms, with a pair mask 6.3) and data packed in blocks of four doubles (2.85). 64 to 256 threads per group are equal,
512 and 1024 slower.

Large systems on one and two cards (`gpu_split_devices 0,1`: Coulomb tiles and EEQ products in equal parts,
D4 on the second card, blocks of the local inverse in equal parts; hydrogen bonds, repulsion and lists stay on the first). Water
boxes, no cell, time per MD step from two run lengths (1000 steps apart at 7320 atoms, 185 to 193 at 20736 and 41472, 40 at 77760);
the same printed energies on one and two cards, except at 7320 atoms: there they differ in the last digit from step 801 on and by
up to 7e-5 Eh after 1100 steps (a repeat on one card is identical).

| Atoms | one B70 | two B70 | n | host memory |
|---|---|---|---|---|
| 7320 (polymer in water) | 6.9 ms | 7.1 ms | 1 / 1 | 0.7 GB |
| 20736 | 36 ms | 23-24 ms | 2 | 4.5 GB |
| 41472 | 106 ms | 66 ms | 1 | 12 GB |
| 77760 | 0.25 s | 0.16 s | 1 | 33 GB |

At 7320 atoms the second card neither helps nor costs, at 20736 it already saves 30 %. At 77760 atoms the
host memory is the next limit on this machine (59 GB). Never run two of this size at once: on Dec 23 that exhausted it. First
version of the port: 1.83 s and 1.15 s at 77760 atoms.

D4 on the second card (`launchDispersionHelpersEarly`, `-gfnff.dev_disp_share` 0 to 1, default 1; `-gfnff.dev_disp_split 0` = first
card only): the compact list is copied when it is rebuilt, per step only coordinates and coordination numbers; weights and tables
are formed there. Forces are bitwise those of one card (single points, 7320 and 20736 atoms). It has to start before the first card
gets repulsion and hydrogen bonds, otherwise its input copies wait 13 ms for them: 41472 atoms 105 ms without, 97 with
equal parts started late, 91 started early (0.75, 0.9 and 1 equal; 1 best at 20736). The first card keeps its copy of the list, so no memory is saved.

Local inverse (`k_li_blocks_f32_sycl`, `liBuildF32`): build at 41472 atoms 78 -> 27 ms on one card and 18 to 22 on two, at 7320 atoms
7.0 -> 3.3 ms; same number of CG iterations in every step and the same energies (20 steps, 7320, 20736 and 41472 atoms).

- Blocks in FP32, one sub-group per atom without a work-group barrier: 78 -> 69 ms. G is only a preconditioner, the solution is
  checked with the FP64 product. If a pivot is not positive in FP32, the blocks are built in FP64 from then on.
- Neighbours from an own kernel (`k_li_neighbours_sycl`: spheres first, see "List rebuild at large N"; the FP64 test decides) instead of all
  atoms per block: 69 -> 29 ms, and the count 5.2 -> 0.5 ms.
- Classes of block size in steps of 8 atoms, group size with the least local memory per block: 29 -> 27 ms.
- Two cards: atoms split by the sum of n^2; the second card searches its neighbours itself. It is still busy with D4 when the
  blocks arrive (22 ms, 18 without D4 there). If it fails, for example without memory, the first card builds everything.

`-gfnff.dev_li_fp32 0` = FP64 blocks, `-gfnff.dev_li_split 0` = first card only. Both fallbacks were exercised with injected
faults (20736 atoms, same energies). Only used with the FP32 product without a stored matrix or with the tile split; otherwise the
kernels of the CUDA port run.

List rebuild at large N (no cell): every pair list first tests spheres around 32 consecutive atoms (`k_spheres_sycl`, `xe_near`) in
FP32 with a margin, then only the atoms of near blocks with the former FP64 test. Same lists in the same order. The gain needs
atoms that are close in the file to be close in space, as in the polymers and water boxes measured; otherwise no block is left out.

| List, 41472 atoms, one card | before | now, per rebuild |
|---|---|---|
| Repulsion, count and write | 10.1 + 12.7 ms | 1.1 + 2.5 ms |
| CN pairs, count and write | 10.4 + 12.2 ms | 1.0 + 1.1 ms |
| D4 pairs, count and write (also one sub-group per row, `k_disp_rows_sycl`) | 12.3 + 22.3 ms | 9.9 ms together |
| Donor-acceptor pairs | 3.9 ms | 0.28 ms |
| Hydrogens near donors and acceptors, per pass | 3.9 ms | 0.33 ms |

MD step at 41472 atoms 124 -> 115 ms on one card and 78 -> 72 on two; unchanged at 7320 atoms. The lists are still built on the
first card only, a split would now save about 2 ms per rebuild for the repulsion. Checked against the state before: checksums of
the hydrogen-bond, repulsion and D4 lists, number of CN pairs and the final MD state file identical for ten systems without a cell
(up to 41472 atoms, one of them 50000 A away from the origin) and one with a cell, cell lists on and off.

Hydrogen-bond list, 4.1 million entries at 41472 atoms: sort 26 -> 5 ms (`sort_pairs`: one sub-group per chunk, equal digits found by
masks, instead of one work item per chunk; 4.1 million pairs alone 37 -> 3.5 ms), filling the columns 11 -> 1.3 ms (arrays with
1/16 reserve; before, every rebuild allocated 20 new ones). Same lists and final MD state. Left per rebuild: detection 8.6 ms.

(H, B) list of the hydrogen-bond coordination number: built on the device from the triples (`k_hb_alpha_select_sycl`, 1.3 ms instead
of about 17 ms for download and host rebuild). It holds only pairs that can contribute until the CN pair list is rebuilt: beyond
x = 7 in erfc(x) and exp(-x^2) both terms round to zero in the fixed-point sums. Same final MD state as with all pairs on ten
systems (up to 20736 atoms), same MD energies up to 77760 atoms. Not used with a periodic cell; `-gfnff.dev_hb_alpha_device 0` = host.

Why the hydrogen bonds stay on the first card: the timeline at 41472 atoms shows the first card waiting about 5 ms for D4 on the
second before the EEQ solve. Moving more work there would lengthen the step. A small part of D4 on the first card
(`dev_disp_share` 0.8 to 0.92) changed the step by no more than the scatter (1 to 2 ms, n = 1-2).
Highest queue priority for the EEQ tiles of the second card (a gain of 2 ms on two A4500): no gain on two B70, 20577 atoms 21.4 / 22.8
ms without and 22.5 / 22.9 ms with it, 41472 atoms 67.7 and 67.8 ms; not adopted (Dec 26, 2026).

Tried and removed (Dec 24, 2026): launching the next EEQ direction and product while the residual norm travels to the host. Same
charges, 25 of 15672 products launched in vain, but slower: 7.3-7.5 instead of 6.9-7.1 ms at 7320 atoms, 39.3 instead of 36.0 at
20736 (polling pinned memory; waiting for an event 9.3-9.9 at 7320). Cause not found.

What limits now at 41472 atoms (kernel times, one card, per step): Coulomb 31, EEQ products 24 + 9, D4 18, hydrogen bonds 8,
repulsion 6 ms.

Traps of the split: (1) submitting a copy between two cards blocks the caller while the helper's kernels run (SYCL host
task in the queue), so the first card must be started before the copies back, otherwise the cards take turns; (2) copies *from* the first card run on its only
compute engine, so the inputs of the helper must have been copied before its own kernel starts; (3) a list of helper devices alone switched
the compact D4 list off (7.7 -> 19.8 ms at 7320 atoms). Equal tile counts are balanced within 10 %.

Hydrogen bonds at 41472 atoms (4.1 million list entries, one card; step 152 -> 132 ms, unchanged at 7320 atoms with 54000 entries):
`k_hbonds` 23.1 -> 8.0 ms, detection 15.7 -> 3.1 ms per step (12 steps, more rebuilds than in a long run). (1) The list is sorted by A, H, B, so the
lanes of a sub-group add to the same atoms: equal atoms are summed in the sub-group first (`add_grad_shared`, 23.1 -> 13.0).
(2) Own kernel for cases 1 and 2, every root and exponential once, `expo / (s - r_AB)` written as `k / r_AB` (13.0 -> 8.0); cases 3 and
4 run the shared code. (3) The list of hydrogens near each atom, so far only for a cell, also without one (`k_hb_hnb_sycl`), one sub-group per
atom. Slower: collecting the entries with expo <= 15 first (14.8 against 13.0), practically all entries of water pass that test.
With a cell only (1) and the faster list apply. Checked: 119 structures and MD of seven systems equal to the CPU, FD <= 1.8e-6 on two; the
urea-water cluster shows 1.1e-4, the same on the CPU and before the change, growing with a smaller displacement.

Small EEQ kernels (kernel sum 13.99 -> 13.05 ms per step): fragment projection in one launch 0.85 -> 0.25 ms, reduction of the tile
sums 0.37 -> 0.16, sparse product 0.23 -> 0.20, FP64 check product 1.04 -> 0.94 (near pairs evaluated together). No effect or
slower, dropped: own dot product instead of oneMKL (below 0.02 ms per step), check product with four rows per lane (1.16 ms), range
test of `rsqrt` in FP32. The CG spends 5.9 ms per solve, 5.8 of it in kernels: launches and host waits are not the limit.

List rebuild (all-pairs kernels without a cell, about every tenth step; kernel sum 13.08 -> 12.52 ms per step). One row i per
sub-group, 32 partners at a time, one atomic per batch with hits:

| Part | before | after, per call |
|---|---|---|
| CN pairs, count and write | 2.2 + 2.2 ms | 0.36 + 0.42 ms |
| Donor-acceptor pairs | 1.35 ms | 0.21 ms |
| Repulsion pairs, count and write | 0.50 + 1.25 ms | 0.34 + 0.56 ms |
| Sort of the hydrogen-bond triples (55000) | 2.05 ms | 0.38 ms |
| Columns of the hydrogen-bond list (two scans) | 0.36 ms | 0.11 ms |

The sort and the scan used fixed runs of 256 and 1024 values per work item, so a short array kept few items busy; the run length
now follows the array length. Checked against the state before: checksums of the hydrogen-bond, repulsion and D4 lists, number of
CN pairs and the final MD state file identical for eight cases (up to 7320 atoms, 25 to 40 steps, two of them with a cell and the
cell lists switched off). Trap: `ri + r * s` in one expression becomes a fused multiply-add and changed the last bits of the CN.

EEQ matrix (FP32 storage 0.89 -> 0.44 ms per build at 7320 atoms; kernel sum 12.52 -> 11.90 ms per step). The kernel is limited
by FP64 arithmetic (distance 0.25 ms, root 0.19 ms, measured by doubling each part). Coordinates, differences, r^2 and the
residual of 1/r are now FP32 pairs (`XePair`, about 46 bits). Of 26.8 million pairs of the 7320-atom system one element differs
from the rounded FP64 value, by one ulp (peo201-chain: 7 of 993345). `rsqrt` without its range test (`xe_rsqrt`, same bits) in
the FP64 matrix, the Coulomb tiles (1.61 -> 1.52 ms) and the FP64 check product (0.94 -> 0.86 ms). Final MD state against the
state before: FP64 matrix bitwise equal (four systems), FP32 matrix equal in the six stored decimals of geometry and gradient,
mean energy within 1.1e-13 Eh. No gain: erfc in FP32 for the near elements (0.01 ms). Block writes
of 32 rows (`group_store`): no gain, 0.50 against 0.44 ms per build, and equal speed in an isolated test. Trap: with a `float`
and the property `alignment<16>` `group_store` of oneAPI 2026.2 stores wrong values (1.0f arrives as 0x00000001), so the CG got a
wrong matrix and the MD did not get past its start; passed as `unsigned int` with the same bits the values are right.

Coulomb far pairs without a cell in FP32 pairs (1.52 -> 1.08 ms per step at 7320 atoms; kernel sum 11.91 -> 11.47): charges,
1/r, forces and the sums over a tile are pairs, only the tile sums are FP64. Near pairs (erf < 1) and cells stay in FP64. Checked:
119 structures `-sp` against the CPU, same energy in the 8 printed decimals, gradient within 1.63e-13 Eh/A as before; MD of six
systems equal to the CPU in the printed energies; mean MD energy within 1.1e-12 Eh of the FP64 version; with a cell bitwise
equal to it. Cost by doubling each part: distance 0.23 ms, sums on i 0.24, sums on j 0.26, near pairs 0.04. Slower, dropped:
j atoms rotated through registers instead of local memory (2.71 ms).

D4 and repulsion, forces on the atoms j (kernel sum 11.47 -> 10.45 ms per step). Doubling each part of the D4 kernel showed that
the three force atomics limited it (+2.2 ms; damping, C6 sums and the dE/dCN atomic +0.14 to +0.18 each), not FP64 arithmetic as
assumed before. The lanes of a sub-group update neighbouring atoms, and with x, y, z interleaved their targets are spread over
three times as many cache lines. The forces now go to three separate arrays and are added to the gradient by a small kernel;
integer sums, so the gradient has the same bits. D4 2.29 -> 1.54 ms, non-bonded repulsion 0.51 -> 0.34. D4 damping in FP32 pairs
and range test in FP32: 1.54 -> 1.42. No gain: row of C6 references in local memory, parallel table reads. Checked: 119
structures `-sp` against the CPU (energy equal as printed, gradient within 1.63e-13 Eh/A), MD of six systems equal to the CPU in
the printed energies; 7320 atoms in a cell: single-point gradient within 8.4e-16 Eh/A of the version before, mean energy of 25
MD steps within 2.5e-11 Eh (without a cell 6e-13).

FP64 check product: far pairs in FP32 pairs, 0.86 -> 0.34 ms per step (kernel sum 10.45 -> 9.94). The product itself, tested
outside the program against `long double` for random charges, far pairs only: largest error 3e-14 (1410 atoms, tile origin);
FP64 2e-15. The same test showed a defect of the FP32 pairs in the matrix and Coulomb kernels as committed on Dec 23
(9e128456 to a89f969a): the split kept 48 bits of the absolute coordinate, so digits were lost far from the origin
(jl22-bgal and peo201-chain moved by 50000 A along each axis: up to 2e-7 Eh and 1.1e-8 Eh/A against the CPU). Coordinates are now taken
relative to an atom of the tile before the split: 0 and 8.2e-14 at the same place, no cost. Test: `gfnff_sycl_shifted`.

FP32 product of the CG without a stored matrix (`k_eeq_matvec_free_tiles_f32_sycl`, kernel sum 9.92 -> 7.16 ms per step): one
product 227 -> 94 microseconds, same number of CG steps, no matrix build. Forming an element (three differences, `rsqrt`) costs
less than reading it once the matrix no longer fits the cache. Decisive: the sums of the up to 16 terms of a lane run in FP32
and only the partial sums in FP64 (277 microseconds with every term in FP64). erf = 1 in FP32 from x = 4 on, so fewer near pairs.
Default from 3200 atoms on; MD step, stored against not stored: 3.32 / 3.44 ms at 2910 atoms, 3.60 / 3.58 at 3270, 4.45 / 4.04
at 3720, 6.62 / 5.45 at 4920 (n = 3), 202 / 152 at 41472 (stored n = 1, 3.4 GB less by calculation). `-gfnff.dev_eeq_gpu_free 0` always
stores the matrix, `1` never; `-gfnff.dev_eeq_f32_acc 0` restores FP64 sums. One molecule split over two cards uses
it as well. No gain: 64-bit local atomics replaced by two 32-bit ones. Checked: MD of seven systems equal to the CPU in
the printed energies, also 50000 A from the origin, three identical runs, 2 ps NVE with the same drift as the stored matrix
(-2e-3 Eh/ps, start not equilibrated). Tests: `gfnff_sycl_md`, `gfnff_sycl_split`.

## Candidates for CUDA and ROCm

What made the SYCL kernels faster and is not specific to Intel GPUs. The B70 gains are from one Arc Pro B70 at 7320 atoms;
column "CUDA" is the state of Dec 24, 2026 on one RTX 5090, wall time per MD step at 41472 atoms
([GFNFF_CUDA_SYCL_TECHNIQUES_2026-12.md](GFNFF_CUDA_SYCL_TECHNIQUES_2026-12.md)). ROCm (Dec 24, 2026): ported and measured, [GFNFF_ROCM_SYCL_TECHNIQUES_2026-12.md](GFNFF_ROCM_SYCL_TECHNIQUES_2026-12.md). FP64 savings may count more on GeForce and Radeon cards with little FP64
throughput. The code is in `sycl/gfnff_kernels_sycl.cu`, in CUDA syntax. "Same bits" = energies and forces do not change.

| Technique | B70 | Same bits | Where on CUDA / ROCm | CUDA |
|---|---|---|---|---|
| Fixed point at the scale 2^52 with one addition (`xe_fix_half`: bits of `v + 1.5`, for abs(v) < 0.5) instead of scaling and `llrint` | D4 -0.1 ms | yes, 2e8 values checked | `fix_incr`, `fix_add_u64`, `add_grad`; every pair kernel of both backends | not tried (`fix_add` is in every kernel) |
| D4: queue of the pairs within 50 Bohr before the evaluation, the list reaches 60 | D4 -0.2 ms | forces yes, energy to rounding | `k_dispersion_compact_rows`; ROCm half-gather kernels | done Dec 24/25 on 4x A4500, `dev_cuda_d4_xe 1` (opt-in) |
| D4: one reciprocal for both damping terms, C6 from the row of W that dC6/dCN reads, energy rounded once per thread | D4 -0.3 ms | no, rounding | the same kernels | done, `dev_cuda_d4_xe 4` (opt-in) |
| Coulomb tiles: far forces on j summed per warp in its own column, no atomic per pair | 2.6 -> 1.6 ms | no, rounding | `k_coulomb_tiles`; compare `k_coulomb_tiles_fast_hip` first | done, part of `dev_cuda_coulomb_xe 1` (opt-in): 227.8 -> 189.8 ms |
| Coulomb tiles: near pairs (erf, exp) marked and evaluated together | part of 4.7 -> 2.6 ms | no, rounding | the same kernels | done, part of `dev_cuda_coulomb_xe 1` |
| Repulsion: gradient of atom i added once per warp | 2.3 -> 0.5 ms with other changes | yes | `k_repulsion` | done, with `dev_cuda_soa_forces` (default): no gain of its own measured |
| CG: fragment projection in one kernel instead of memset, sum, factor, scatter; large fragments summed by the whole block | 0.85 -> 0.25 ms | no, rounding | `ppcgProjectResidual`, `ppcgProjectResidualHip` | not tried |
| CG: several loads in flight in `k_eeq_free_reduce` and `k_li_csr_spmv` | together about -0.2 ms | yes | the same kernels; ROCm `k_li_csr_spmv_hip` | done, `dev_cuda_eeq_loads` (default): 229.0 -> 227.8 ms |
| EEQ matrix in FP32 storage: distance and 1/r in FP32 pairs (`xe_diff`, `xe_norm2`, `xe_rsqrt_pair`) instead of FP64 | 0.60 -> 0.44 ms per build | 1 of 26.8 million elements differs by one ulp | `k_eeq_build_matrix_f32_tiles`, `_f32`. Candidate also for GeForce (FP64 at 1/64 of FP32). No fast-math flags allowed; subtract a tile origin in FP64 before the split | not tried |
| FP64 check product of the CG in FP32 pairs | 0.86 -> 0.34 ms | no, about 3e-14 per element of y | `k_eeq_matvec_free_tiles` | done on A4500, `dev_cuda_eeq_check_xe 1` (opt-in) |
| FP32 product of the CG without a stored matrix, sums of a lane in FP32 | 227 -> 94 microseconds per product, no matrix build | no, FP32 matrix is an approximation checked in FP64 | exists on CUDA with opt-in switches: `-gfnff.cuda_eeq_fp32 true -gfnff.dev_eeq_gpu_free 1 -gfnff.dev_eeq_f32_acc 1`; **measure first** | measured: 276.0 ms against 273.8 ms with the matrix (no gain); with `dev_cuda_eeq_free_rel` 229.6 -> 164.7 ms |
| Coulomb far pairs in FP32 pairs (`xe_mul`, `xe_add`), tile sums in FP64 | 1.52 -> 1.08 ms | no, about 1e-12 Eh at 7320 atoms | `k_coulomb_tiles`, `k_coulomb_tiles_fast_hip` | done, `dev_cuda_coulomb_xe 1` (opt-in) |
| Forces on j in three separate arrays, added to the gradient at the end, instead of atomics on x, y, z interleaved | D4 2.29 -> 1.54 ms, repulsion 0.51 -> 0.34 | yes | every pair kernel with `add_grad(grad, j, ..)`: `k_dispersion_compact_rows`, `k_repulsion`; **try first**, measure per card | done, `dev_cuda_soa_forces` (default): 228.8 -> 227.8 ms |
| D4 damping terms in FP32 pairs, range test in FP32 | 1.54 -> 1.42 ms | no, rounding | `k_dispersion_compact_rows` | done, `dev_cuda_d4_xe 2` (opt-in); [numbers](GFNFF_CUDA_MULTIGPU_TILES_2026-12.md) |
| All-pairs list kernels: one row per warp instead of one pair per thread (no FP64 root and 64-bit loop to find i, j), one atomic per 32 pairs | CN lists 4.4 -> 0.8 ms, donor-acceptor pairs 1.35 -> 0.2 ms per rebuild | yes | `k_generate_cn_pairs_count`, `_write`, `k_hb_ab_pairs`, without a cell | done, `dev_cuda_row_lists` (default, with the spheres): 274.6 -> 227.8 ms |
| Repulsion list: bond keys of row i looked up once, then a few comparisons instead of a binary search per pair | 1.14 -> 0.90 ms per rebuild | yes | `k_rep_rows_count`, `k_rep_rows_build` | done, `dev_cuda_row_lists` bit 4 |
| Hydrogen bonds: forces of equal atoms summed in the warp before the atomic (`add_grad_shared`) | 23.1 -> 13.0 ms at 41472 atoms | yes | `k_hbonds`; **try first** | done, `dev_cuda_hb_shared` (default): kernel 22.7 -> 19.5 ms, wall 228.5 -> 227.8 ms |
| Hydrogen bonds: roots, exponentials and reciprocals once for energy and gradient | 13.0 -> 8.0 ms at 41472 atoms | no, rounding | `k_hbonds`, cases 1 and 2 | done, `dev_cuda_hb_xe 1` (opt-in, Dec 25): kernel 36.9 -> 15.0 ms on an A4500 |
| Hydrogen-bond detection without a cell: list of hydrogens near each atom instead of all of them per pair | 15.7 -> 3.1 ms at 41472 atoms | yes | `k_hb_hnb` needs the distance test without a cell, then `k_hb_detect_pbc` | done, `dev_cuda_row_lists` bit 16 |
| Pair lists without a cell: spheres around 32 consecutive atoms before the pair test (`xe_near`) | repulsion 23 -> 3.5, CN 23 -> 2.1 ms per rebuild at 41472 atoms | yes | `k_rep_rows_*` (used there only with a cell), `k_generate_cn_pairs_*`, `k_disp_rows_*`, `k_hb_ab_pairs`; **try first** at large N | done, `dev_cuda_row_lists` |
| Local inverse: neighbour list from an own kernel with spheres around 32 atoms, not a search over all atoms per block | 69 -> 29 ms per build at 41472 atoms | yes (same list) | `k_li_count` writes the list, `k_li_blocks` reads it; **try first** at large N | not tried (build 0.3-1.6 ms per step on CUDA) |
| Local inverse: blocks in FP32, one warp per atom | 78 -> 69 ms at 41472 atoms | no, preconditioner only | `k_li_blocks`; gain depends on the FP64 rate | done on A4500 (default in the FP32 no-matrix path): build 96 -> 21 ms at 41472 atoms, with the split |
| Local inverse: threads per block | 7.4 -> 5.9 ms per build | yes | CUDA: measure with `-gfnff.dev_li_threads`; ROCm: `LI_THREADS_HIP` | not tried |

Order of work (SYCL): first the entries with the same bits, each measured on the target card (the best variant differs between GPUs:
atom tiles for D4 were slower here, but the B70 result says nothing about other cards).

## Tested

- Energy and gradient against the CPU, `-sp`: 118 structures of `test_cases/structures` (metals included), energies equal to
  the 8 printed decimals, gradient within 1.7e-13 Eh/A. Two more (`polymerbuild-fragment-2xx`, `cg-spheres2`) fail on the CPU too.
- MD of the 7320-atom system, 30 steps: energies equal to the CPU to the 6 printed decimals (FP64 and FP32 matrix), two runs
  give the same output.
- `-opt` (lbfgs): caffeine, pep20, jl22-bgal, fi-pyridine equal to 6 decimals, macrocycle-bgal within 1e-6 Eh. The symmetric
  water8 cluster takes another path than on the CPU and did not converge in 500 steps; the energy at the same geometry is equal,
  and with other settings the CPU does not converge either.
- Cell lists against all-pairs searches, 17496 atoms (`check_gfnff_gpu_cell_lists.py`), Ewald and PME: difference 0.
- `-sp` takes its charges from the CPU set-up. The device EEQ solver is covered by the MD comparison: 5 to 20 steps, energies
  equal to the 6 printed decimals for `cholesky`, `ppcg`, `pcg`, `lu`, FP32 matrix, two GPUs, Ewald and PME.
- Finite differences of the assembled energy (6 structures, 12 components each, 0.005 A): within 1.8e-6 Eh/A.
- ctest: `ctest -L sycl`.

## Not tested

Other Intel GPUs, Windows, more than two GPUs, long MD (energy drift), NPT and the device virial,
CUDA and ROCm after the changes of shared files.
The tile split and the D4 split run on CUDA since Dec 24, 2026 ([GFNFF_CUDA_MULTIGPU_TILES_2026-12.md](GFNFF_CUDA_MULTIGPU_TILES_2026-12.md)); that change touched the shared `.cu` files and was not compiled with icpx.

## Not implemented

- gfn1 and gfn2 are described in [SQM_SYCL.md](SQM_SYCL.md), the native QM methods in [QM_SYCL.md](QM_SYCL.md).
- `solve_method sytrf` and `ldlt` (oneMKL has no `sytrs` on the device).
- Implicit solvent: CPU fallback, as on CUDA. The segmented sort runs on the host.
- The split of one molecule is off unless `gpu_split_devices` is set. With `cuda_eeq_fp32 false` it uses the FP64 column blocks
  of CUDA, which made two B70 slower than one (93 against 36 ms at 7320 atoms) and saved no memory.


## Known problem: several processes on one card

With 4 to 9 processes at a time some hung at their first copy, and the kernel log showed `VM job timed out` and resets of
the copy engine (`bcs`). The plugin sets `UR_L0_V2_FORCE_DISABLE_COPY_OFFLOAD=1` (a value set by the user wins): 48 of 48 parallel
runs then finished, but one later parallel series hung again with kernel resets. Run one process per card.
