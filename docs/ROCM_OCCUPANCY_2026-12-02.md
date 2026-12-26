# ROCm GFN-FF occupancy and launch bounds, 2026-12-02

Work package P6 of `docs/ROCM_POTENTIAL_REVIEW_2026-11.md` (findings K5, K6, K13, K16 of
`docs/ROCM_POTENTIAL_FINDINGS_2026-11.md`, plus the HB kernels of `docs/ROCM_RESOURCE_REPORT_2026-11.md`).
Status: AI-generated, machine-tested on one AMD Radeon RX 9060 XT (gfx1200); human production testing pending.

Result in one line per item:

| item | change | ISA / bits | kernel time | MD step | result |
|---|---|---|---|---|---|
| K5 gather LDS | wave-shuffle copies of three 64-lane gathers | old kernels ISA-identical; gradient md5 equal | D4 -3 %, repulsion -8 to -12 % | -1 to -4 % at 6200/7320 (4 of 4 series), 1410 not resolved | adopted, default on |
| K6 launch bounds | `__launch_bounds__(64)` on the 64-lane gathers | 3 equivalent instructions, VGPR equal | not measured (same arithmetic) | not measured | not adopted; comment corrected |
| K16 `-O3` | GFN-FF device object | 58 of 160 kernels differ, md5 equal | within 0.5 % | within spread | not adopted |
| K13 `__constant__` | none | non-uniform reads are `global_load` | readers sum < 0.35 ms | | no lever; comment corrected |
| HB waves_per_eu 8 | `k_hbonds<false, 8>` opt-in | old instantiations ISA-identical, md5 equal | -6 to -7 % (6200) | below the spread | not adopted, INACTIVE |

## Set-up

- HEAD `418c1427` (branch `feature/rocm-potential`) plus the changes below; baseline plugin = `release/libcurcuma_rocm.so` of
  HEAD (md5 f5c045d729d3ec9223f223ee98d87900), kept in a scratch directory and selected with `CURCUMA_PLUGIN_DIR`
  (checked with `LD_DEBUG=files`). `release/curcuma` is the same binary throughout (md5 a9165dc830edfb0e0401880e0dff50ec).
- Card, CPU threads, structures and commands as `docs/ROCM_BASELINE_2026-11-30.md`: `-threads 10`, `-gpu rocm -gpu_strict
  true`, `-no_bmt`, fresh directory per run, one GPU process at a time (lock file). Default fixed-point accumulation
  (`rocm_fixed_point` true) in every run.
- Kernel time: `rocprofv3 --kernel-trace --stats -f csv` on `-md S.xyz -method gfnff -MaxTime 40 -dt 1`, total kernel
  duration / 41 force evaluations, variants alternating inside each repetition, n = 5.
- MD step: `-md S.xyz -method gfnff -MaxTime N -dt 1`, ms per step = (t120 - t20) / 100 of process wall times, variants
  alternating inside each repetition, systems peo201x2-water1500.gfnff-min (7320 atoms), urea400-water1000 (6200),
  peo201-chain (1410), one discarded warm-up run per series, n = 5 (one series n = 7).
- Bits: `-sp -dump_gradient` md5 of baseline plugin, new plugin default and new plugin with the switch, on 9 structures:
  urea-water-cluster197, the three MD systems, MOR41 PR24, C2H6, COD, ED01, Bz.
- ISA: `hipcc --cuda-device-only -S` with the flags of the plugin build and `-Rpass-analysis=kernel-resource-usage`
  (`scripts/rocm_resource_report.py`); instruction streams compared per kernel with branch labels normalised.
- A/A check: one profile series by mistake ran the baseline plugin under both labels (n = 5): sum of all kernels
  29.91 against 30.03 ms (7320) and 34.11 against 33.99 ms (6200). Differences of 0.4 % in the kernel sum are noise.

## Device limits

- `hipGetDeviceProperties`: 16 multiprocessors (workgroup processors), 64 KB LDS per multiprocessor and per block,
  wave32, 2048 threads per multiprocessor. `rocminfo`: 32 compute units, 2 SIMDs per CU, 32 waves per CU.
- `hipOccupancyMaxActiveBlocksPerMultiprocessor`, 64-lane workgroups, test kernels with the LDS of the gathers:
  8448 B: 7 blocks (14 waves) per multiprocessor; 6400 B: 10; 2304 B: 28; 1792 B: 32.
- The compiler estimate of the resource report (occupancy 16 for the gathers) assumed the default maximum
  workgroup of 1024 threads. With `__launch_bounds__(64)` it reports what the 64-lane launch gets: 8 waves per SIMD for
  `k_dispersion_halfgather_uv` and `k_dispersion_gather_uv` (VGPR alone: 12 and 16), 10 for `k_repulsion_gather`
  (VGPR: 16). The LDS reservation of the gathers therefore limits their residency by about half.

## K5: wave-shuffle gathers

- `k_repulsion_gather_shfl`, `k_slot_gather_shfl`, `k_dispersion_halfgather_uv_shfl` (`rocm/gfnff_rocm.hip`): the pair loops
  of the originals statement for statement; the reduction `gatherTreeReduce64` keeps the binary tree of the LDS version
  (lane l adds lane l + stride, stride 32 to 1): the step that crosses the two waves goes through a 32-entry LDS buffer per
  value, the in-wave steps through `__shfl_down_sync`. The additions are the same in the same order.
- Default on; `-gfnff.rocm_gather_shfl false` restores the originals (an environment variable until Dec 3, 2026). The other gathers
  (`k_dispersion_gather_uv` without fixed point, `_uv_rows` of the split, `_tab`, `k_coulomb_gather`) are unchanged.
- Resources: LDS per block 8704 -> 1536 B (D4), 6656 -> 1280 B (repulsion), 6144 -> 768 B (slot); VGPR 107, 43, 21
  (slot +3). All 157 kernels of the former file have identical instruction streams after the change.
- Gradient dumps: md5 equal between baseline plugin, new default and `=0` on all 9 structures; run-to-run see below.

Kernel time, ms per evaluation, n = 5, median [min..max]:

| system | kernel | LDS tree | shuffle |
|---|---|---|---|
| 7320 | D4 half gather | 5.515 [5.500..5.559] | 5.346 [5.320..5.366] |
| 7320 | repulsion gather | 1.068 [1.061..1.084] | 0.981 [0.963..0.999] |
| 7320 | slot gather | 0.108 [0.107..0.108] | 0.100 [0.099..0.100] |
| 7320 | all kernels | 30.16 [29.95..30.25] | 30.45 [30.34..30.48] |
| 6200 | D4 half gather | 7.848 [7.815..7.880] | 7.614 [7.574..7.649] |
| 6200 | repulsion gather | 1.753 [1.733..1.758] | 1.534 [1.489..1.568] |
| 6200 | slot gather | 0.393 [0.392..0.398] | 0.413 [0.412..0.413] |
| 6200 | all kernels | 34.07 [33.73..34.18] | 34.06 [33.93..34.31] |

The kernel sum does not fall with the gathers: the gathers run beside the bonded and HB kernels on other streams, and
those got longer (7320: `k_angles` +0.22, `k_bonds` +0.10 ms; 6200: `k_bonds` +0.29, `k_hb_alpha_chainrule` -0.68 ms).
The wall time of the step is the measure.

MD step, ms, median [min..max]:

| system | series | n | LDS tree | shuffle |
|---|---|---|---|---|
| 7320 | A | 5 | 31.27 [30.98..32.53] | 30.14 [29.97..30.65] |
| 7320 | C | 5 | 31.26 [30.81..31.92] | 30.55 [30.11..31.46] |
| 6200 | A | 5 | 31.49 [31.13..31.85] | 30.84 [30.52..31.02] |
| 6200 | C | 5 | 31.33 [30.99..32.17] | 31.04 [30.75..31.32] |
| 1410 | A | 5 | 4.78 [4.73..4.92] | 4.98 [4.84..5.21] |
| 1410 | B | 7 | 4.81 [4.60..5.22] | 4.61 [4.59..4.78] |
| 1410 | C | 5 | 4.78 [4.63..4.87] | 5.04 [4.95..5.13] |

At 7320 and 6200 the shuffle variant is faster in all four series (-3.6, -2.3, -2.1, -0.9 %); the ranges overlap in
series C. At 1410 the sign changes between series (+4, -4, +5 %), the cell is not resolved by these measurements.

## K6: launch bounds

- `__launch_bounds__(T, M)` is `amdgpu_flat_work_group_size(1, T)` plus `amdgpu_waves_per_eu(M)` in HIP (ROCm 7.2.4,
  `amd_hip_runtime.h:157-161`); M is a minimum number of waves per SIMD. `GFNFF_KERNEL_BOUNDS` (512, 2) allows up to
  256 VGPRs. The comment in `rocm/gfnff_kernels_hip.h` claimed CUDA semantics and was corrected.
- `__launch_bounds__(64)` on `k_dispersion_gather_uv`, `k_dispersion_halfgather_uv`, `k_repulsion_gather` (scratch
  copy of the source): VGPR unchanged, the instruction streams differ in three address instructions
  (`v_add_nc_u32` -> `v_or_b32` with the same operands). `k_repulsion_gather` already has `(256)` in its header
  declaration. No runtime lever; not built. The new `_shfl` kernels carry `__launch_bounds__(64)`.

## K16: `-O3`

- GFN-FF device object only, built and linked into a scratch plugin (release build untouched).
- ISA: 58 of 160 kernels have different instruction streams (instruction counts change by at most 1.5 %), VGPR, spill,
  LDS and occupancy are equal except `k_li_blocks_hip` (VGPR 61 -> 63). Gradient md5 equal on all 9 structures.
- Kernel time (n = 5): no kernel changes by more than 0.5 % (7320: D4 5.540 / 5.541, Coulomb tiles 4.687 / 4.686, FP32
  `hemv` 6.469 / 6.502 ms; 6200: `k_hbonds` 2.991 / 2.969 ms); kernel sum 30.16 / 30.27 (7320), 34.20 / 34.28 (6200).
- MD step (n = 5, -O2 / -O3): 7320 30.96 [30.27..32.08] / 30.99 [30.25..31.15], 6200 31.86 [31.28..32.34] / 31.65
  [31.27..32.35], 1410 4.81 [4.57..4.97] / 5.04 [4.87..5.09]. No gain; not adopted.

## K13: `__constant__` tables

- gfx1200 ISA: reads of `d_refcn_const` and `d_refn_const` in `k_gaussian_weights`, of `d_rcov_d3` in the angle,
  dihedral, inversion and ATM kernels and of `d_cov_radii` in the HB/XB kernels are `global_load` (lane-dependent index);
  only wave-uniform reads (`k_generate_cn_pairs_*`, `k_d4_partner_tables`, `k_disp_uv`) are `s_load`. AMD has no
  constant cache for vector loads, so another declaration would not change the instruction kind.
- Time of the readers, ms per evaluation (n = 5): `k_gaussian_weights` 0.017, `k_angles` 0.083 to 0.086,
  `k_dihedrals` 0.107 to 0.111, `k_inversions` 0.018 (7320) / 0.097 (6200). No lever; the comment that promised a
  broadcast was corrected.

## HB kernels: waves per SIMD

- Resources of `k_hbonds<false>` with `amdgpu_waves_per_eu` W: W = 2 (former) 205 VGPR, occupancy 7; W = 8: 192 VGPR,
  4 spilled, 20 B scratch per lane, occupancy 8; W = 10: 144 VGPR, 134 spilled; W = 12: 120 VGPR, 218 spilled.
  `k_hbonds<true>` at W = 8 spills 14. Only W = 8 was built.
- `k_hbonds` got a second template argument `WPE` (default 2); the attributes are written out because the macro form with
  a template argument crashed hipcc 7.2.4. `k_hbonds<false, 2>` and `<true, 2>` have the instruction streams of the former
  `k_hbonds<false>` and `<true>`. `-gfnff.rocm_hb_waves8 true` launches `k_hbonds<false, 8>` without a cell.
- Gradient md5 equal on all 9 structures. Kernel time (n = 5): 6200 2.924 [2.914..2.965] -> 2.748 [2.723..2.798] ms
  (-6.0 %; scratch build: -7.2 %), 7320 0.271 -> 0.257 ms.
- MD step, series C (n = 5): 7320 31.26 -> 30.48 [30.04..31.05], 6200 31.33 -> 31.29 [30.97..31.72], 1410 4.78 -> 5.08
  [4.93..5.22]; together with the shuffle gathers 30.23 [29.92..30.87], 31.22 [30.93..31.49], 4.74 [4.50..5.13]. The
  kernel gain at 6200 (0.18 ms) is below the spread of the step; the 7320 change is larger than the kernel gain there
  (0.014 ms) and therefore not caused by it. Not adopted; the switch stays (INACTIVE).

## Checks of the adopted default (shuffle gathers)

- Bits after the default change: gradient md5 of the baseline plugin, the new default and `-gfnff.rocm_gather_shfl false`
  equal on all 9 structures. Because the dumps are identical, max |dE| and max |dG| against the former path are 0 and
  the deviation from the CPU is that of the former path (`docs/ROCM_D4_HALF_2026-11-30.md`, section 2).
- Run-to-run, new default: 3 of 3 dumps identical on 7320, 1410 and 6200 atoms.
- FD gate: urea3-water8 (48 atoms), atoms 0, 9, 19, 29, 39 x 3 coordinates, h = 0.005 Angstrom: max |g - FD|
  1.504e-04 Eh/Angstrom, 3.24e-05 without atom 29 (the non-smooth spot of `docs/ROCM_COULOMB_FAST_2026-11-30.md`),
  same for default and `=0`; the analytic gradient dumps are identical.
- CPU script tests (numpy): `check_charge_groups`, `check_cn_zero_guard` (174 runs), `check_gfnff_xb_gradient_fd`
  (508 runs), `check_gfnff_order_invariance` pass.
- `ctest -R "rocm|gfnff|eeq" -j1`, new default: 231 of 236 pass (CUDA-only tests skipped); the 5 failures are the four
  numpy scripts above and `gfnff_rocm_charge_groups`, all with `No module named 'numpy'` in the ctest Python.
  `gfnff_rocm_split_one_device` passes (the gathers keep their sums bitwise).

## Not tested

- CUDA: untouched (all changes are in `rocm/gfnff_rocm.hip` and `rocm/gfnff_kernels_hip.h`, which CUDA does not compile).
- Wave64 targets (CDNA): `gatherTreeReduce64` has a wave64 branch that was never compiled for or run on such a card.
- Without fixed point (`-gfnff.rocm_fixed_point false`) the repulsion and slot gathers use the shuffle copies too;
  that path was not compared (floating-point atomics elsewhere make it run-to-run variable).
- Periodic cells: the shuffle repulsion gather applies the minimum image like the original; not run with a cell.
- One card only; the 1410-atom effect is unresolved.
