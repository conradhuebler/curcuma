# RWP-Q Q61: CUDA plugin rebuilt for ABI 57 on the devel/methods merge M7 (SYCL techniques), CPU vs CUDA parity (2026-12-25)

AI-generated, machine-tested only; human review pending. Repetition of [Q60](REV_GFNFF_Q60_CUDA_ABI56_2026-12-24.md) on HEAD 2c4da429
(merge of devel/methods 12f09780, see [M7](REV_GFNFF_M7_MERGE_DEVEL_SYCL_2026-12-25.md)). No `src/` change, no commit. One machine
(RTX 5080, sm_120), so every number is n = 1 machine. Energies Eh, gradients Eh/A. Pre-registration (before the build):
`test_cases/revgfnff_q61/PREREG.md`; scripts (`q61_parity.py`, `q61_farfield.py` sed copies of the q60 ones, new `q61_big.py`) and JSONs in the same directory.

## Answer

- Build: `release_m_cuda`, `cmake .` (exit 0), `make -j24` all targets, exit 0, 713 s wall, 0 `error:` lines; the merged CUDA sources
  (row-list builders, SoA force kernels, rev kernels, `gfnff_gpu_method_impl.h`) compile. `libcurcuma_cuda.so` returns 0x39 = 57 from
  `curcuma_cuda_abi_version` (disassembly). Old plugins (ABI 56) in `/tmp/claude-1000/q61old/`. Only CUDA built (no ROCm/Vulkan/SYCL toolchain here).
- Parity, 20 structures (n = 19 on the device per arm, SN2 TS counted fallback as in Q45-Q60): plain gfnff max |dE| 6.86e-13, |dg| 1.26e-13;
  revgfnff b2 7.37e-13, 2.16e-13; react (n = 20 on the device) 7.19e-13, 2.16e-13. Limit 1e-10: met. Identical to Q60 to the digits shown.
- Large (4 threads): water216 (648), peo201-water500 (2910), peo201-water500 q = +2 (artificial) on the device, max |dE| 7.6e-12, |dg| 3.3e-12 (n = 3, plain and b2).
- >= 4000 atoms: mixture2.xyz (6200 atoms, q = 0, two frames), CPU 4 threads (4 partitions per thread) vs CUDA, no fallback, strict exit 0:
  plain |dE| 7.3e-12, |dg| 2.5e-12; b2 |dE| 7.8e-12, |dg| 2.5e-12 (n = 1 structure per arm). Criterion 1e-9 / 1e-10: met with margin.
- Fallbacks: none for b2 hybrid, `skiph_off`, `anion_hyb`, `react`, `dev_d4_compact`; SN2 TS only. Charged water216 q = -2, +1, -1 and peo201-water500 q = -1
  take the counted fallback with `frag_charge_model ensemble` (as Q60), run on the device with `reference`.
- GPU ctest: 779 tests, 777 passed, 2 skipped (`gfnff_gpu_split_equals_single`, `cli_gfnff_10_gpu_eeq_scope_flags`), 0 failed = Q60 baseline.
- `-method revgfnff -gpu cuda -gpu_strict true` on caffeine: exit 0, workspace and rev hybrid announced (incl. "hb_coop_term and hb_qassist on the device").
  `-gpu sycl`: plugin `libcurcuma_sycl.so` not present, warning and CPU fallback (exit 0 non-strict, exit 3 with `-gpu_strict true`); no SYCL plugin exists here, not run.

## 1. Small set (n = 20 structures per row, 1 thread, CPU vs GPU non-strict vs strict)

| arm | acts | max dE, dg (device runs) | counted fallback | strict exit 3 |
|---|---:|---|---:|---:|
| PLAIN | 20 | 6.86e-13, 1.26e-13 | 1 | 1 |
| B0 (b2) | 0 | 7.37e-13, 2.16e-13 | 1 | 1 |
| skiph_off / anion_hyb | 2 / 3 | same as B0 | 1 | 1 |
| react | 4 | 7.19e-13, 2.16e-13 | 0 | 0 |
| thin_b0 / thin_plain / thin_soft / thin_c14 | 0 / 20 / 1 / 0 | 7.3e-13, 1.1e-11 / 4.5e-12 (thin PCG tolerance) | 1 | 20 |
| counterion, hb_basicity, pair_rep, xbond_off, hb_scale_cross | 0, 2, 4, 0, 4 | CPU path (0) | 20 each | 20 each |
| PLAIN_ref / B0_ref (post hoc) | 20 / 2 | 6.96e-13, 1.26e-13 / 7.44e-13, 2.16e-13 | 0 | 0 |
| dev_d4_compact 1 | 0 | same as B0 | 1 | 1 |

Hybrid announced in 19 of 20 (20 with react). Whole run 263 s, `--jobs 1`.

## 2. Large systems (4 threads), far field, 6200 atoms

| case | arm | max dE | max dg | device |
|---|---|---|---|---|
| water216 (648), peo201-water500 (2910), peo201-water500 q = +2 | PLAIN / B0 | 7.6e-12 | 3.3e-12 | yes (n = 3) |
| same, thin_soft / thin_c14 | | 8.1e-12 | 3.3e-12 | yes, strict exit 3 (thin switches are CPU-only) |
| water216 q = -2, +1, -1; peo201-water500 q = -1 (ensemble) | all | CPU result | 0 | counted fallback, strict exit 3 |
| water216 q = +1, -1; peo201-water500 q = -1 (`reference`) | PLAIN / B0 | 5.9e-12 | 3.4e-12 / 5.7e-14 | yes, strict exit 0 |
| 1536-atom water cluster, far field g r >= 6.5 (shortcut on and off) | PLAIN / B0 | 8.3e-12 / 8.4e-12 | 2.9e-12 | yes (n = 1 cluster) |
| mixture2 (6200 atoms), CPU 4 threads vs CUDA | PLAIN / B0 | 7.3e-12 / 7.8e-12 | 2.5e-12 | yes, strict exit 0 (n = 1) |

Rev paths after devel's row-list builder and SoA kernels: b2 carries active `hb_coop_term` (water216 CPU `-verbosity 3`: hbcoop = +6.88e-3 Eh; mixture2
+7.0e-3 Eh per M7) and `hb_qassist` in every b2 row above, and the b2 device result equals the CPU result as closely as plain gfnff does (dE <= 8e-12).
A blend list misaligned with the device-built repulsion list would show up as b2-only deviation; none seen (n = 4 large + 20 small structures).
That is an indirect check: the alignment itself was not inspected in the code here, and the charge-assist term only on structures where it is active (not isolated per term).

## 3. Skewed cells (devel's ctests, in the GPU ctest)

`gfnff_gpu_pbc_triclinic`, `_pme`, `_cells`, `_cells_pme`, `gfnff_gpu_md_triclinic`, `_drift`: all passed (none skipped).

## 4. GPU ctest against baseline

`ctest -R "structinv_gpu|gfnff_gpu|eeq_sytrf_cuda|cli_gfnff_06|gpu|cuda" -j4 --timeout 900` with `CURCUMA=release_m_cuda/curcuma`, 1713 s:
779 tests, 777 passed, 2 skipped, 0 failed. Q60: 779 / 777 / 2 / 0 (1407 s; the extra time is load from other jobs on the machine, load average 16-23, not investigated).
Test script copies in the build tree: none differed from the source (checked by `cmp`), none refreshed. No red test, so none touched.

## 5. Not checked / deviations

- ROCm, Vulkan, SYCL builds and runs; multi-GPU; revgfnff react at >= 4000 atoms with several threads (react arm only on the 20 small structures);
  MD at >= 4000 atoms on the device; FD of the GPU gradient; revgfnff with a skewed cell and the cell-based checks of Q60 section 4 (not repeated);
  `dev_*` sweep; charged systems >= 4000 atoms.
- 6200-atom comparison is a single structure with q = 0; two frames, frame 1 displaced by +-0.02 A (seed 11).
- The first `make` call failed with exit 127 (no `/usr/bin/time`); it was repeated without it, the timed build is the second one.
- Large set run with 4 threads while the machine was loaded; CPU timings not evaluated.
