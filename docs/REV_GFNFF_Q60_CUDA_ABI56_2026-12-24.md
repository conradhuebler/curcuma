# RWP-Q Q60: CUDA plugin rebuilt for ABI 56 on the devel/methods merge (skewed cells), CPU vs CUDA parity (2026-12-24)

AI-generated, machine-tested only; human review pending. Repetition of [Q59](REV_GFNFF_Q59_CUDA_ABI55_2026-12-22.md) on HEAD 8f3f3752
(merge of devel/methods 27b72cc3, plugin ABI 56, see [M6](REV_GFNFF_M6_MERGE_DEVEL_TRICLINIC_2026-12-22.md)). No `src/` change, no commit.
One machine (RTX 5080, sm_120), so every number is n = 1 machine. Energies Eh, gradients Eh/A. Pre-registration (written before the build):
`test_cases/revgfnff_q60/PREREG.md`; scripts (`q60_parity.py`, `q60_farfield.py`, sed copies of the q59 ones) and results in the same directory.

## Answer

- Build: `release_m_cuda`, `cmake .` then `make -j24` (all targets, 7 min 33 s wall), exit 0, no compile error in the merged
  `qm_methods/gfnff_gpu_method_impl.h`, plugins or tests. `libcurcuma_cuda.so` returns 0x38 = 56 from `curcuma_cuda_abi_version`
  (disassembly). Old plugin pair copied to `/tmp/claude-1000/q60old/`. ROCm and Vulkan plugins: not built here (no toolchain
  configured in this tree), so the merged wrapper is compiled for CUDA only.
- Parity, 20 structures (n = 19 on the device per arm; the 20th, the SN2 TS, takes a counted fallback as in Q45/Q58/Q59):
  plain gfnff max |dE| 6.86e-13, |dg| 1.26e-13; revgfnff b2 7.37e-13, 2.16e-13. Limit 1e-10: met. Identical to Q59 to the digits shown.
- Fallbacks: none for b2 hybrid, `skiph_off`, `anion_hyb`, `react`, `dev_d4_compact`; SN2 TS only. Switch matrix as in Q59.
- Large: neutral water216 (648) and peo201-water500 (2910) and peo201-water500 q = +2 (artificial): max |dE| 7.6e-12, |dg| 3.3e-12,
  on the device, no fallback (n = 3 cases, plain and b2). Charged water216 q = -2, +1, -1 and peo201-water500 q = -1 take the counted
  fallback with the default `frag_charge_model ensemble` (as Q59); with `reference` (post hoc) they run on the device, n = 3.
- Skewed-cell CUDA ctests: all pass (section 3). revgfnff with a skewed cell is refused at set-up on CPU and with `-gpu cuda -gpu_strict true` (section 4).
- GPU ctest: 779 tests, 777 passed, 2 skipped (`gfnff_gpu_split_equals_single`: one GPU; `cli_gfnff_10_gpu_eeq_scope_flags`), 0 failed.

## 1. Small set (n = 20 structures per row, 1 thread, CPU vs GPU non-strict vs strict)

| arm | acts | max dE, dg (device runs) | counted fallback | strict exit 3 |
|---|---:|---|---:|---:|
| PLAIN | - | 6.86e-13, 1.26e-13 | 1 | 1 |
| B0 (b2) | - | 7.37e-13, 2.16e-13 | 1 | 1 |
| skiph_off / anion_hyb | 2 / 3 | same as B0 | 1 | 1 |
| react | 4 | 7.19e-13, 2.16e-13 (n = 20) | 0 | 0 |
| thin_b0 / thin_plain / thin_soft / thin_c14 | 0 / 20 / 1 / 0 | 7.3e-13, 1.1e-11 / 4.5e-12 (thin PCG tolerance) | 1 | 20 |
| counterion, hb_basicity, pair_rep, xbond_off, hb_scale_cross | 0, 2, 4, 0, 4 | CPU path (0) | 20 each | 20 each |
| dev_d4_compact 1 | 0 | same as B0 | 1 | 1 |

Hybrid announced in 19 of 20 (20 with react). Caffeine strict (`gfnff`, `revgfnff`): exit 0, "GPU workspace ready" and (revgfnff) hybrid line.

## 2. Large systems (4 threads) and far field

| case | arm | max dE | max dg | device |
|---|---|---|---|---|
| water216 (648), q = 0 | PLAIN / B0 | 6.1e-13 / 5.8e-13 | 3.3e-12 | yes |
| peo201-water500 (2910), q = 0 | PLAIN / B0 | 7.6e-12 / 7.4e-12 | 1.1e-12 | yes |
| peo201-water500, q = +2 (artificial) | PLAIN / B0 | 7.5e-12 / 7.6e-12 | 1.3e-12 / 9.4e-13 | yes |
| water216 q = -2, +1, -1; peo201-water500 q = -1 (ensemble) | all | CPU result | 0 | no: counted fallback, strict exit 3 |
| water216 q = +1, -1; peo201-water500 q = -1 (`frag_charge_model reference`, post hoc) | PLAIN / B0 | 5.9e-12 / 5.9e-12 | 3.4e-12 / 5.7e-14 | yes, strict exit 0 |

- At least two large systems >= 500 atoms on the device with thin EEQ (auto on CPU), one charged (peo201-water500 q = +2): criterion met.
  Charges are artificial total charges, not ion chemistry. `thin_soft`, `thin_c14` on the four sets: dE <= 8.1e-12, dg <= 3.3e-12, strict exit 3.
- Far field g r >= 6.5 (1536-atom water cluster 8x8x8, 4 threads, two frames): plain dE 8.3e-12, dg 2.9e-12; b2 8.4e-12, 2.9e-12; with
  `-gfnff.farfield_shortcut false` the same digits (n = 1 cluster). `gfnff_gpu_farfield` ctest passes (1.1 s).

## 3. Skewed cells on CUDA (devel's tests)

All `test_cases/CMakeLists.txt` entries with triclinic/skew and a gpu label, run inside the GPU ctest (CURCUMA = `release_m_cuda/curcuma`):

| ctest | result | time |
|---|---|---:|
| `gfnff_gpu_pbc_triclinic` | passed | 141 s |
| `gfnff_gpu_pbc_triclinic_pme` | passed | 7.6 s |
| `gfnff_gpu_pbc_triclinic_cells` (skewed cell lists, G7) | passed | 3.6 s |
| `gfnff_gpu_pbc_triclinic_cells_pme` | passed | 2.6 s |
| `gfnff_gpu_md_triclinic` | passed | 120 s |
| `gfnff_gpu_md_triclinic_drift` | passed | 183 s |

None skipped (exit 77 would be a skip), so the device was used. Target state on devel = pass; equal. The devel-side runs were not repeated here
(no devel CUDA build on hand), the comparison is against the stated target, n = 1 run each. The ROCm variants are not built here.

## 4. revgfnff with a cell (ABI / hybrid check), water dimer in a 26 A cell, n = 1 each

| case | result |
|---|---|
| revgfnff, skewed (80/85/70), CPU | exit 1, set-up error "rev-gfnff ... not supported with a skewed (non-orthorhombic) periodic cell" |
| revgfnff, skewed, `-gpu cuda -gpu_strict true -gfnff.gpu_periodic true` | same refusal at set-up (exit 1), no fallback line, no crash |
| revgfnff, box, `-gpu cuda -gpu_strict true -gfnff.gpu_periodic true` | exit 0, GPU workspace and rev hybrid announced, E = -0.64015211 (CPU: -0.64015211) |
| gfnff, skewed, GPU strict, `gpu_periodic true` | exit 0, device, -0.64066770 |
| revgfnff or gfnff with a cell, strict, without `gpu_periodic true` | exit 3, "periodic cell set without -gfnff.gpu_periodic true" (as before, not a skew effect) |

## 5. GPU ctest against baseline

`ctest -R "structinv_gpu|gfnff_gpu|eeq_sytrf_cuda|cli_gfnff_06|gpu|cuda" -j4 --timeout 900`, 1407 s: 779 tests, 777 passed, 2 skipped, 0 failed.
Baseline after M4: 231 of 232 passed, 1 skipped; that selection was smaller (232), so the totals are not comparable one to one; the one
skip there matches `gfnff_gpu_split_equals_single` (one GPU), and nothing failed in either. The Q59 reds (`gfnff_gpu_charge_groups`, `eeq_sytrf_cuda`,
`gfnff_gpu_eeq_localinv_clamp`) pass here (not investigated why; wrong-binary effects as in Q59 section 4 are excluded since `CURCUMA` was set).
No test copies in the build directory differed from the source by timestamp, none were refreshed. No test hit the revgfnff-MD verbosity pattern;
no src or test was touched.

## 6. Not checked / deviations

- ROCm, Vulkan builds and runs; multi-GPU; revgfnff on the device in a skewed cell (refused by design); MD with new switches; FD of the GPU gradient;
  periodic far field; metals; open shell; `dev_*` sweep. `structinv` CPU suite not rerun (covered by the GPU selection only).
- Small set run with `--jobs 1` (one GPU process at a time as ordered; Q59 used 4). Post hoc: the `reference` arms and the second charged set as in Q59.
- All parity numbers equal Q59 to the digits shown: the merge changed nothing measurable for non-skewed systems on the device (n = 1 machine).
