# RWP-Q Q58: CUDA plugin rebuilt for ABI 54, CPU vs CUDA parity of gfnff and revgfnff (2026-12-22)

AI-generated, machine-tested only; human review pending. Operator request: `release_m_cuda` held a plugin of ABI 51, the
source (`src/core/energy_calculators/gpu_plugin_abi.h`) is ABI 54 (merges of large-systems, thin EEQ Q48 and
hybrid-qmmm). Rebuild, check, and state which switches added since Q45 run on the device. No `src/` change, no commit.
One machine, one GPU: every number is n = 1 machine. Energies in Eh, gradients in Eh/A. Pre-registration:
`test_cases/revgfnff_q58/PREREG.md` (written before the parity runs); scripts and small results in the same directory.
Predecessor: [REV_GFNFF_Q45_CUDA_ABI51_2026-12-19.md](REV_GFNFF_Q45_CUDA_ABI51_2026-12-19.md).

## Answer

- Machine: NVIDIA GeForce RTX 5080 (16 GB, compute capability 12.0 = sm_120), CUDA 13.4. `release_m_cuda` was already
  configured (`USE_CUDA=ON`, `CMAKE_CUDA_ARCHITECTURES=120`, Release); `make -j24` exit 0, 32 min wall (full rebuild, 21451 s
  user), HEAD e0f86ade, no `src/` change. Warnings: 240533 lines containing "warning:" (mostly external/fmt and `-Winline`
  noise); none in `gfnff_gpu_method_impl.h` or `gpu_plugin_abi.h`. Only the tail of the log is kept (`build_cuda_tail.log`).
- ABI: `libcurcuma_cuda.so` returns 0x36 = 54 from `curcuma_cuda_abi_version` (disassembly); the binary holds
  `CURCUMA_GPU_PLUGIN_ABI_VERSION 54`. `-method revgfnff` and `-method gfnff` on caffeine with `-gpu cuda -gpu_strict true`
  exit 0 with the GPU workspace and the hybrid announced (an ABI mismatch would be a counted fallback, exit 3).
- Parity (n = 19 device runs of 20 structures, both frames on the device; the 20th is the SN2 TS with a counted fallback):
  plain gfnff max |dE| 6.9e-13, max |dg| 1.3e-13; revgfnff b2 7.4e-13 and 2.2e-13. Limit 1e-10: met.
- Large systems (thin EEQ, >= 500 atoms, n = 2: water216-box 648 atoms, peo201-water500 2910 atoms, 4 CPU threads): gfnff
  max |dE| 7.6e-12, |dg| 3.3e-12; revgfnff b2 7.4e-12, 3.3e-12; no fallback. Limit met.
- Fallbacks: none in the b2 hybrid, `skiph_off`, `anion_hyb`, `react` (rev_gpu_react) arms except the SN2 TS
  (frag ensemble with 3 variants, as in Q45). Every switch not ported takes a counted fallback (section 3).
- `ctest -L structinv -j4`: 834 tests, 827 pass, 7 fail; all 189 `structinv_gpu_*` pass. The 7 failures are CPU tests of
  uff/qmdff/gfn1/gfn2 on aluminium trichloride and plumbane (section 4), reproducible with `-j1`. `ctest -R "gpu|cuda|cli_gfnff_10" -j1`:
  762 tests, 760 pass, 2 fail, 2 skip (2890 s), the same 2 failures and 2 skips as Q45.

## 1. Method

`q58_parity.py` is `q45_parity.py` with other arms: per structure one `-sp -batch true -batch_reuse_topology true -gradient
true` run with two frames (frame 1 displaced by seeded +-0.02 A, so the device EEQ runs), three runs per arm (CPU, GPU
non-strict, GPU strict), `-gfnff.cache_topology false`, 1 thread (large set: 4 threads). Structures: the Q45 draw (n = 16,
seed 45: 6 neutral, 5 anions, 5 cations) plus the 4 Q45 react structures = 20; all < 500 atoms
(the 94-atom water clusters are the largest). "On the device" = both batch records carry `GPU_Total`. "acts" = the arm
changes the CPU energy (> 1e-10) or gradient (> 1e-9) against the CPU B0 run (for PLAIN this column is meaningless: another method).

## 2. Result table (n = 20 structures per row, 1 machine)

| arm | acts | max dE, dg (device runs) | counted fallback (non-strict) | strict exit 3 |
|---|---:|---|---:|---:|
| PLAIN (`gfnff`) | - | 6.9e-13, 1.3e-13 (n = 19) | 1 (SN2 TS, frag ensemble) | 1 |
| B0 (`revgfnff` b2) | - | 7.4e-13, 2.2e-13 (n = 19) | 1 (as PLAIN) | 1 |
| `skiph_off` | 2 | same as B0 | 1 | 1 |
| `anion_hyb` | 3 | same as B0 | 1 | 1 |
| `react` (+ `rev_gpu_react`, `eeq_phase2_reg false`) | 4 | 7.2e-13, 2.2e-13 (n = 20) | 0 | 0 |
| `thin_b0` (`solve_method ppcg`, `eeq_matrix_free true`) | 0 | 7.3e-13, 1.1e-11 (n = 19) | 1 | 20 |
| `thin_plain` (same, plain gfnff) | - | 7.1e-13, 1.1e-11 (n = 19) | 1 | 20 |
| `thin_soft` (+ `rev_frag_soft_charge`, scope all) | 1 | 7.3e-13, 4.5e-12 (n = 19) | 1 | 20 |
| `thin_c14` (+ `coulomb_14_oo_scale 0.9`) | 0 | 7.3e-13, 1.1e-11 (n = 19) | 1 | 20 |
| `counterion` (`frag_charge_model ensemble`, `frag_charge_counterion true`) | 0 | CPU result (0) | 20 | 20 |
| `hb_basicity` (`hb_basicity_scale N:0.5`) | 2 | CPU result | 20 | 20 |
| `pair_rep` (`pair_repulsion O-H:56350:4.3`) | 4 | CPU result | 20 | 20 |
| `xbond_off` (`xbond false`) | 0 | CPU result | 20 | 20 |
| `hb_scale_cross` (`pair_repulsion_region 1-5`, 0.8) | 4 | CPU result | 20 | 20 |
| `dev_d4_compact 1` | 0 | same as B0 | 1 | 1 |

Large systems (n = 2, 4 threads): PLAIN 7.6e-12 / 3.3e-12; B0 7.4e-12 / 3.3e-12; `thin_soft` 7.7e-12 / 5.4e-14;
`thin_c14` 6.8e-12 / 3.3e-12; no fallback in the non-strict run; strict exit 3 only for the arms that carry `eeq_matrix_free`.

## 3. Matrix of the switches added since Q45 (determined, nothing changed)

- **`frag_charge_counterion`**: CPU only, counted fallback from MethodFactory ("a CPU-only setting ... frag_charge_counterion
  = true"), 20 of 20, strict exit 3. It acts on none of the 20 structures (0 acts), so the fallback is shown by the message
  and exit code, not by a difference. The check sits on the host, so an old plugin cannot run it silently.
- **`hb_basicity_scale`, `pair_repulsion` (+ `_region`), `hb_scale_inside/cross/outside` != 1, `xbond false`**: CPU only,
  counted fallback from MethodFactory, 20 of 20 each, strict exit 3. They act on 2 / 4 / 4 / 0 of the 20 structures; where
  they act the GPU run is the CPU path (difference 0). `xbond false` acts on none (no halogen bond in these structures).
- **Thin EEQ (Q48)**: the device EEQ is not the thin PCG. With `solve_method ppcg` + `eeq_matrix_free`, the non-strict GPU
  run ignores both on the device EEQ (they act only on host EEQ solves) and prints a warning, which is NOT in the counted
  fallback summary, but `-gpu_strict true` stops on it (exit 3, 20 of 20: "CPU-only EEQ switch on the GPU path").
  The CPU thin result differs from the device result by up to 1.1e-11 Eh/A (PCG tolerance). Under auto at >= 500 atoms
  (the large set) the CPU is thin and CUDA is the device EEQ: difference <= 7.7e-12 Eh, 3.3e-12 Eh/A, n = 2.
  Soft charge and `coulomb_14_oo_scale` take the host EEQ route of the hybrid (as in Q46); parity as for B0.
- **`dev_*`**: not run (about 60 parameters). One was sampled (`dev_d4_compact 1`): no effect on parity or fallbacks. The
  status of the others rests on code reading only (not done in this report).
- **Hybrid-merge switches** (gfn2-in-gfnff, `umbrella_cv com`): not on the revgfnff GPU path; not exercised.
- B0, `skiph_off`, `anion_hyb`, `react` rows agree with Q45 (REV_GFNFF_GPU.md section 10 statements unchanged for these).

## 4. Tests

- `ctest -L structinv -j4` (log `ctest_structinv.log`): 834 tests, 7 failed: `structcomp_aluminium_trichloride_gfn1/gfn2`,
  `structff_aluminium_trichloride_uff/uff-d3/qmdff`, `structff_plumbane_uff/uff-d3`. Rerun with `-j1`: 7 of 7 fail again
  (`ctest_rerun.log`): rotation invariance of the gradient 4.5 Eh/A (AlCl3, limit 1e-8), plumbane rotate 3.3e-8 and FD 2.0e-5
  Eh/A. These are CPU force-field/QM tests that do not load the CUDA plugin. Whether they also fail on a build without
  this plugin or on an earlier commit was NOT checked; cause not investigated.
- GPU ctest (`ctest_gpu.log`): 762 tests, 760 pass. Fail: `gfnff_gpu_charge_groups`, `eeq_sytrf_cuda` (report-line checks, as in
  Q45 and REV_GFNFF_GPU.md section 10). Skip: `gfnff_gpu_split_equals_single` (needs two GPUs),
  `cli_gfnff_10_gpu_eeq_scope_flags` (skip condition on the same missing report line, so it checks nothing here).

## 5. Not checked

- ROCm, Vulkan, multi-GPU, MD with the new switches, FD of the GPU gradient, periodic cells, metals, open shell.
- Charged systems >= 500 atoms and the thin-EEQ hooks at that size on the device (the large set is neutral, n = 2).
- The 7 structinv failures against a baseline (see section 4).
- Deviations from the order: the large set ran with 4 threads instead of 1; the structinv run used `-j4`; the 16-structure
  draw is the Q45 one, so "at least 16" is met by 20 (16 + 4 react), of which 19 ran on the device.
