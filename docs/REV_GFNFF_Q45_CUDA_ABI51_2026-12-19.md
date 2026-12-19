# RWP-Q Q45: CUDA plugin rebuilt for ABI 51, revgfnff hybrid parity and GPU ctests (2026-12-19)

AI-generated, machine-tested only; human review pending. Operator request: the CUDA plugin in `release_m_cuda` was ABI 50,
the code is ABI 51 (`src/core/energy_calculators/gpu_plugin_abi.h`); rebuild it and check the revgfnff hybrid and the
switches added since Q13 (plugin ABI 46-51) on the GPU. No `src/` change. Energies in Eh, gradients in Eh/A; n is given
with every number. Scripts and small results: `test_cases/revgfnff_q45/` (run directories not committed).

## Answer

- Machine: NVIDIA GeForce RTX 5080 (16 GB), CUDA 13.4 (`/opt/cuda/bin/nvcc`), `release_m_cuda` configured `USE_CUDA=ON`,
  `CMAKE_CUDA_ARCHITECTURES=120`, Release, FP contraction default (on).
- Build: `make -j8` in `release_m_cuda`, exit 0, source = 99f132bf (no `src/` change up to 2bf0b02f). The plugin
  `libcurcuma_cuda.so` returns 51 from `curcuma_cuda_abi_version` (disassembly: `mov $0x33,%eax`); `-method revgfnff -gpu cuda
  -gpu_strict true` on caffeine exits 0 with the hybrid announced (an ABI mismatch would be a counted fallback, exit 3).
  `release_m` was not built. Warnings in the files the Q13-Q36 switches touched (`gfnff_method.cpp`, `gfnff.h`,
  `gfnff_frag_charge.cpp`, `ff_workspace_gfnff.cpp`, `method_factory.cpp`) are `-Winline`, unused variables/parameters and
  `noreturn` suggestions; none in `gfnff_gpu_method_impl.h` or `gpu_plugin_abi.h`. One is a dead-code hint:
  `binom(int, int)` in `gfnff_frag_charge.cpp:195` has no caller.
- Parity CPU vs CUDA (20 structures x 2 frames, every arm on the device): max |dE| 7.4e-13 Eh, max |dg| 2.2e-13 Eh/A
  (target of REV_GFNFF_GPU.md 1.1e-11 Eh). Every switch that is not ported takes the counted CPU fallback, and
  `-gpu_strict true` exits 3 on it. No switch is silently ignored on these structures.
- GPU ctests (`ctest -R "gpu|cuda|cli_gfnff_10" -j1`, `CURCUMA=release_m_cuda/curcuma`): 416 tests, 412 pass, 2 fail,
  2 skip (620 s). Both failures are the pre-existing report-line checks listed in REV_GFNFF_GPU.md section 10.

## 1. Parity method

`q45_parity.py` (protocol of REV_GFNFF_GPU.md section 10): per structure one `-sp -batch true -batch_reuse_topology true
-gradient true` run with two frames. Frame 0 is the input, frame 1 has every coordinate displaced by a seeded uniform
+-0.02 A. A plain GPU single point reuses the host set-up charges, so only frame 1 runs the device EEQ. Each arm runs three
times: CPU, `-gpu cuda -gpu_strict false`, `-gpu cuda -gpu_strict true`. All runs use 1 thread, `-verbosity 1` and
`-gfnff.cache_topology false`. A GPU run counts as "on the device" when both batch records carry `GPU_Total`. "acts" =
the arm changes the CPU energy (> 1e-10 Eh) or gradient (> 1e-9 Eh/A) against the CPU B0 run of the same structure.

Structures (n = 20). From the 975 of the scorecard (`f120_run.structures()`), seeded draw (seed 45) restricted to >= 5
atoms, closed shell and metal-free, one per subset where possible:
- 6 neutral: PA/A9_Me2NH, WCPT18/ts7h2o, W4-11/sif4, PX13/nh3_4, S66/13, BH76/ch3cl.
- 5 anions: PA/A9_Me2P, IL16/231B, AHB21/11, BH76/fch3clcomp1, IL16/214B.
- 5 cations: IL16/213A, PA26/c2f6p, PArel/h4p2o72, PA/A9_C2H5, IL16/228A.
- 4 react-relevant structures: CH3NH- (Q15 frame 0, -1), H3O+ + 30 H2O and Cl- + 30 H2O (Q7, 94/91 atoms) and the
  Cl- + CH3Cl SN2 TS (library, -1).

Arms: B0 = `-method revgfnff` (preset b2, which sets `rev_well_tail_match_skip_h true`). The other arms are B0 plus:
`skiph_off` (`rev_well_tail_match_skip_h false`), `onium_any_q` and `onium_any_neutral` (`rev_share_onium_counterion`),
`anion_hyb` (`rev_anion_hyb_protonated true`), `anion_hyb_keep` (+ `rev_anion_hyb_bond_keep true`), `anion_hyb_factor`
(+ `rev_anion_bond_factor N:1.15,P:1.05`), `react` (`topology_mode react`, `rev_gpu_react true`, `eeq_phase2_reg false`,
which the preset would otherwise set true with react and so force the fallback), and `react_heavy_split` (react +
`react_frag_charge_ensemble true`, `react_frag_proton_assign true`, `react_frag_heavy_split_blend true`).

## 2. Result

| arm | path | acts / n | on device (both frames) / n | max abs dE, dg CPU-GPU (device runs) | fallback counted / strict exit 3 |
|---|---|---:|---:|---|---:|
| B0 (b2, skip_h on) | hybrid | - / 20 | 19 / 20 | 7.4e-13, 2.2e-13 (n = 19) | 1 / 1 (SN2 TS: frag ensemble, 3 variants) |
| `skiph_off` | host bonded terms | 2 / 20 (PA26/c2f6p, SN2 TS) | 19 / 20 | 7.4e-13, 2.2e-13 (n = 19) | 1 / 1 (as B0) |
| `onium_any_q` | counted CPU fallback | 0 / 20 | 0 / 20 | 0 (CPU result) | 20 / 20 |
| `onium_any_neutral` | counted CPU fallback | 0 / 20 | 0 / 20 | 0 (CPU result) | 20 / 20 |
| `anion_hyb` | host topology, parameters uploaded | 3 / 20 (Me2P-, CH3NH-, SN2 TS) | 19 / 20 | 7.4e-13, 2.2e-13 (n = 19) | 1 / 1 (as B0) |
| `anion_hyb_keep` | as above | 3 / 20 vs anion_hyb (1.4e-2, 5.9e-2, 2.6e-5 Eh) | 19 / 20 | 7.4e-13, 2.2e-13 (n = 19) | 1 / 1 (as B0) |
| `anion_hyb_factor` | as above | 2 / 20 vs anion_hyb (Me2P- 2.4e-3, CH3NH- 3.0e-2 Eh) | 19 / 20 | 7.4e-13, 2.2e-13 (n = 19) | 1 / 1 (as B0) |
| `react` (`rev_gpu_react`) | react hybrid, host when a transition is in flight | 4 / 20 | 20 / 20 | 7.2e-13, 2.2e-13 (n = 20) | 0 / 0 |
| `react_heavy_split` | counted CPU fallback (reason: `react_frag_charge_ensemble`) | 2 / 20 vs react (fch3clcomp1 1.7e-1, SN2 TS 2.8e-2 Eh) | 0 / 20 | 0 (CPU result) | 20 / 20 |

- The largest differences are on the 91/94-atom water clusters (6.3e-13 and 7.4e-13 Eh). All others are <= 9.0e-14 Eh.
- In the `react` arm 5 of 20 structures give exactly 0.0: ts7h2o, IL16/231B, PArel/h4p2o72, H3O+ + 30 H2O and the SN2 TS.
  At these geometries a stage-1b transition is in flight, so the hybrid runs the host CPU code (REV_GFNFF_REACT_GPU.md
  section 3). These 5 are bitwise, not a device comparison. The device comparison in this arm therefore rests on 15
  structures.
- `rev_well_tail_match_skip_h` is part of b2 and stays on the host (Q23). The B0 and `skiph_off` rows confirm this: no
  fallback beyond the frag-ensemble case, and the same parity with the switch on and off.
- The onium modes act on none of the 20 structures, so the table alone does not show that the fallback fires where the
  mode matters. `q45_onium_extra.py` covers this case with the Q34 K1 radical pairs (H3O + H and NH4 + H at 6 A, q 0,
  n = 2). There the modes change the energy by 0.208 and 0.242 Eh. The `off` arm runs on the device (CPU-GPU <= 9.4e-15
  Eh, 1.6e-14 Eh/A). With `any_q` and `any_neutral`, no frame runs on the device, the summary line reads `1 x GFN-FF:
  rev_share_onium_counterion (any mode but off) is not implemented on the GPU path` and strict exits 3, in 4 of 4 runs.
  CPU and GPU agree bitwise because the GPU run is the CPU path.
- Fallback visibility: without `-gpu_strict`, a GPU run with a fallback ends with the warning block `GPU fallbacks during
  this run ... N x <reason>` (printed at verbosity 0 too). One calculator counts one fallback for its two frames.
- `react_frag_heavy_split_blend` needs `react_frag_charge_ensemble`, and that switch alone already takes the counted
  fallback on the react hybrid. The heavy-split blend itself is therefore never reached on the GPU.

## 3. GPU ctests

`CURCUMA=$PWD/curcuma ctest -R "gpu|cuda|cli_gfnff_10" -j1 --output-on-failure` in `release_m_cuda` (log
`test_cases/revgfnff_q45/ctest_gpu.log`, not committed): 416 tests, 412 pass, 2 fail, 2 skip, 620 s.

- Fail `gfnff_gpu_charge_groups`: 4 cases "device EEQ path reported (no solver line)". Fail `eeq_sytrf_cuda`: 3 cases "CUDA
  MD runs the device sytrf path". Both are report-line checks and pre-existing (REV_GFNFF_GPU.md section 10, Nov 29,
  2026).
- Skip `gfnff_gpu_split_equals_single`: needs two GPUs.
- Skip `cli_gfnff_10_gpu_eeq_scope_flags`: the test's skip condition greps the same missing line `EEQ solver (final
  charges): ... [GPU CUDA`. Its default run ran with `-gpu cuda -gpu_strict true` and exit 0, so the skip is a false
  "no device" and has the same cause as the two failures. The test therefore checked nothing on this machine.
  Not investigated further: why `EEQSolver::reportSolverLine` does not print at verbosity 1.
- The revgfnff GPU CLI tests (`cli_gfnff_gpu_06` to `_09`, hybrid, cell, E_over, charge terms) pass.

## 4. Not checked

- ROCm and Vulkan (no SDK here), multi-GPU, MD on the GPU with the new switches, FD of the GPU gradient (parity against
  the CPU only).
- Structures with metals and open-shell structures (excluded from the draw).
- Bitwise comparison against the ABI-50 plugin: that build was overwritten in place.
- Device parity of the onium modes, heavy-split and `react_frag_charge_ensemble`: there is none to check, because these
  take the counted CPU fallback.
