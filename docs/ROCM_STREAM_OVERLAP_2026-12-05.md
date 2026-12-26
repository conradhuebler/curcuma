# ROCm GFN-FF: EEQ ordering by event, early D4 gradient (Dec 5, 2026)

AI-generated code and measurement, machine-run. Work package P4 (findings F1, F2, F4, F5, F7) of
[ROCM_POTENTIAL_REVIEW_2026-11.md](ROCM_POTENTIAL_REVIEW_2026-11.md), findings in
[ROCM_POTENTIAL_FINDINGS_2026-11.md](ROCM_POTENTIAL_FINDINGS_2026-11.md). Machine: one RX 9060 XT (gfx1200), ROCm 7.2.4,
Intel Core Ultra 5 225, branch `feature/rocm-potential` at `8f79a4bb` plus the uncommitted change described here. Every GPU
run held `flock /tmp/claude-1000/rocm-gpu.lock`; timed runs were pinned with `taskset -c 3`.

## Result in short

| Step | Switch | Kept | MD ms/step, 7320 atoms | MD ms/step, 6200 atoms |
|---|---|---|---|---|
| F1 PPCG ordered by event | `-gfnff.rocm_eeq_event_order` | yes, default true | 30.93 -> 30.69 | 31.52 -> 30.85 |
| F2 early D4 gradient with worker streams | `-gfnff.rocm_disp_early` | yes, default true | 30.70 -> 30.51 | 30.82 -> 30.69 |
| F7 EEQ stream with greatest priority | (removed) | no, slower | 30.56 -> 30.67 | 30.73 -> 31.15 |
| F4 fragment charges uploaded on change only | (removed) | no, neutral | 30.53 -> 30.53 | 30.71 -> 30.73 |
| F5 host displacement test with worker streams | (removed) | no, neutral | 30.52 -> 30.53 | 30.74 -> 30.71 |
| F1 + F2, both switches false against default | | | 30.96 -> 30.54 (-1.4 %) | 31.56 -> 30.74 (-2.6 %) |

Medians of n = 3 alternating runs; each row compares against the state of the row before it (F1 against both off, F2
against F1, F7/F4/F5 against F1 + F2). 7320 atoms = `peo201x2-water1500`, 6200 atoms = `urea400-water1000`. Smaller
systems, F1 + F2 against both off (n = 3): water1002 3.53 -> 3.05 ms/step (-13.6 %), water600 2.32 -> 2.28, peo201-chain
(1410 atoms, one fragment) 4.51 -> 4.50. Energies, gradients and MD trajectories are bit-identical with the switches on
and off (section 4). The CUDA side has its own K2/K3 implementation and is unchanged.

## 1. Changes

- F1: `FFWorkspaceHip::recordEEQInputsReady()` records `event_eeq_inputs` on the workspace main stream after Phase 1
  (coordinates from `setGeometry`, `rhs_atoms` from `k_build_eeq_rhs`); `eeqInputsReadyEvent()` hands it to
  `EEQSolverHip::setInputReadyEvent()`. `solveWithDeviceRHSAndGPUProjectedPCG` then waits on it with
  `hipStreamWaitEvent` and copies `b` with `hipMemcpyAsync` on the solver stream, instead of a blocking `hipMemcpy` on the
  null stream, which waited for every blocking stream (the Phase-1 workers and dc6dcn) and for the host. Only the
  projected PCG uses the event; dense, small and sytrf solves keep their ordering. Needs `-gfnff.gpu_eeq_overlap true`
  (default), which makes the wrapper call `recordEEQInputsReady()`.
- F2: `FFWorkspaceHip::launchDispersionGradientEarly()` also runs with worker streams (500 atoms and more): event on the
  main stream after the Gaussian weights and u/v vectors, the D4 gradient gather on `stream_pairwise`, parallel to the
  EEQ. Phase 2 queues Coulomb behind it on the same stream and `event_p2_pairwise` covers both before the postprocess.
  Not in the per-kernel snapshot mode. Needs `-gfnff.gpu_dispersion_overlap true` (default).
- Code: `ff_methods/rocm/gfnff_rocm.hip`, `ff_methods/rocm/eeq_solver_hip.hiph`, `ff_methods/rocm/ff_workspace_hip.h`
  (`RocmGfnffOptions`), `qm_methods/gfnff_hip_method.h` (`readRocmOptions`), PARAMs in `ff_methods/gfnff.h`. The shared
  wrapper and the CUDA files are not changed.

## 2. Ordering: micro test and race check

Micro test (`scratchpad`, not in the repository; HIP program, two blocking streams from `hipStreamCreate`, a kernel on
stream 1 spins about 8 ms and then writes 7320 doubles, stream 2 copies them; 50 rounds per mode):

| Mode | Copies that missed the written value |
|---|---|
| no ordering, `hipMemcpyAsync` on stream 2 | 50 of 50 |
| blocking `hipMemcpy` on the null stream (former PPCG path) | 0 of 50 |
| `hipEventRecord` on stream 1, `hipStreamWaitEvent` on stream 2 (F1) | 0 of 50 |
| as before, stream 2 with the greatest priority | 0 of 50 |

Blocking streams are not ordered against each other; the null-stream copy orders them, and so does the event.

Race check in curcuma (temporary build, not kept): a kernel that spins about 8 ms was put on the main stream before
`k_build_eeq_rhs`, MD 100 steps with `-seed 7 -dump 1`, md5 of the trajectory, peo201-chain and urea400-water1000:

| Build and runtime | Runs | Trajectory equal to the reference |
|---|---|---|
| event wait removed, default runtime | 2 x 2 (+ 4 x 2 without spin) | 12 of 12 |
| event wait removed, `GPU_MAX_HW_QUEUES=8` | 2 x 2 | 0 of 4 (4 different md5) |
| switch false (null-stream copy), `GPU_MAX_HW_QUEUES=8` | 1 x 2 | 2 of 2 |
| event wait in place, `GPU_MAX_HW_QUEUES=8`, F2 on | 3 x 2 | 6 of 6 |

With the default runtime even the build without any wait gave the reference result: with more streams than hardware
queues (HIP default 4) the solver stream seems to share a queue with the main stream and runs behind it in order. That is
a reading of the result, not checked in the runtime. With 8 queues the missing wait shows, the event removes it. The
spin also delays the Gaussian weights that F2 waits for, so the last row covers the F2 event too (no mutation of it).

## 3. GPU idle per step (rocprofv3)

`rocprofv3 --kernel-trace --memory-copy-trace`, MD 60 steps `-seed 7`, step = from one `k_build_eeq_rhs` to the next,
busy = union of kernel and copy intervals, median over steps 30 to 49 (n = 20 steps, one run each):

| State | 7320 atoms: period / busy / idle ms | 6200 atoms: period / busy / idle ms |
|---|---|---|
| both off | 28.54 / 26.08 / 2.48 | 28.14 / 26.08 / 2.02 |
| F1 | 28.24 / 25.85 / 2.39 | 26.91 / 25.36 / 1.57 |
| F1 + F2 | 27.24 / 24.83 / 2.43 | 26.22 / 24.70 / 1.54 |
| F1 + F2 + F7 | 28.47 / 25.93 / 2.53 | 28.33 / 26.58 / 1.78 |

The gain comes from kernels overlapping (the busy union shrinks) more than from less idle time. Idle in gaps longer than
30 us after F1 + F2 at 7320 atoms: 0.58 ms per step, the largest 0.26 ms between the gradient download and the next
coordinate upload (host MD step); the rest is many short gaps (CG iteration syncs, launches).

## 4. Bitwise acceptance

`-dump_gradient` md5 (file holds the energy at 15 digits) with both switches false against the default (true), n = 2
each, fresh directory per run, `-gpu rocm -gpu_strict true`: caffeine `b715eaccafd0`, pep20 `4a57c2940b1f`, peo201-chain
`857ae2f5172b` (equal to the value of ROCM_STREAM_SYNC_2026-12-02), urea400-water1000 `aeb4753a2815`, all identical.
MD 100 steps (`-seed 7 -dump 1`), trajectory md5: peo201-chain `189eb85f07b7`, urea400-water1000 `f0b669237e5a`, identical.
The 200-step timing runs printed the same Epot at step 200 on both sides in every series. With `rocm_fixed_point true`
(default) the gradient sums are integers, so the changed interleaving of F2 cannot change bits; with FP64 atomics
(`rocm_fixed_point false`) the last bits of F2 runs may differ, not measured. caffeine and pep20 run below 500 atoms
(single stream, no PPCG), so they are a control of the unchanged path. The FD gate was not run: no charge or gradient
value changed.

ctest (`release/`, final build, `ctest -R "rocm|eeq|gfnff_param|cli_parser" -j1`, venv Python with numpy first on PATH):
141 of 142 passed, 1 skipped (`cli_gfnff_10_gpu_eeq_scope_flags`, CUDA only). Failed: `gfnff_rocm_charge_groups`, whose
command names `/usr/bin/python3.14` (no numpy); run directly with the venv Python it passes (24 curcuma runs, 0 failures).
`gfnff_rocm_pbc_hybrid` took 129.8 s and `gfnff_rocm_pbc_ewald` 259.9 s (CTest averages 3.7 and 7.6 s); the hybrid test
with both switches set false in its configuration also took 129.2 s, so the slowdown does not come from this change. Its
cause was not looked for.

## 5. Negative results

- F7: the EEQ solver stream created with `hipStreamCreateWithPriority` (greatest) was slower at both sizes (+0.11 and
  +0.42 ms/step, n = 3) and the rocprofv3 period grew (table above). Removed; `setStreamPriorityHigh()` stays false.
- F4: uploading the projected-PCG fragment charges only when they change (saves one `hipStreamSynchronize` per solve)
  was neutral (30.53 / 30.53 and 30.71 / 30.73 ms, n = 3). Removed. The second part of F4 (charge check as a device flag,
  charge download in parallel with the gradient) was not built: the host needs the charges every step
  (`storeChargesFromGPU`), and the gap between the EEQ and Phase 2 did not appear among the gaps longer than 30 us.
- F5: the host displacement test with worker streams was neutral at 600, 1002, 1410, 6200 and 7320 atoms
  (2.30 / 2.29, 3.03 / 3.04, 4.43 / 4.42, 30.74 / 30.71, 30.52 / 30.53 ms, n = 3). Removed.

## 6. Method

- MD time: `curcuma -md S.xyz -method gfnff -gpu rocm -gpu_strict true -no_bmt -MaxTime 200 -dt 1 -seed 7 -print 10`,
  ms/step = sum of the `dt` column of `S.md.csv` (wall seconds per 10 steps) over steps 21 to 200, divided by 180.
  OLD and NEW alternate, order swapped every repetition, fresh directory per run. A/A control with identical arguments:
  30.84 / 30.80 and 31.51 / 31.49 ms (n = 3).
- water600 and water1002: 200 and 334 whole molecules closest to the centre of `water216-box.sc-s1.xyz` replicated
  2 x 2 x 2 (the recipe of ROCM_SMALL_SYSTEMS_2026-11-30.md), not added to the library.

## 7. Not tested

- CUDA: no file of the CUDA build was changed; the shared headers were changed only in ROCm-only declarations.
- One card, one ROCm version; other GPUs, multi-GPU split (`rocm_multi_gpu_split`), periodic hybrid (host EEQ, no PPCG),
  several workers per device, `-opt` and energy-only calls with these paths.
- `GPU_MAX_HW_QUEUES=8` was used only for the race check; whether more hardware queues make the overlap faster was not
  measured.
- `rocm_fixed_point false` with F2 (bits not compared).
