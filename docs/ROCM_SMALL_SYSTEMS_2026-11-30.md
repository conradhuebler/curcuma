# ROCm on small systems, 2026-11-30

Fixed cost of a ROCm process (P7, F17) and the ROCm/CPU threshold table for GFN-FF MD on water clusters (F11). Measurement only.

- `b82edd05` (`feature/rocm-potential`, clean apart from `.claude/`); md5 `release/curcuma` 808717d087bc46c8ad1d26a41b8ed22e, plugin 442b096650f9c431a6c8962b9bc648aa.
- AMD Radeon RX 9060 XT (gfx1200, the only GPU, PCI runtime power management `auto`, autosuspend delay 5000 ms), ROCm 7.2.4,
  Linux 6.18.55, `-threads 10`. Measured 2026-11-30 20:50 to 21:45 CET, one process at a time, nothing else on the GPU.
- Wall time: `time.perf_counter()` around the subprocess; runtime PM state (`/sys/class/drm/card1/device/power/runtime_status`)
  read at the start of every run; medians with `statistics.median`. "Gap": time from the previous process's exit to the start.

## Part A: fixed cost per process

### Wall time against the gap, caffeine gfn2 `-sp -dump_gradient`, n = 5 per cell (s), after a run of the same command

| gap | `-gpu rocm` median (min..max) | PM state at start | `-gpu none` median (min..max) |
|---|---|---|---|
| 0 s | 1.317 (1.310..1.366) | active | 0.028 (0.028..0.028) |
| 1 s | 0.353 (0.349..0.358) | active | 0.035 (0.035..0.035) |
| 5 s | 0.346 (0.344..0.350) | active | 0.035 (0.030..0.035) |
| 20 s | 0.739 (0.733..0.744) | suspended | 0.035 (0.035..0.036) |

CPU control independent of the gap; the 20 ROCm gradient files are byte-identical (one md5), as are the 20 CPU files.

### Phases of a ROCm run, same command with `AMD_LOG_LEVEL=3`, n = 5 per cell (ms)
The phases are cut at the first and the last HIP runtime log line (microsecond time stamps on stderr). The banner is printed
at 10 ms in every case, so the first phase is plugin `dlopen`, HIP runtime initialisation and the wait described below.

| phase | gap 0 | gap 2.5 s | gap 25 s (suspended) |
|---|---|---|---|
| start to HIP runtime ready | 1021 (1007..1067) | 40 (40..41) | 407 (405..407) |
| GPU work (first to last HIP call: code objects, rocSOLVER, SCF, gradient) | 303 (301..306) | 304 (302..306) | 324 (323..325) |
| last HIP call to process exit | 20 (17..21) | 20 (17..21) | 17 (16..21) |
| wall | 1341 (1329..1391) | 363 (360..366) | 748 (745..753) |

A back-to-back run of 1.34 s therefore splits into about 10 ms process start, 30 ms plugin and runtime initialisation,
980 ms waiting (the difference between gap 0 and gap 2.5 s), 300 ms GPU work and 20 ms exit.

### Micro programs (hipcc, outside the repository), n = 5 per cell
`m_hip`: `hipInit`, `hipSetDevice`, `hipMalloc`, one kernel, `hipFree`. `hipInit` time (ms) against the gap after a GPU process:

| gap (s) | 0 | 0.25 | 0.5 | 0.75 | 1 | 2 | 4 | 7 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| `hipInit` median | 1034 | 792 | 541 | 293 | 34 | 10 | 10 | 10 | 375 |
| PM state | 4 of 5 active | active | active | active | active | active | active | 2 of 5 suspended | suspended |

Gap plus `hipInit` is 1.04 to 1.05 s for every gap below 1 s: the second process waits until about 1.04 s after the first one
exited. With rocBLAS and rocSOLVER (`m_blas`, gap 0, n = 3): `hipInit` 1022 to 1046 ms, `rocblas_create_handle` below 0.1 ms,
first `rocsolver_dsyevd` (n = 64) 28 ms, second 1.6 ms.

Predecessor varied, successor started at gap 0 with the card active (time of the successor's first phase, ms):

| predecessor | successor | median (min..max) |
|---|---|---|
| `/usr/bin/true` (no GPU) | `m_hip`: `hipInit` | 10 (10..376, the 376 ms run started suspended) |
| HIP program, normal exit | `m_hip`: `hipInit` | 1009 (1004..1043) |
| same with `hipDeviceReset()` before exit | `m_hip`: `hipInit` | 1028 (1026..1031) |
| same with `_exit(0)` (no runtime teardown) | `m_hip`: `hipInit` | 1037 (1034..1037) |
| HIP program, normal exit | `open("/dev/kfd")` alone | 1014 (1011..1017); `hsa_init` after it 10.8 ms |
| `open("/dev/kfd")` + `hsa_init` + `hsa_shut_down` | `m_hip`: `hipInit` | 1016 (1013..1018) |

### Cause

- Shown by the experiments: after any process that opened `/dev/kfd` exits, the next `open("/dev/kfd")` blocks until about
  1.04 s after that exit. The wait sits in the kernel driver (amdkfd), not in HIP, rocBLAS or curcuma: a process that only
  opens `/dev/kfd` and runs `hsa_init` causes it, a non-GPU predecessor does not, and how the predecessor ends (runtime teardown,
  `hipDeviceReset()`, `_exit`) does not change it. Which kernel code waits was not examined.
- H1 (teardown in curcuma): curcuma calls `hipDeviceReset()` only in the SIGINT/SIGTERM/SIGABRT handler
  (`src/core/energy_calculators/ff_methods/rocm/gfnff_rocm.hip:23-38`), not at a normal exit; in the micro program, adding it
  or skipping all teardown leaves the wait unchanged.
- H2 (clocks): ruled out as the cause of the 1 s. The slow (gap 0) and the fast (gap 1 to 5 s) cases both start with the card
  `active`; `rocm-smi --showclocks` on the active idle card: sclk 31 MHz, mclk 1124 MHz; on the suspended card it reads no clocks.
- Runtime suspend is a second, separate cost: after 5 s without a GPU process the card suspends, and the next run pays about
  370 ms resume inside `hipInit` (0.74 s instead of 0.35 s for caffeine).
- H3 (code objects, rocBLAS/rocSOLVER initialisation) and H4 (plugin `dlopen`) together fit in the 40 ms first phase and the
  300 ms GPU work of a warm run; they are not part of the 1 s. The first rocSOLVER call of a process costs about 28 ms (n = 64).
- The first-run effect in `ROCM_BASELINE_2026-11-30.md` fits this: 0.35 s matches a gap of 1 to 5 s, 0.76 s a gap above 5 s
  (its gaps were not recorded); its B1 outlier of 15.1 ms per step is about 1 s / 100 steps more than the other repetitions.
- Nothing in the repository causes or can remove the wait, so no code was changed and no switch exists.

### Workarounds

- Several structures in one process: `-sp` on a multi-structure file runs as one batch (`executeSinglePointBatch`,
  `src/main.cpp:1293`) and pays the wait once; its ROCm time per structure was not measured.
- Scripts that start many short ROCm processes: the wait is paid by every process that starts less than 1.04 s after the
  previous one exited, so sleeping in between does not save time; a pause above 5 s adds the resume cost.
- Timing measurements of ROCm runs must give every compared run the same predecessor and gap, otherwise differences of up to
  1 s per process (or 0.4 s resume) enter the result. The table in Part B starts each run 2.5 s after a GPU primer process.

## Part B: GFN-FF MD threshold table

- Structures: water clusters of 50, 100, 150, 200 and 267 molecules (150, 300, 450, 600, 801 atoms), built from
  `test_cases/structures/bulk/water216-box.sc-s1.xyz` (L = 18.625793445945 A from its manifest entry) replicated 2x2x2, keeping
  the whole molecules whose O is closest to the centre of the 2L cube; not relaxed, nfrag = N/3, not added to the library.
- Command: `curcuma -md waterN.xyz -method gfnff -gpu rocm -gpu_strict true -MaxTime T -dt 1 -no_bmt -threads 10`, T = 20 and
  120, ms per step = (t120 - t20) / 100 of the whole-process wall times. Configurations: (a) as given, (b) plus
  `-eeq_solver.eeq_ppcg_min_atoms 100`, (c) environment `CURCUMA_ROCM_SINGLE_STREAM=1`, (d) `-gpu none` instead of rocm.
- n = 5 repetitions, all sizes and configurations alternating inside each repetition. Every run started 2.5 s after a short GPU
  primer process (card active, no wait from Part A), all 200 runs started `active` and exited with 0.

| atoms | (a) standard | (b) ppcg from 100 | (c) single stream | (d) CPU |
|---|---|---|---|---|
| 150 | 0.62 (0.54..0.68) | 2.05 (2.01..2.10) | 0.60 (0.45..0.61) | 0.92 (0.87..0.97) |
| 300 | 1.21 (1.12..1.58) | 2.31 (2.27..2.39) | 1.10 (1.06..1.28) | 2.43 (2.34..2.72) |
| 450 | 1.64 (1.60..1.79) | 2.73 (2.65..2.78) | 1.66 (1.63..1.74) | 4.12 (4.01..4.14) |
| 600 | 2.79 (2.72..2.85) | 2.79 (2.77..2.83) | 3.08 (3.05..3.13) | 5.45 (5.43..5.50) |
| 801 | 3.29 (3.24..3.42) | 3.33 (3.27..3.38) | 3.56 (3.51..3.61) | 5.84 (5.76..5.88) |

ms per step, median (min..max), n = 5.

- Switches arrive: with `-verbosity 2` the 150-atom run reports `nfrag=50 >= 16 - routing to the exact CPU EEQ` in (a) and the
  device projected PCG in (b); at 600 and 801 atoms (a) already takes the device projected PCG (`ppcg (auto) [GPU ROCm, WP7-E]`),
  so (b) equals (a) there. Single stream is the default below 500 atoms, so (c) changes only 600 and 801 (slower by 0.29 and
  0.27 ms).
- Results: `-sp -dump_gradient` per size, max |dG| against (a): (b) 4.4e-13 (150), 1.5e-12 (300), 2.9e-12 (450), 0 (600, 801)
  Eh/A; (c) 0 at every size; (d) CPU at most 2.7e-14 Eh/A (max |G| 0.038 to 0.042). A 20-step MD with `-seed 1`: last Epot and
  Etot rows equal to the printed 6 decimals in (b), (c), (d) against (a), every size.
- CPU at 600 atoms, n = 3: `-threads 1` 15.25, `-threads 4` 6.85, `-threads 10` 5.34 ms per step.
- Break-even: ROCm (a) beats the CPU at every size, factor 1.5 at 150 atoms, 1.8 to 2.5 from 300 on; it lies below 150 atoms.
- Neither (b) nor (c) improves the 500 to 1000 atom zone: (b) is identical there and 1.1 to 1.4 ms slower below 500 atoms, (c)
  is 10 percent (600) and 8 percent (801) slower.
- These values do not reproduce `ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md:185` (water600 ROCm 2.44, CPU 2.09 ms): its water cuts
  are not recorded; the CPU here is 2.6 times slower at 600 atoms, so the structures probably differ (not checked).

## Conclusion

A ROCm process that starts within about 1.04 s after another GPU process exited waits until then in the kernel driver's
`/dev/kfd` open (about 980 ms of a 1.34 s caffeine run), and one starting after more than 5 s of idle pays about 370 ms of
runtime resume; neither is in curcuma's code. Without that wait a caffeine gfn2 `-sp` takes 0.35 s, of which about 300 ms is GPU
work against 0.03 s on the CPU, so short jobs belong in one process. For GFN-FF MD on water clusters ROCm beats the CPU from
150 atoms on, and neither `-eeq_solver.eeq_ppcg_min_atoms 100` nor `CURCUMA_ROCM_SINGLE_STREAM=1` helps between 500 and 1000 atoms.
