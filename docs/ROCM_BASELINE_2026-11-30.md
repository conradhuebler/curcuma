# ROCm baseline, 2026-11-30

Reference profile of the ROCm paths (GFN1/GFN2 phase profiler, GFN-FF MD) as base for later comparisons. Measurement only, no code change.

- Commit `c7f2d342` (branch `feature/rocm-potential`), working tree clean apart from untracked `.claude/`. The binary was built 10:36 on the day, before the commit (10:42), from this tree; its banner still prints `Git Commit Hash: 1a9bf31f` (value fixed at configure time).
- md5 `release/curcuma` 62c98250c94eb664c453e6635ee27745, `release/libcurcuma_rocm.so` 3a80e29f36aae3b9a40a17d152c1e446.
- Card AMD Radeon RX 9060 XT (gfx1200, device 0, the only GPU), CPU 10 threads, `-threads 10` in every run.
- Measured 2026-11-30 10:43 to 11:10 CET. Clocks: `rocm-smi --showclocks` on the idle card reports sclk 31 MHz, mclk 96 MHz, power state low, performance level auto, power cap 170 W. Clocks under load were not read.

## Method

All runs: one process at a time, fresh directory per run, `-no_bmt`, `-gpu rocm -gpu_strict true` (a CPU fallback would be an error; fallback count and non-zero exits are 0 in every cell). Medians are formed with a small Python script over the per-run records (`statistics.median`); min and max are the extremes of the n runs.

- A1: `curcuma -sp S.xyz -method M -gpu rocm -gpu_strict true -dump_gradient grad.txt -no_bmt -threads 10`. Wall time of the whole process (start, plugin load, device initialisation, exit) taken with `time.perf_counter()` around the subprocess; curcuma's own run time output has only whole seconds. n = 5 per cell, cells in sequence (5 runs of one cell, then the next). For caffeine and PR24 one warm-up run per cell was made first and discarded. Structures: caffeine `test_cases/structures/medium/caffeine.xyz`, PR24 `test_cases/MOR41-testset/PR24/mol.xyz` (charge 0, spin 0 as run by default), `bulk/peo201-chain.xyz`, `bulk/peo201-water500.xyz`.
- A2: same command with `CURCUMA_GPU_PROFILE=1`, n = 3 per cell. The profiler synchronises the stream per phase, so the phase sum is not the A1 wall time. Per phase the median over the 3 runs of its time and call count; the 8 most expensive top-level phases by median (indented sub-phases are inside their parent and left out). "sum" is the profiler's own sum row. Warm-up runs as in A1. The first eigensolver call of a process is part of its row (not separated).
- B1: `curcuma -md S.xyz -method gfnff -gpu rocm -gpu_strict true -MaxTime N -dt 1 -no_bmt -threads 10` with N = 20 and N = 120, ms per step = (t120 - t20) / 100 of the whole-process wall times, one pair per repetition. n = 5 repetitions, the four systems alternating inside every repetition (t20, t120 of one system, then the next system). Procedure and command as in the 13.10.2026 analysis document, whose step count is the same (increment of 100 steps).
- B2: the B1 command with `-MaxTime 40` under `rocprofv3 --kernel-trace --stats -f csv`, n = 3 per system (systems alternating), statistics file only. Every run has 41 force evaluations (calls of `k_dispersion_gather_uv`); time and calls are divided by 41, so one-time setup kernels are included. The `hemv` rows are the rocBLAS EEQ matrix-vector products, split by the float or double template argument.
- Systems of B: peo201-chain (1410 atoms), peo201-water500 (2910), urea400-water1000 (6200), peo201x2-water1500.gfnff-min (7320), all in `test_cases/structures/bulk/`.

## A1: wall time of `-sp` with gradient, seconds

| system | atoms | method | median | min | max | distinct gradient files (md5, of 5) | fallback or error |
|---|---|---|---|---|---|---|---|
| caffeine | 24 | gfn2 | 1.35 | 1.34 | 1.41 | 1 | 0 |
| caffeine | 24 | gfn1 | 1.34 | 1.34 | 1.41 | 1 | 0 |
| PR24 | 120 | gfn2 | 2.11 | 2.05 | 2.11 | 1 | 0 |
| PR24 | 120 | gfn1 | 1.66 | 1.66 | 1.66 | 1 | 0 |
| peo201-chain | 1410 | gfn2 | 10.50 | 10.48 | 10.70 | 1 | 0 |
| peo201-chain | 1410 | gfn1 | 14.35 | 14.33 | 14.39 | 1 | 0 |
| peo201-water500 | 2910 | gfn2 | 53.16 | 53.13 | 53.26 | 1 | 0 |

Gradient dumps of the 5 runs of a cell are byte-identical (1 distinct md5 each). peo201-water500 gfn1 was not measured (plan).

Run-to-run state effect on small runs (cause not examined): the first caffeine gfn2 run of a series after an idle pause took 0.35 to 0.36 s (3 series) or 0.76 s (after a pause of 20 s or more, 3 runs), while runs started back-to-back took 1.34 to 1.41 s (n = 20 over 3 series). The A1 caffeine cells are the back-to-back value; the isolated value is about 0.35 s. PR24 showed no such difference (warm-up 2.05 s, A1 2.05 to 2.11 s).

## A2: phase profile, `CURCUMA_GPU_PROFILE=1`, n = 3 (time in ms)

| cell | phase | median | min..max | calls |
|---|---|---|---|---|
| caffeine gfn2 | eig FP32: ssygvd | 149.7 | 147.5..151.9 | 2 |
| caffeine gfn2 | scf: potential (D4 dE/dq, gamma, multipole) | 38.3 | 35.9..39.9 | 12 |
| caffeine gfn2 | eig FP32: pseudo step | 19.1 | 18.8..19.3 | 6 |
| caffeine gfn2 | eig FP64: sygvd | 16.7 | 16.7..16.8 | 4 |
| caffeine gfn2 | integrals: CN + self-energies | 8.4 | 8.2..9.3 | 1 |
| caffeine gfn2 | scf: dq + Broyden | 4.7 | 4.6..4.9 | 12 |
| caffeine gfn2 | EEQ: charges | 4.3 | 4.2..4.3 | 1 |
| caffeine gfn2 | integrals: Cholesky of S | 2.5 | 2.4..2.5 | 1 |
| caffeine gfn2 | **sum of all phases** | 258 | 255..259 | |
| caffeine gfn1 | eig FP32: ssygvd | 153.9 | 152.1..155.2 | 3 |
| caffeine gfn1 | scf: potential (gamma, third order) | 38.1 | 35.9..38.4 | 10 |
| caffeine gfn1 | eig FP32: pseudo step | 18.6 | 18.3..18.7 | 4 |
| caffeine gfn1 | eig FP64: sygvd | 15.4 | 15.4..15.4 | 3 |
| caffeine gfn1 | integrals: CN + self-energies | 8.3 | 8.2..8.4 | 1 |
| caffeine gfn1 | EEQ: charges | 4.2 | 4.2..4.2 | 1 |
| caffeine gfn1 | scf: dq + Broyden | 3.9 | 3.8..3.9 | 10 |
| caffeine gfn1 | integrals: overlap + H0 | 3.1 | 3.1..3.1 | 1 |
| caffeine gfn1 | **sum of all phases** | 253 | 253..254 | |
| PR24 gfn2 | eig FP64: sygvd | 560.5 | 559.9..561.4 | 22 |
| PR24 gfn2 | eig FP32: ssygvd | 180.6 | 180.2..180.7 | 4 |
| PR24 gfn2 | integrals: Cholesky of S | 77.4 | 76.7..77.5 | 1 |
| PR24 gfn2 | scf: potential (D4 dE/dq, gamma, multipole) | 38.6 | 38.6..38.9 | 26 |
| PR24 gfn2 | grad: H0/Pulay + CN on-site + repulsion | 19.6 | 18.4..20.5 | 1 |
| PR24 gfn2 | scf: dq + Broyden | 14.8 | 14.0..15.2 | 26 |
| PR24 gfn2 | scf: charges + multipole moments | 12.9 | 12.8..12.9 | 26 |
| PR24 gfn2 | integrals: multipole | 10.5 | 10.2..11.4 | 1 |
| PR24 gfn2 | **sum of all phases** | 961 | 958..964 | |
| PR24 gfn1 | eig FP32: ssygvd | 253.8 | 252.6..255.9 | 6 |
| PR24 gfn1 | eig FP64: sygvd | 103.6 | 103.6..104.5 | 3 |
| PR24 gfn1 | integrals: Cholesky of S | 76.8 | 76.4..77.0 | 1 |
| PR24 gfn1 | scf: potential (gamma, third order) | 30.9 | 30.8..32.2 | 15 |
| PR24 gfn1 | integrals: overlap + H0 | 27.9 | 27.9..28.0 | 1 |
| PR24 gfn1 | eig FP32: pseudo step | 27.8 | 27.5..28.0 | 6 |
| PR24 gfn1 | grad: H0/Pulay + CN on-site + repulsion | 14.0 | 13.5..14.0 | 1 |
| PR24 gfn1 | integrals: CN + self-energies | 8.3 | 8.2..8.4 | 1 |
| PR24 gfn1 | **sum of all phases** | 564 | 564..570 | |
| peo201-chain gfn2 | eig FP64: sygvd | 5298.5 | 5297.4..5298.6 | 4 |
| peo201-chain gfn2 | scf: density P + populations | 1013.5 | 1012.5..1013.8 | 11 |
| peo201-chain gfn2 | eig FP32: ssygvd | 834.5 | 833.9..835.4 | 2 |
| peo201-chain gfn2 | integrals: overlap + H0 | 463.3 | 462.3..463.4 | 1 |
| peo201-chain gfn2 | post-SCF: D4 (pairs, ATM) | 353.8 | 352.8..361.2 | 1 |
| peo201-chain gfn2 | grad: H0/Pulay + CN on-site + repulsion | 279.1 | 278.4..279.9 | 1 |
| peo201-chain gfn2 | eig FP32: pseudo step | 254.8 | 254.4..254.9 | 5 |
| peo201-chain gfn2 | integrals: multipole | 154.8 | 154.0..154.8 | 1 |
| peo201-chain gfn2 | **sum of all phases** | 9296 | 9291..9304 | |
| peo201-chain gfn1 | eig FP64: sygvd | 7156.7 | 7154.4..7160.1 | 3 |
| peo201-chain gfn1 | eig FP32: ssygvd | 2004.3 | 2004.2..2005.2 | 3 |
| peo201-chain gfn1 | integrals: overlap + H0 | 1543.9 | 1543.9..1550.8 | 1 |
| peo201-chain gfn1 | scf: density P + populations | 1263.1 | 1262.9..1264.5 | 9 |
| peo201-chain gfn1 | grad: H0/Pulay + CN on-site + repulsion | 358.7 | 357.5..358.8 | 1 |
| peo201-chain gfn1 | eig FP32: pseudo step | 258.8 | 257.8..259.4 | 3 |
| peo201-chain gfn1 | integrals: Cholesky of S | 187.8 | 186.6..187.9 | 1 |
| peo201-chain gfn1 | grad: W (energy-weighted density) | 148.4 | 148.4..148.4 | 1 |
| peo201-chain gfn1 | **sum of all phases** | 13133 | 13130..13138 | |
| peo201-water500 gfn2 | eig FP64: sygvd | 31794.0 | 31793.0..31797.0 | 4 |
| peo201-water500 gfn2 | scf: density P + populations | 7699.1 | 7697.1..7702.3 | 11 |
| peo201-water500 gfn2 | eig FP32: ssygvd | 3960.2 | 3960.2..3961.2 | 2 |
| peo201-water500 gfn2 | integrals: overlap + H0 | 2765.6 | 2762.3..2766.0 | 1 |
| peo201-water500 gfn2 | eig FP32: pseudo step | 1358.6 | 1358.4..1358.6 | 5 |
| peo201-water500 gfn2 | grad: H0/Pulay + CN on-site + repulsion | 997.0 | 996.9..997.7 | 1 |
| peo201-water500 gfn2 | grad: W (energy-weighted density) | 692.6 | 692.3..693.3 | 1 |
| peo201-water500 gfn2 | integrals: multipole | 574.4 | 574.4..574.5 | 1 |
| peo201-water500 gfn2 | **sum of all phases** | 51997 | 51986..52001 | |

## B1: GFN-FF MD, ms per step on ROCm, n = 5

| system | atoms | n | median | min | max | single values |
|---|---|---|---|---|---|---|
| peo201-chain | 1410 | 5 | 5.21 | 4.89 | 15.08 | 15.1, 5.4, 4.9, 5.2, 5.0 |
| peo201-water500 | 2910 | 5 | 10.06 | 9.86 | 10.85 | 10.8, 10.1, 9.9, 10.0, 10.4 |
| urea400-water1000 | 6200 | 5 | 38.71 | 38.43 | 39.05 | 38.7, 38.8, 38.4, 39.0, 38.6 |
| peo201x2-water1500.gfnff-min | 7320 | 5 | 37.42 | 37.21 | 37.80 | 37.4, 37.2, 37.5, 37.8, 37.2 |
| peo201-chain, second batch | 1410 | 5 | 5.34 | 5.32 | 10.80 | 10.8, 5.4, 5.3, 5.3, 5.3 |

The first repetition of peo201-chain (15.1 ms) is the first-run effect described under A1: its t20 run took 0.34 s against 1.31 s in the repetitions after it, which inflates the difference. A spread above 20 percent therefore occurred in this cell; it was repeated once with n = 5 (second batch, again with a 10.8 ms first value from the same effect). Excluding the first repetition the cell is 4.9 to 5.4 ms (n = 4, first batch) and 5.32 to 5.41 ms (n = 4, second batch). All other cells spread 2 to 10 percent.

## B2: kernel time per force evaluation on ROCm, n = 3 (ms)

| system | kernel | median | min..max | calls per evaluation |
|---|---|---|---|---|
| peo201-chain | k_dispersion_gather_uv | 0.76 | 0.76..1.28 | 1.0 |
| peo201-chain | k_coulomb_tiles_hip<32, 16> | 0.58 | 0.58..0.96 | 1.0 |
| peo201-chain | rocblas hemv lower, fp32 | 0.42 | 0.42..0.62 | 13.6 |
| peo201-chain | k_frag_sum_seg_hip | 0.30 | 0.30..0.40 | 32.2 |
| peo201-chain | k_repulsion_gather | 0.30 | 0.30..0.49 | 1.0 |
| peo201-chain | k_li_blocks_hip | 0.27 | 0.21..0.44 | 0.9 |
| peo201-chain | k_eeq_build_matrix_hip | 0.21 | 0.21..0.35 | 1.0 |
| peo201-chain | rocblas hemv lower, fp64 | 0.18 | 0.18..0.28 | 3.1 |
| peo201-chain | k_li_csr_spmv_hip | 0.13 | 0.13..0.19 | 13.6 |
| peo201-chain | __amd_rocclr_copyBuffer | 0.09 | 0.09..0.11 | 40.5 |
| peo201-chain | **all kernels** | 4.39 | 4.30..6.72 | |
| peo201-water500 | k_dispersion_gather_uv | 2.33 | 2.32..2.34 | 1.0 |
| peo201-water500 | k_coulomb_tiles_hip<128, 128> | 1.83 | 1.82..1.85 | 1.0 |
| peo201-water500 | rocblas hemv lower, fp32 | 1.00 | 0.99..1.00 | 14.6 |
| peo201-water500 | rocblas hemv lower, fp64 | 0.61 | 0.60..0.62 | 3.6 |
| peo201-water500 | k_eeq_build_matrix_hip | 0.58 | 0.58..0.58 | 1.0 |
| peo201-water500 | k_repulsion_gather | 0.45 | 0.45..0.46 | 1.0 |
| peo201-water500 | k_li_blocks_hip | 0.39 | 0.38..0.47 | 1.3 |
| peo201-water500 | k_frag_sum_seg_hip | 0.33 | 0.32..0.33 | 34.9 |
| peo201-water500 | rocblas_hemvn_kernel_lower_block_sum | 0.15 | 0.15..0.15 | 18.3 |
| peo201-water500 | k_li_csr_spmv_hip | 0.14 | 0.14..0.14 | 14.6 |
| peo201-water500 | **all kernels** | 9.59 | 9.52..9.64 | |
| urea400-water1000 | k_dispersion_gather_uv | 11.61 | 11.54..11.62 | 1.0 |
| urea400-water1000 | k_coulomb_tiles_hip<128, 128> | 8.24 | 8.22..8.24 | 1.0 |
| urea400-water1000 | rocblas hemv lower, fp32 | 3.45 | 3.44..3.49 | 11.4 |
| urea400-water1000 | k_hbonds | 2.96 | 2.91..3.00 | 1.0 |
| urea400-water1000 | rocblas hemv lower, fp64 | 2.37 | 2.37..2.37 | 3.9 |
| urea400-water1000 | k_eeq_build_matrix_hip | 2.17 | 2.17..2.17 | 1.0 |
| urea400-water1000 | k_repulsion_gather | 1.74 | 1.74..1.78 | 1.0 |
| urea400-water1000 | k_li_blocks_hip | 1.72 | 1.72..1.72 | 1.7 |
| urea400-water1000 | k_hb_alpha_chainrule | 0.99 | 0.96..1.01 | 1.0 |
| urea400-water1000 | k_hb_detect_rows | 0.57 | 0.56..0.57 | 0.1 |
| urea400-water1000 | **all kernels** | 41.40 | 41.38..41.49 | |
| peo201x2-water1500 | k_coulomb_tiles_hip<128, 128> | 10.06 | 10.06..10.08 | 1.0 |
| peo201x2-water1500 | k_dispersion_gather_uv | 7.31 | 7.28..7.32 | 1.0 |
| peo201x2-water1500 | rocblas hemv lower, fp32 | 6.46 | 6.41..6.49 | 15.9 |
| peo201x2-water1500 | rocblas hemv lower, fp64 | 3.24 | 3.22..3.24 | 3.9 |
| peo201x2-water1500 | k_eeq_build_matrix_hip | 2.71 | 2.70..2.71 | 1.0 |
| peo201x2-water1500 | k_repulsion_gather | 1.05 | 1.05..1.05 | 1.0 |
| peo201x2-water1500 | k_li_blocks_hip | 0.83 | 0.83..0.84 | 1.4 |
| peo201x2-water1500 | k_generate_cn_pairs_count | 0.61 | 0.61..0.63 | 0.1 |
| peo201x2-water1500 | k_generate_cn_pairs_write | 0.61 | 0.60..0.61 | 0.1 |
| peo201x2-water1500 | rocblas_hemvn_kernel_lower_block_sum | 0.43 | 0.43..0.43 | 19.8 |
| peo201x2-water1500 | **all kernels** | 37.20 | 37.13..37.26 | |

## Comparison with the October numbers

State: the October figures are those in `docs/ROCM_PERFORMANCE_ANALYSIS_2026-10-13.md` and are from before WP9 and WP10. The binary and plugin of that time are not available; the comparison is of numbers in a document, with possible differences in thread count and run details.

| quantity | October (document) | now |
|---|---|---|
| 7320 atoms, ms per step | 38.3 (author, 3 alternating runs) | 37.42 (n = 5, 37.21 to 37.80) |
| 6200 atoms, ms per step | 50.6 (author, 3 runs) | 38.71 (n = 5, 38.43 to 39.05) |
| 2910 atoms, ms per step | 12.9 (subagent, 3 runs) | 10.06 (n = 5, 9.86 to 10.85) |
| 1410 atoms, ms per step | 5.93 (subagent, 3 runs) | 5.21 / 5.34 (n = 5 each, first run after idle 15.1 / 10.8) |
| 7320 atoms, Coulomb kernel | 9.75 | 10.06 |
| 7320 atoms, dispersion kernel | 7.44 | 7.31 |
| 7320 atoms, repulsion kernel | 1.33 | 1.05 |
| 7320 atoms, EEQ GPU time (hemv + matrix build) | 13.3 | 12.41 (6.46 + 3.24 + 2.71) |
| 6200 atoms, `k_hbonds` | 3.18 | 2.96 |
| 6200 atoms, repulsion kernel | 1.66 | 1.74 |
| caffeine gfn2 `-sp`, wall s | 1.37 (`PERFORMANCE_TABLE.md`) | 1.35 |
| peo201-chain gfn2 `-sp`, wall s | 12.52 (`PERFORMANCE_TABLE.md`) | 10.50 |
| peo201-water500 gfn2 `-sp`, wall s | 68.24 (`PERFORMANCE_TABLE.md`, n = 3) | 53.16 |

At 7320 atoms the summed kernel time per evaluation (37.20 ms) is close to the step time (37.42 ms); the step time under rocprofv3 was not measured. The `PERFORMANCE_TABLE.md` block is an earlier state of the ROCm GFN code (before the resident loop of 24./25.10.2026) and not from this day.

## Deviations from the plan

- No `/usr/bin/time` on the machine; wall time from `time.perf_counter()` around the subprocess.
- `-dump_gradient` takes a file path (`grad.txt`), the format of GRADIENT_VALIDATION.md was not needed; the files were only compared by md5.
- The systems at 1410 and 2910 atoms are identified by atom count with peo201-chain and peo201-water500; the October document names only the 6200 and 7320 systems.
- Warm-up runs only for caffeine and PR24 as planned; the first-run effect above was found only afterwards and affects caffeine (A1) and peo201-chain (B1).
- A2 and B2 used n = 3 as planned; the spread of the A2 phase sum is below 1 percent in every cell, B2 below 1 percent except peo201-chain (up to 56 percent between runs, kernel times below 1.3 ms; 1410 atoms).
- B1: no ROCm run with the profiler active, B2 step times were not taken from the profiled runs.
- Raw logs and per-run records are in the scratchpad of the session (not a permanent record); the tables above are the record.

Cause of the first-run effect described above (found later, docs/ROCM_SMALL_SYSTEMS_2026-11-30.md): after a process that
used the GPU exits, the next process blocks in `open("/dev/kfd")` until about 1.04 s after that exit. Runs that follow
each other immediately pay up to that second; the first run after a pause does not (it pays about 0.37 s when the card
has runtime-suspended after 5 s of idle). The `ms per step` values of B1 contain this second in the t20 and t120 runs
alike, so their difference is not affected, except where the first repetition after a pause is part of the series.
