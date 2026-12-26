# ROCm SCF control: FP32 to FP64 switch point and FP64 pseudo-diagonalisation, 2026-11-30

Measurement of work package P2 (`docs/ROCM_POTENTIAL_REVIEW_2026-11.md`, section 3.3) on the native GFN1/GFN2 ROCm path. Measurement only, no code change.

- Commit `c7f2d342` (branch `feature/rocm-potential`); HEAD during the runs was `1e824c91` (a documentation commit on top). Working tree clean apart from untracked `.claude/`.
- Binary built before `c7f2d342` (as in `ROCM_BASELINE_2026-11-30.md`): md5 `release/curcuma` 62c98250c94eb664c453e6635ee27745, `release/libcurcuma_rocm.so` 3a80e29f36aae3b9a40a17d152c1e446 (both re-checked after the runs).
- RX 9060 XT (gfx1200, the only GPU), `-threads 10`, 2026-11-30 about 11:00 to 11:38 CET. One process at a time.
- Status: AI-generated measurement; the flag `-scf_pseudo_diag_fp64` is marked "Experimental" in its own help text.

## Method

- Factors: `-scf_fp32_threshold` in {default (flag omitted), `1e-4`, `2e-5`} times `-scf_pseudo_diag_fp64` in {default false (flag omitted), `true`}. Cells: 1 = (1e-3, off), 2 = (1e-3, on), 3 = (1e-4, off), 4 = (1e-4, on), 5 = (2e-5, off), 6 = (2e-5, on). Flags are passed as separate tokens (`-scf_fp32_threshold 1e-4`, `-scf_pseudo_diag_fp64 true`).
- Timed run: `curcuma -sp in.xyz -method M -gpu rocm -gpu_strict true -dump_gradient grad.txt -no_bmt -threads 10 [flags]`, fresh directory per run, default verbosity, wall time of the whole process from `time.perf_counter()`. Systems: `test_cases/structures/bulk/peo201-chain.xyz` (1410 atoms, gfn2 and gfn1), `bulk/peo201-water500.xyz` (2910, gfn2), `test_cases/MOR41-testset/PR24/mol.xyz` (120, gfn2), `structures/medium/caffeine.xyz` (24, gfn2).
- Schedule: n = 3 per cell and system, in the order cell 1..6, repeated three times (round robin); inside a cell water500, chain gfn2, chain gfn1, PR24, caffeine in this order. Three discarded warm-up processes first (PR24, caffeine, caffeine); after that every process followed the previous one immediately, so caffeine always ran directly after PR24 (the back-to-back state of the baseline, A1: 1.34 to 1.41 s). water500 was run with n = 3 (about 12 minutes in total); no cell spread above 10 percent, so no n = 5 repeat (largest spread: caffeine cell 6, 7.3 percent, steps of 0.05 s in the timer; the second largest 4.7 percent).
- Profile runs: one run per cell and system with `CURCUMA_GPU_PROFILE=1 -verbosity 3` (iteration table with t/ms, phase table). Their times are not used.
- CPU reference: `-gpu none -threads 10 -dump_gradient`, same method, n = 1 per system (CPU wall: water500 119.8 s, chain gfn2 15.8 s, chain gfn1 20.0 s, PR24 0.3 s, caffeine below 0.1 s).
- Accuracy: energy and gradient (Eh and Eh/Angstrom, 15 digits) from `-dump_gradient`; max |dE| and max over all Cartesian components |dG|, against the CPU reference and against the cell 1 run 0 of the same GPU, worst case over the 3 runs of the cell. The three gradient files of one cell are byte-identical in every cell and system (1 distinct md5 each).
- 196 recorded processes, none with a non-zero exit, none with the word "fallback" in its log (`-gpu_strict true` makes a fallback an error). Default-cell medians agree with the baseline A1 (chain gfn2 10.49 vs 10.50 s, chain gfn1 14.36 vs 14.35, water500 53.16 vs 53.16, PR24 2.07 vs 2.11, caffeine 1.37 vs 1.35).

## Time per cell, seconds (speedup = median of cell 1 / median of the cell)

| system | method | cell | n | median s | min | max | speedup | SCF iterations |
|---|---|---|---|---|---|---|---|---|
| water500 | gfn2 | 1 (1e-3, off) | 3 | 53.16 | 53.15 | 53.33 | 1.00 | 11 |
| water500 | gfn2 | 2 (1e-3, on) | 3 | 38.62 | 38.58 | 38.67 | 1.38 | 11 |
| water500 | gfn2 | 3 (1e-4, off) | 3 | 30.14 | 30.09 | 30.14 | 1.76 | 11 |
| water500 | gfn2 | 4 (1e-4, on) | 3 | 27.69 | 27.67 | 27.72 | 1.92 | 11 |
| water500 | gfn2 | 5 (2e-5, off) | 3 | 31.27 | 31.23 | 31.29 | 1.70 | 12 |
| water500 | gfn2 | 6 (2e-5, on) | 3 | 28.76 | 28.74 | 28.78 | 1.85 | 12 |
| chain | gfn2 | 1 (1e-3, off) | 3 | 10.49 | 10.49 | 10.51 | 1.00 | 11 |
| chain | gfn2 | 2 (1e-3, on) | 3 | 7.75 | 7.74 | 7.80 | 1.35 | 11 |
| chain | gfn2 | 3 (1e-4, off) | 3 | 7.99 | 7.99 | 8.00 | 1.31 | 11 |
| chain | gfn2 | 4 (1e-4, on) | 3 | 6.74 | 6.73 | 6.79 | 1.56 | 11 |
| chain | gfn2 | 5 (2e-5, off) | 3 | 6.89 | 6.89 | 6.89 | 1.52 | 12 |
| chain | gfn2 | 6 (2e-5, on) | 3 | 6.38 | 6.33 | 6.39 | 1.64 | 12 |
| chain | gfn1 | 1 (1e-3, off) | 3 | 14.36 | 14.36 | 14.37 | 1.00 | 9 |
| chain | gfn1 | 2 (1e-3, on) | 3 | 10.81 | 10.81 | 10.84 | 1.33 | 9 |
| chain | gfn1 | 3 (1e-4, off) | 3 | 9.80 | 9.79 | 9.84 | 1.47 | 9 |
| chain | gfn1 | 4 (1e-4, on) | 3 | 8.84 | 8.79 | 8.85 | 1.63 | 9 |
| chain | gfn1 | 5 (2e-5, off) | 3 | 10.10 | 10.09 | 10.11 | 1.42 | 10 |
| chain | gfn1 | 6 (2e-5, on) | 3 | 9.20 | 9.19 | 9.24 | 1.56 | 10 |
| PR24 | gfn2 | 1 (1e-3, off) | 3 | 2.07 | 2.02 | 2.12 | 1.00 | 26 |
| PR24 | gfn2 | 2 (1e-3, on) | 3 | 1.67 | 1.67 | 1.67 | 1.24 | 25 |
| PR24 | gfn2 | 3 (1e-4, off) | 3 | 2.02 | 2.02 | 2.07 | 1.03 | 26 |
| PR24 | gfn2 | 4 (1e-4, on) | 3 | 1.67 | 1.67 | 1.72 | 1.24 | 25 |
| PR24 | gfn2 | 5 (2e-5, off) | 3 | 2.07 | 2.02 | 2.07 | 1.00 | 26 |
| PR24 | gfn2 | 6 (2e-5, on) | 3 | 1.72 | 1.67 | 1.72 | 1.20 | 25 |
| caffeine | gfn2 | 1 (1e-3, off) | 3 | 1.37 | 1.37 | 1.37 | 1.00 | 12 |
| caffeine | gfn2 | 2 (1e-3, on) | 3 | 1.37 | 1.37 | 1.37 | 1.00 | 12 |
| caffeine | gfn2 | 3 (1e-4, off) | 3 | 1.37 | 1.37 | 1.37 | 1.00 | 12 |
| caffeine | gfn2 | 4 (1e-4, on) | 3 | 1.37 | 1.32 | 1.37 | 1.00 | 12 |
| caffeine | gfn2 | 5 (2e-5, off) | 3 | 1.37 | 1.32 | 1.37 | 1.00 | 13 |
| caffeine | gfn2 | 6 (2e-5, on) | 3 | 1.37 | 1.32 | 1.42 | 1.00 | 13 |

## Accuracy

Each entry: max |dE| in Eh / max |dG| in Eh/Angstrom, worst of the 3 runs.

### Against the CPU reference

| system | method | c1 | c2 | c3 | c4 | c5 | c6 |
|---|---|---|---|---|---|---|---|
| water500 | gfn2 | 1.1e-09 / 8.2e-06 | 1.1e-09 / 8.0e-06 | 8.9e-10 / 2.2e-05 | 6.6e-10 / 8.0e-06 | 1.3e-09 / 2.2e-05 | 1.1e-09 / 7.9e-06 |
| chain | gfn2 | 5.5e-12 / 9.7e-07 | 7.7e-12 / 1.8e-06 | 7.3e-12 / 2.7e-06 | 5.0e-12 / 1.9e-06 | 1.9e-10 / 8.3e-06 | 2.0e-11 / 1.9e-06 |
| chain | gfn1 | 9.2e-11 / 2.8e-06 | 8.8e-11 / 6.7e-06 | 5.3e-11 / 5.2e-06 | 2.9e-10 / 6.6e-06 | 1.3e-10 / 5.1e-06 | 1.1e-10 / 6.7e-06 |
| PR24 | gfn2 | 2.6e-13 / 1.5e-10 | 5.8e-11 / 1.0e-06 | 2.6e-13 / 1.5e-10 | 5.8e-11 / 1.0e-06 | 2.6e-13 / 1.5e-10 | 5.8e-11 / 1.0e-06 |
| caffeine | gfn2 | 3.3e-11 / 5.4e-06 | 2.8e-11 / 3.5e-06 | 3.4e-11 / 4.3e-06 | 3.3e-11 / 3.3e-06 | 2.7e-11 / 3.8e-06 | 2.7e-11 / 2.4e-06 |

### Against the default cell (cell 1, run 0) of the same GPU

| system | method | c2 | c3 | c4 | c5 | c6 |
|---|---|---|---|---|---|---|
| water500 | gfn2 | 1.3e-11 / 2.1e-06 | 2.5e-10 / 1.4e-05 | 4.8e-10 / 2.1e-06 | 1.7e-10 / 1.4e-05 | 4.0e-11 / 2.2e-06 |
| chain | gfn2 | 1.3e-11 / 1.6e-06 | 1.3e-11 / 3.2e-06 | 1.0e-11 / 1.6e-06 | 1.9e-10 / 8.9e-06 | 1.5e-11 / 1.9e-06 |
| chain | gfn1 | 4.1e-12 / 4.3e-06 | 1.5e-10 / 7.9e-06 | 3.9e-10 / 4.3e-06 | 3.8e-11 / 7.4e-06 | 2.0e-10 / 4.3e-06 |
| PR24 | gfn2 | 5.8e-11 / 1.0e-06 | 0.0e+00 / 0.0e+00 | 5.8e-11 / 1.0e-06 | 0.0e+00 / 0.0e+00 | 5.8e-11 / 1.0e-06 |
| caffeine | gfn2 | 5.1e-12 / 5.5e-06 | 3.8e-13 / 1.3e-06 | 1.4e-13 / 5.4e-06 | 6.1e-11 / 7.5e-06 | 6.0e-11 / 6.1e-06 |

Worst case over the five system/method pairs (largest entry of a column): vs CPU, cell 1 dE 1.1e-9 / dG 8.2e-6; cell 2 1.1e-9 / 8.0e-6; cell 3 8.9e-10 / 2.2e-5; cell 4 6.6e-10 / 8.0e-6; cell 5 1.3e-9 / 2.2e-5; cell 6 1.1e-9 / 8.0e-6. Largest dG always in water500 gfn2. Vs default: cell 2 5.8e-11 / 5.5e-6; cell 3 2.5e-10 / 1.4e-5; cell 4 4.8e-10 / 5.4e-6; cell 5 1.9e-10 / 1.4e-5; cell 6 2.0e-10 / 6.1e-6.

Observations: gradient differences against CPU are at the 1e-6 to 1e-5 level in every cell. Cells with the switch at 1e-4 or 2e-5 and the FP32 pseudo step only (3, 5) raise the worst dG against CPU about 2.7 times in water500; the FP64 pseudo step (cells 4, 6) brings it back to the default level there. On PR24 (no FP32 pseudo step, cell 1 identical to CPU to 1.5e-10) the FP64 pseudo step raises dG to 1.0e-6 and dE to 5.8e-11 in cells 2, 4, 6.

## Evidence that the switches arrive

Source lines: `xtb_hip_method.cpp:1214-1215` reads `scf_pseudo_diag` (ROCm default true) and `scf_pseudo_diag_fp64` (default false); `xtb_native.cpp:1458-1459` applies the device switch point only when `m_scf_fp32_threshold_device > 0`, which only `xtb_gpu_method.cpp:1205-1206` sets (not traced whether the ROCm path reaches it; the measured default switch is at 1e-3, see below).

- Threshold: step time in the verbosity-3 iteration table jumps from FP32 level to FP64 level at the iteration after the first max|dq| below the threshold. Iteration index of the first FP64-level step (full solve cells 1, 3, 5): chain gfn2 7 / 9 / 11, chain gfn1 6 / 8 / 9, water500 7 / 10 / 11, caffeine 8 / 11 / 12 (step time 1 ms to 5 ms), as predicted by the max|dq| column (chain gfn2: 6.6e-4 at iteration 6, 9.0e-5 at 8, 1.6e-5 at 10 are the first values below 1e-3, 1e-4, 2e-5). The default (flag omitted) switches at 1e-3: the ROCm path does not use the CUDA device default max(1e-5, convergence limit). Water500 step times (ms): FP32 1060, FP64 8700 (full) or 4700 (FP64 pseudo).
- FP64 pseudo step: the log shows the config echo `{"scf_pseudo_diag_fp64":true}` and the line "ROCm pseudo-diagonalisation on the resident loop: FP32 and FP64 steps" in every cell 2, 4, 6 run, and in none of the cells 1, 3, 5 (checked in all 30 profile logs). The phase table has the row `eig FP64: pseudo step` with calls only in cells 2, 4, 6 (table below), and the "steps taken" line is 9/9/10 (water500 cells 2/4/6) against 5/8/9 in cells 1/3/5. Per call: water500 FP64 full solve 7940 ms, FP64 pseudo step 3925 ms (2.0 times); chain gfn2 1324 vs 598 ms (2.2); PR24 24.1 vs 3.5 ms (6.8).
- Threshold on PR24: no effect. Cells 1, 3, 5 give byte-identical gradient files, 26 iterations, 4 FP32 full solves and 22 FP64 full solves. The verbosity-3 log of cell 1 has "SCF: FP32 phase stalled at max|dq| = 2.22e+00 (>= scf_fp32_threshold 1.0e-03); continuing in FP64": the FP32 phase ends by the stall rule at iteration 4, long before any of the three switch points. The flag arrives (it is echoed) but this system never reaches it.
- Threshold on caffeine: the flag arrives (FP64 full solves 4, 1, 1 in cells 1, 3, 5) but wall time does not change (1.37 s in all cells), the run is dominated by process start, plugin load and integrals (profile phase sum 240 to 255 ms of 1370 ms).

## Phase profile, one run per cell (calls / ms; `CURCUMA_GPU_PROFILE=1`)

| system | method | cell | FP32 ssygvd | FP32 pseudo | FP64 sygvd | FP64 pseudo | density P |
|---|---|---|---|---|---|---|---|
| water500 | gfn2 | 1 | 2 / 3952 | 5 / 1344 | 4 / 31729 | 0 | 11 / 7676 |
| water500 | gfn2 | 2 | 2 / 3955 | 5 / 1352 | 0 | 4 / 15688 | 11 / 7690 |
| water500 | gfn2 | 3 | 2 / 3954 | 8 / 2151 | 1 / 7941 | 0 | 11 / 7734 |
| water500 | gfn2 | 4 | 2 / 3954 | 8 / 2152 | 0 | 1 / 3927 | 11 / 7717 |
| water500 | gfn2 | 5 | 2 / 3954 | 9 / 2420 | 1 / 7941 | 0 | 12 / 8419 |
| water500 | gfn2 | 6 | 2 / 3955 | 9 / 2426 | 0 | 1 / 3933 | 12 / 8442 |
| chain | gfn2 | 1 | 2 / 832 | 5 / 255 | 4 / 5295 | 0 | 11 / 1009 |
| chain | gfn2 | 2 | 2 / 831 | 5 / 254 | 0 | 4 / 2392 | 11 / 1016 |
| chain | gfn2 | 3 | 2 / 831 | 7 / 355 | 2 / 2675 | 0 | 11 / 1021 |
| chain | gfn2 | 4 | 2 / 831 | 7 / 355 | 0 | 2 / 1214 | 11 / 1023 |
| chain | gfn2 | 5 | 2 / 831 | 9 / 458 | 1 / 1362 | 0 | 12 / 1122 |
| chain | gfn2 | 6 | 2 / 833 | 9 / 458 | 0 | 1 / 622 | 12 / 1127 |
| chain | gfn1 | 1 | 3 / 2004 | 3 / 259 | 3 / 7154 | 0 | 9 / 1262 |
| chain | gfn1 | 2 | 3 / 2002 | 3 / 258 | 0 | 3 / 3328 | 9 / 1262 |
| chain | gfn1 | 3 | 3 / 2000 | 5 / 429 | 1 / 2400 | 0 | 9 / 1273 |
| chain | gfn1 | 4 | 3 / 2004 | 5 / 427 | 0 | 1 / 1138 | 9 / 1278 |
| chain | gfn1 | 5 | 3 / 2014 | 6 / 516 | 1 / 2408 | 0 | 10 / 1430 |
| chain | gfn1 | 6 | 3 / 2027 | 6 / 517 | 0 | 1 / 1167 | 10 / 1454 |
| PR24 | gfn2 | 1 | 4 / 182 | 0 | 22 / 530 | 0 | 26 / 5 |
| PR24 | gfn2 | 2 | 4 / 180 | 0 | 5 / 119 | 16 / 56 | 25 / 5 |
| PR24 | gfn2 | 3 | 4 / 182 | 0 | 22 / 530 | 0 | 26 / 5 |
| PR24 | gfn2 | 4 | 4 / 181 | 0 | 5 / 120 | 16 / 57 | 25 / 5 |
| PR24 | gfn2 | 5 | 4 / 181 | 0 | 22 / 530 | 0 | 26 / 5 |
| PR24 | gfn2 | 6 | 4 / 180 | 0 | 5 / 122 | 16 / 57 | 25 / 5 |
| caffeine | gfn2 | 1 | 2 / 149 | 6 / 19 | 4 / 16 | 0 | 12 / 2 |
| caffeine | gfn2 | 2 | 2 / 147 | 6 / 19 | 0 | 4 / 2 | 12 / 2 |
| caffeine | gfn2 | 3 | 2 / 149 | 9 / 21 | 1 / 4 | 0 | 12 / 2 |
| caffeine | gfn2 | 4 | 2 / 148 | 9 / 20 | 0 | 1 / 1 | 12 / 1 |
| caffeine | gfn2 | 5 | 2 / 148 | 10 / 21 | 1 / 4 | 0 | 13 / 2 |
| caffeine | gfn2 | 6 | 2 / 148 | 10 / 20 | 0 | 1 / 1 | 13 / 2 |

The number of full solves plus pseudo steps equals the SCF iteration count in every row (for example chain gfn2 cell 3: 2 + 7 + 2 = 11).

## Additional checks, cell 1 (default) and cell 4 (1e-4, FP64 pseudo step)

Selection of cell 4: the rule "fastest cell whose max |dG| against CPU is at most twice that of the default" is applied to the worst case over the five system/method pairs (default 8.2e-6). Cells 2, 4, 6 qualify (8.0e-6, 8.0e-6, 8.0e-6), cells 3 and 5 do not (2.2e-5, 2.7 times). By the sum of the five medians cell 4 is fastest (46.3 s against 47.4 s for cell 6, 60.2 s for cell 2, 81.5 s for cell 1). Read per system instead, no FP64-pseudo cell would qualify: cell 4 dG against CPU is 6.6e-6 against 2.8e-6 on chain gfn1 (2.3 times) and 1.0e-6 against 1.5e-10 on PR24. All runs in this section n = 1, `-gpu rocm -gpu_strict true -no_bmt -threads 10`, no error and no unconverged SCF in any of them (exit code 0, `-gpu_strict`).

1. NVE MD, PR24 gfn2, `-md in.xyz -method gfn2 ... -MaxTime 100 -dt 1 -thermostat none -seed 1 -T 300 -print_frequency 10`:

| cell | wall s | s per step | Etot step 0 / step 100 (Eh) | drift (E100 - E0) | max - min of 11 values |
|---|---|---|---|---|---|
| 1 | 33.51 | 0.335 | -146.235690 / -146.234282 | 1.408e-3 | 3.160e-3 |
| 4 | 30.54 | 0.305 | -146.235690 / -146.234282 | 1.408e-3 | 3.160e-3 |

   Etot (printed to 1e-6 Eh) of the 11 rows agrees to 1e-6 Eh (two rows differ in the last digit), coordinates of the 4 trajectory frames agree to 2e-6 Angstrom (print resolution). The drift is not a conservation figure of the integrator alone (dt = 1 fs, hydrogens, no energy-conservation reference run on CPU).
2. `-opt` (default optimiser, LBFGS), gfn2. Time from the run at default verbosity, iterations and energy from a second run with `-verbosity 2` (time in brackets):

| system | cell | wall s | iterations | final energy (Eh) | s per iteration |
|---|---|---|---|---|---|
| caffeine | 1 | 2.47 (2.04) | 35 | -42.15384290 | 0.058 |
| caffeine | 4 | 1.92 (1.91) | 33 | -42.15384285 | 0.058 |
| PR24 | 1 | 36.46 (36.65) | 109 | -146.41487208 | 0.336 |
| PR24 | 4 | 33.44 (33.42) | 100 | -146.41486762 | 0.334 |

   The time difference follows the iteration count (s per iteration equal within 1 percent); the final energies differ by 5e-8 (caffeine) and 4.5e-6 Eh (PR24), both converged by the optimiser's criteria (gradient norm 1.7e-4 and 4.2e-4 Eh/Bohr in cell 1 against the threshold 5e-4). Which cell reaches fewer iterations is one sample (n = 1) and cannot be separated from rounding-level differences in the gradient.
3. MOR41, `-sp -method gfn2 -dump_gradient`, ten structures of `test_cases/MOR41-testset`: AcCl, ED01, COD, ED36, PR35, ED07, PR07, ED08, PR16, PR25 (7 to 117 atoms, metals Cr, Ru, W, Ir, Pd). All were run as charge 0, singlet (the set files carry no charge; as in `scripts/mor41_validation.py`); no charged system was run. CPU reference `-gpu none`. Entries: max |dE| (Eh) and max |dG| (Eh/Angstrom) against CPU.

| structure | atoms | non-CHs | cell 1 dE | cell 1 dG | cell 4 dE | cell 4 dG |
|---|---|---|---|---|---|---|
| AcCl | 7 | Cl O | 1.8e-11 | 2.2e-06 | 1.9e-11 | 2.5e-06 |
| ED01 | 11 | Cr O | 1.7e-11 | 8.2e-06 | 4.5e-11 | 3.4e-06 |
| COD | 20 |  | 2.1e-13 | 5.5e-07 | 2.8e-13 | 7.5e-07 |
| ED36 | 27 | Mo | 8.5e-14 | 2.0e-07 | 2.5e-13 | 5.2e-07 |
| PR35 | 66 | P Ru Se | 2.8e-14 | 3.1e-10 | 1.2e-12 | 1.7e-06 |
| ED07 | 69 | O P W | 1.4e-14 | 4.5e-09 | 5.5e-12 | 1.8e-06 |
| PR07 | 71 | O P W | 1.9e-11 | 2.5e-06 | 3.7e-11 | 3.2e-06 |
| ED08 | 72 | Cl Ir O P | 4.3e-14 | 8.6e-10 | 3.6e-11 | 2.3e-06 |
| PR16 | 82 | Cl N Pd | 3.6e-11 | 3.2e-06 | 3.5e-11 | 3.2e-06 |
| PR25 | 117 | Cl N P Ru | 2.3e-13 | 9.0e-10 | 2.4e-11 | 1.6e-06 |

   Largest dE 3.6e-11 (cell 1) and 4.5e-11 Eh (cell 4); largest dG 8.2e-6 (cell 1) and 3.4e-6 Eh/Angstrom (cell 4), both on ED01. Wall time of the ten processes 16.0 s (cell 1) and 15.2 s (cell 4), dominated by process start.

## Conclusion

On closed-shell neutral systems the lower switch point alone (cells 3, 5) saves 24 to 43 percent of the wall time on peo201-chain and peo201-water500 (water500 gfn2: 1.76 and 1.70 times) at gradient errors up to 2.2e-5 Eh/Angstrom against CPU (water500 gfn2), and gives nothing on PR24 (FP32 phase ends by the stall rule) or caffeine (start-up bound), while the FP64 pseudo step alone (cell 2) saves 19 to 27 percent on the four systems above 24 atoms and with the switch at 1e-4 (cell 4, 1.92 times on water500) keeps energies within 6.6e-10 Eh and gradients within 8.0e-6 Eh/Angstrom of the CPU, at the level of the default (1.1e-9, 8.2e-6). Cell 4 is the fastest cell within twice the default worst-case gradient error; on the additional checks it agrees with the default in MD (Etot to 1e-6 Eh), in the opt energies (5e-8 and 4.5e-6 Eh, 2 and 9 fewer iterations) and in ten MOR41 energies (4.5e-11 Eh), but per system it is not within twice the default error on chain gfn1 (2.3 times) and on PR24 (1.0e-6 against 1.5e-10 Eh/Angstrom), where the FP64 pseudo step introduces the difference. Not examined: open-shell and charged systems (the pseudo step gate is closed shell; no charged system was run), systems above 2910 atoms, water500 gfn1, repeats of MD, opt and the MOR41 set (n = 1), other GPUs, and why PR24 stalls in FP32 at iteration 4.

## Acceptance of the default change

Check of the uncommitted change in `xtb_hip_method.cpp` (FP32 to FP64 switch at `max(1e-5, scf_threshold)`, FP64 pseudo step on by default, `-scf_pseudo_diag_fp64 false` and an explicit `-scf_fp32_threshold` restore the former behaviour). Binary: `release/curcuma` built Nov 30, 12:41, `libcurcuma_rocm.so` 12:40. RX 9060 XT, `-gpu rocm -gpu_strict true -no_bmt -threads 10`, one process at a time, 2026-11-30 about 12:45 to 13:40. AI-generated measurement. Raw data: scratchpad `p2acc/` (`rec.jsonl`, `fd.json`, `ctest.out`).

The default `scf_threshold` of native gfn1/gfn2 is 2e-5 (`xtb_native.h:2039`), so `max(1e-5, scf_threshold)` is 2e-5, the switch point of cell 6; the two paths are the same.

### 1. Former behaviour kept (`-scf_fp32_threshold 1e-3 -scf_pseudo_diag_fp64 false` against T_c1 run 0; the series used the same command form without these flags)

| system | gradient file md5 equal to T_c1 | wall s |
|---|---|---|
| chain gfn2 / chain gfn1 / water500 gfn2 / PR24 gfn2 / caffeine gfn2 | 5 of 5 equal, 0 unequal | 10.44 / 14.37 / 53.19 / 2.04 / 1.38 (n = 1) |

### 2. New default against cell 6 (n = 3 each, alternating default and explicit `-scf_fp32_threshold 2e-5 -scf_pseudo_diag_fp64 true`, 3 warm-up runs)

| system | default s med / min / max | explicit cell 6 s med / min / max | series cell 6 median s | md5 default = explicit = T_c6 |
|---|---|---|---|---|
| water500 gfn2 | 28.87 / 28.77 / 28.88 | 28.71 / 28.67 / 28.72 | 28.76 | yes |
| chain gfn2 | 6.37 / 6.34 / 6.40 | 6.54 / 6.52 / 6.56 | 6.38 | yes |
| chain gfn1 | 9.25 / 9.24 / 9.25 | 9.10 / 9.05 / 9.10 | 9.20 | yes |
| PR24 gfn2 | 1.69 / 1.66 / 1.71 | 1.67 / 1.67 / 1.67 | 1.72 | yes |
| caffeine gfn2 | 1.39 / 1.39 / 1.40 | 1.34 / 1.34 / 1.34 | 1.37 | yes |

All 15 gradient files of each form are byte-identical (1 distinct md5 per system and form); max |dG| between default and explicit cell 6 is 0. Switch arrives (caffeine, `-verbosity 2`): default log "ROCm pseudo-diagonalisation on the resident loop (-scf_pseudo_diag): FP32 and FP64 steps", 11 steps taken; old flags: "FP32 steps", 6 steps taken. The effective threshold is not printed; its value follows from the equal md5 and the equal iteration count (chain gfn2 12).

### 3. Finite-difference gate (central difference of `-sp` energies, h = 0.005 Angstrom, energy from the 15-digit header of `-dump_gradient`, atoms 0 to 4 (all three components, 15 values) of each structure, max |g_analytic - g_FD| in Eh/Angstrom)

| system | method | new, default threshold | new, `-scf_threshold 1e-9` | old flags, default | old flags, `-scf_threshold 1e-9` |
|---|---|---|---|---|---|
| caffeine | gfn2 | 4.2e-5 | 4.2e-5 | 3.6e-5 | 4.2e-5 |
| caffeine | gfn1 | 4.1e-5 | 4.1e-5 | 4.1e-5 | 4.1e-5 |
| PR24 | gfn2 | 2.4e-5 | 2.5e-5 | 2.5e-5 | 2.5e-5 |

The residual is the same with the CPU (`-gpu none`, tight threshold: caffeine gfn2 4.2e-5, PR24 gfn2 2.5e-5) and falls by 4.0 (caffeine gfn2 CPU) when h is halved to 0.0025 (1.05e-5), so it is the truncation error of the difference quotient. The gate separates the settings only at that level (all 12 cells within 1.2e-5 of each other); it does not resolve differences below it. Periodic systems were not part of this gate (see 4).

### 4. ctest `-R "rocm|xtb|sqm|scf" -j1`: 309 run, 305 passed (302 plus 3 skipped, CUDA only), 4 failed, 2 not run (disabled)

| test | result | cause |
|---|---|---|
| `pbc_xtb_gpu_parity_rocm` | FAIL, 20 of 20 gradient/virial checks | caused by the change, see below |
| `pbc_xtb_gpu_fallback_rocm` | FAIL (stage d4dedq: gradient and virial after fallback differ from the host variant by 4.0e-3 Eh/A, 1.2e-2 Eh) | caused by the change (same magnitude as above) |
| `gfnff_rocm_charge_groups` | FAIL, `ModuleNotFoundError: numpy` | environment, documented in `ROCM_PARITY_A7.md`; independent of the change |
| `cli_sqm_16_scf_criterion_xtb` | FAIL ("gfn1: tight accuracy iterations 7, normal 7") | CPU test, documented in `ROCM_PARITY_A5.md`; independent of the change |

Both parity tests passed before (`ROCM_PARITY_R25.md`: |dG| 2.1e-10 Eh/A). Reproduction by the CLI (water dimer, `unitcell 8 8 8`, `-sp -dump_gradient -scf_threshold 1e-9`, `test_cases/structures/clusters/water-dimer.roo2.8.xyz`), max |dG| against `-gpu none`, energies equal to 5e-15 Eh in every row:

| setting | gfn1 | gfn2 |
|---|---|---|
| new default | 2.1e-4 | 4.0e-3 |
| old flags (`-scf_fp32_threshold 1e-3 -scf_pseudo_diag_fp64 false`) | 5.8e-11 | 3.1e-11 |
| only `-scf_pseudo_diag_fp64 false` (new switch point) | 1.1e-10 | 3.1e-11 |
| only `-scf_fp32_threshold 1e-3` (FP64 pseudo step on) | 2.1e-4 | 4.0e-3 |

The FP64 pseudo step on the periodic resident loop gives a correct energy and a wrong gradient and virial; the switch point is not involved. n = 1 per row, one cell; the mechanism was not traced.

### 5. MOR41 against CPU, new default (first 30 of the sorted `test_cases/MOR41-testset/*/mol.xyz`, charge 0, singlet, 2 to 72 atoms)

Structures: AcCl AcI Bz C2H4 C2H6 C3H8 CO CO2 COD ED01 ED02 ED03 ED04 ED05 ED07 ED08 ED09 ED10 ED11 ED13 ED14 ED15 ED16a ED16b ED17 ED18 ED21 ED22 ED24 ED25.

| method | n | max abs dE (Eh) | max abs dG (Eh/Angstrom) | outliers (dE > 1e-7 or dG > 1e-4) | errors, unconverged |
|---|---|---|---|---|---|
| gfn2 | 30 | 5.8e-11 (ED21) | 1.3e-5 (ED21) | 0 | 0 |
| gfn1 (first 10) | 10 | 4.7e-11 (AcI) | 2.7e-6 (AcI) | 0 | 0 |

### 6. Open shell and charge, gfn2 against CPU, new default

| system | flags | atoms | max abs dE (Eh) | max abs dG (Eh/Angstrom) |
|---|---|---|---|---|
| dioxygen.bent-triplet | `-spin 2` | 2 | 1.6e-13 | 1.5e-7 |
| dioxygen.bent-triplet | `-spin 2 -xtb.spin_polarization true` | 2 | 2.5e-13 | 2.1e-7 |
| pt-cluster-7 | `-spin 8` | 7 | 8.0e-12 | 1.3e-7 |
| pt-cluster-7 | `-spin 8 -xtb.spin_polarization true` | 7 | 1.0e-13 | 1.1e-9 |
| ammonium.ideal-td | `-charge 1` | 5 | 4.5e-12 | 3.4e-7 |
| pdmaema-ab2-h2.polymerbuild | `-charge 2` | 108 | 1.3e-10 | 5.3e-6 |

n = 1 each, no errors; the first four systems have at most 7 atoms.

### 7. NVE MD (PR24 gfn2, 100 steps, command of the series, new default, n = 1)

| run | wall s | Etot step 0 / 100 (Eh) | drift (Eh) |
|---|---|---|---|
| new default | 31.02 | -146.235690 / -146.234283 | 1.407e-3 |
| series cell 1 / cell 4 | 33.51 / 30.54 | -146.235690 / -146.234282 | 1.408e-3 |

### Conclusion

Points 1, 2, 3, 5, 6 and 7 pass: the former behaviour is byte-identical (5 of 5), the default equals cell 6 byte for byte (5 of 5 systems, 15 of 15 runs), and the non-periodic accuracy, FD, open-shell, charge and MD results agree with the series. Point 4 does not pass: the FP64 pseudo step on by default breaks the periodic ROCm gradient and virial (`pbc_xtb_gpu_parity_rocm`, `pbc_xtb_gpu_fallback_rocm`; up to 4.0e-3 Eh/Angstrom against CPU, 8 orders above the earlier 1e-10), while the two other failures predate the change. The default change is therefore not accepted as it stands; it is acceptable for non-periodic systems, and for periodic cells the FP64 pseudo step must stay off (or be fixed) while the new switch point can stay.

## Resolution of point 4: FP64 pseudo steps off with a cell

Change: in `eigensolveStep` (`rocm/xtb_hip_context.hip`) the FP64 pseudo step and its seeding are skipped when the
geometry is periodic (`pot_pbc`, set by the GFN2 periodic potential, or `pbc.gamma_pbc_resident`, set by the periodic gamma
stage of GFN1 and GFN2). The new switch point `max(1e-5, scf_threshold)` stays for periodic cells.

Checks after the change (one RX 9060 XT, release binary of the same session):

| check | result |
|---|---|
| `pbc_xtb_gpu_parity_rocm`, `pbc_xtb_gpu_fallback_rocm`, `pbc_xtb_gpu_combinations_rocm`, `xtb_rocm_multi_gpu_refusal` | 4 of 4 pass |
| gradient md5, new default against series cell 6, caffeine gfn2, PR24 gfn2, peo201-chain gfn2 and gfn1 (n = 1 each) | identical in 4 of 4 |
| `ctest -R "rocm\|xtb\|sqm\|scf" -j1` | 307 of 309 pass |

The two remaining failures do not depend on the change: `gfnff_rocm_charge_groups` (Python module numpy missing on this
machine, `ModuleNotFoundError`) and `cli_sqm_16_scf_criterion_xtb` (CPU test, message "gfn1: tight accuracy iterations 7,
normal 7", the same failure as in `ROCM_PARITY_A5.md`).

Superseded (Dec 2, 2026): the cause was found and fixed, see [ROCM_PBC_PSEUDO_2026-12-02.md](ROCM_PBC_PSEUDO_2026-12-02.md); the FP64 step is on with a cell again. Earlier text: not examined why the FP64 pseudo step breaks the periodic gradient (dG 2e-4 Eh/Angstrom gfn1 and 4e-3 gfn2 on the water
dimer in an 8 A cell, dE below 1e-14 Eh). The verbosity-2 line of the pseudo-diagonalisation still names "FP32 and FP64
steps" with a cell, although the FP64 steps are skipped there.
