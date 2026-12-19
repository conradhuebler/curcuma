# GFN-FF Phase-2 ppcg start vector from earlier steps (H8) and preconditioner settings (H9), Dec 16, 2026

Claude Generated - 🤖 AI-generated, ⚙️ machine-tested; human production testing pending. CPU only
(Ryzen 9 9950X3D), branch `feature/gfnff-large-systems`.

## What was there before

- The CPU projected PCG (`EEQSolver::solveWithProjectedPCG`) already started from the charges of the previous solve
  (`m_ppcg_last_q`), shifted onto the fragment charges. This holds for every call of one `EEQSolver`, also for
  independent geometries in one process (optimiser, Hessian, ConfScan workers); a Phase-1 solve overwrites it.
- The CUDA ppcg does the same (`d_ppcg_q_persistent`, `cuda/eeq_solver_gpu.cu`); a linear two-point
  extrapolation was tried there in Sep 2026 (1-2 of ~68 iterations saved, not kept).
- `eeq_extrapolation` (none | aspc | gauss, order `eeq_extrapolation_order`) existed for the block solver `pcg` only.

## H8: `-gfnff.eeq_extrapolation aspc|gauss` for the Phase-2 ppcg (opt-in, class B)

- Start vector q0 = sum_j w_j q_(n-1-j) over the converged Phase-2 charges of the last steps, weights of
  `curcuma::extrapolation::weights` (`src/core/charge_extrapolation.h`; aspc: Kolafa, J. Comput. Chem. 25, 335
  (2004), k+2 points; gauss: least-squares polynomial); sum w_j = 1, projected onto the fragment charges as before.
  Stopping test unchanged (`eeq_ppcg_tol`), so the charges change only within the solver tolerance.
- Guards (each clears the history; the start is then the previous charges, as without the switch): other N or
  atom -> fragment map; any atom moved more than `eeq_extrapolation_max_step_bohr` (new PARAM, 0.5) since the last
  solve; step length outside [0.5, 2] x the previous one; a solve with more than 2 iterations above the previous
  one; any Phase-1 ppcg solve; `invalidateMatrixCache()` (topology rebuild). No history on the first two calls:
  a single point is bitwise unchanged with the switch on.
- `none` (default) = previous charges, bitwise the former code. `CURCUMA_PPCG_ITERS=1` adds one line
  `EEQ-PPCG-START` per Phase-2 solve (start used, |r0|/tol, history, guard reason); the `PPCG` lines are unchanged.
- Plugin ABI 41 -> 42 (EEQSolver members). The GPU paths do not read the switch.

### Iterations per Phase-2 solve (NVE, seed 42, mean over the run; off -> aspc order 2)

| system | atoms | steps | off | aspc 1 | aspc 2 | aspc 3 | gauss 2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| caffeine (`solve_method ppcg`) | 24 | 200 | 6.88 | 6.29 | 6.08 | 6.03 | 6.76 |
| peo201-water500 | 2910 | 200 | 13.92 | 13.51 | 13.42 | 13.44 | 14.07 |
| polymer_2x | 7320 | 100 | 15.42 | 14.87 | 14.76 | 14.72 | 15.59 |
| peo_12k | 12690 | 100 | 16.99 | 15.66 | 15.43 | 15.26 | 16.58 |
| peo_25k | 25380 | 50 | 17.81 | | 16.29 | 15.96 | |
| peo_50k | 50760 | 30 | 20.89 | | 18.75 | 18.75 | |

With the CSVR thermostat (300 K) the same within 0.2 iterations. Start residual |r0|/tol (median): pw500
1.8e9 -> 7.1e8, peo_12k 5.7e8 -> 7.7e7. The first Phase-2 solve, started from the Phase-1 charges (|r0|/tol 1.7e10),
needs as many iterations (14 on pw500) as a warm one: the count is set by the tolerance and the conditioning,
a better start saves about one iteration per decade of |r0|.

### Step time (`-md`, verbosity 3, median of calls >= 2; off -> aspc 2)

| system | threads | n | off ms | on ms | change |
|---|---:|---:|---:|---:|---:|
| peo_12k | 8 | 5 | 472.4 [470.4-476.3] | 453.6 [451.2-456.4] | -4.0 % |
| peo_12k | 1 | 5 | 1444.2 [1442.1-1449.6] | 1410.7 [1408.7-1420.7] | -2.3 % |
| polymer_2x | 8 | 5 | 154.1 [150.7-154.3] | 151.2 [147.7-152.1] | -1.9 % (ranges overlap) |
| polymer_2x | 1 | 5 | 456.6 [455.8-460.4] | 447.4 [446.6-450.9] | -2.0 % |
| peo_25k | 8 | 1 | 1725.1 | 1663.8 | -3.5 % |
| peo_50k | 8 | 1 | 7090.1 | 6615.9 | -6.7 % |

### Accuracy

- (a) In-process, `test_eeq_ppcg_warmstart` (smooth path 15 frames, 4-point FD, jump of 0.5 A and back), each
  against a Cholesky solve: complex (231 atoms) max|E - exact| 1.7e-12 Eh for off and on, max|G - exact|
  1.910e-9 / 1.911e-9 Eh/A; peo201-water500 2.9e-11 Eh both, 4.8e-12 Eh/A both, max|E on - off| 4.6e-12 Eh;
  caffeine 7e-15 Eh both.
- (c) In-process 4-point FD (h = 5e-4 A, 6 coordinates, history active over the +-h, +-2h steps): max|FD - analytic|
  off / on / Cholesky: complex 2.1e-11 / 3.1e-11 / 4.4e-11, peo201-water500 7.9e-9 / 1.05e-8 / 8.1e-9, caffeine
  4.2e-12 / 3.5e-12 / 7.3e-12 Eh/A. FD through separate `-sp` processes: identical by construction (one solve, no
  history); `-sp` md5 of energy and gradient with the switch on = off (caffeine with ppcg, peo201-water500).
- (b) NVE (`-md.thermostat none`, start 300 K, dt 1 fs, 4 threads; n = 2 seeds is a guess, not a statistic):

| system, steps | seed | drift off / on (Eh/ps) | std(Etot) off / on (Eh) |
|---|---:|---:|---:|
| caffeine (ppcg), 20000 | 42 | 3.9e-7 / 3.8e-7 | 8.63e-5 / 8.63e-5 |
| caffeine (ppcg), 20000 | 43 | -5.6e-7 / -7.7e-7 | 1.85e-4 / 1.84e-4 |
| peo201-water500, 18385 / 20000 | 42 | -7.6e-5 / 1.5e-5 | 6.43e-3 / 6.17e-3 |
| peo201-water500, 19918 / 19751 | 43 | 7.2e-5 / -3.6e-5 | 5.96e-3 / 5.98e-3 |
| peo_12k, 500 | 42 | 2.44e-2 / 2.44e-2 | 3.43e-2 / 3.43e-2 (equal to the 6 printed digits) |

  Three of the four peo201-water500 runs stopped before 20000 steps (`MD aborted: the structure spans 551 A`, an
  evaporated molecule of the cluster, which warms from 300 K to ~450 K), with the switch off and on. The drift has no
  sign pattern; no difference between off and on is resolved.
- (d) Time reversal: not measured. The restart file stores velocities and coordinates with `std::to_string`
  (6 decimals), so a reversed run starts from rounded data far above the solver tolerance.

## H9: localinv settings (measurement only, no code change)

Existing parameters, switch H8 off unless noted; changing them changes the charges within the solver tolerance
(class B). Scan: NVE, 8 threads, n = 1; mean step time incl. rebuilds.

| setting (radius / ext / rebuild, Bohr) | pw500 iters, step ms | polymer_2x | peo_12k | peo_25k |
|---|---|---|---|---|
| 8 / 10 / 1.0 (default) | 13.9, 31.9 | 15.3, 153.3 | 16.8, 479.6 | 17.9, 1744.5 |
| diag (Jacobi) | 58.5, 41.5 | | 99.8, 1668.3 | |
| 8 / 12, 8 / 14 | 14.2-14.3, 32.4-33.1 | | 17.3-17.4, 491.2-510.2 | |
| 6 / 8, 6 / 10 | 17.4-17.7, 32.1-32.8 | | 22.1, 550.5-553.9 | |
| rebuild 0 / 0.5 / 2.0 | 13.0 / 13.5 / 14.0, 34.5 / 31.8 / 31.1 | | 16.2 / 16.5 / 17.2, 516.4 / 480.1 / 480.7 | |
| 9 / 10 | 12.1, 31.6 | 13.1, 148.1 | 14.8, 449.7 | |
| **10 / 10** | 10.3, 31.2 | 11.1, 138.4 | 13.0, 424.1 | 14.0, 1518.4 |
| 11 / 11 | 9.9, 31.3 | 10.6, 136.6 | 12.1, 419.6 | |
| 12 / 12 | 9.6, 31.5 | 10.2, 136.0 | 11.8, 416.6 | 13.0, 1474.4 |
| 14 / 14 | 9.2, 32.6 | 9.5, 136.7 | 11.0, 425.8 | |

- The gain comes from keeping the whole solved column of the factorised block (radius = ext): with radius 8 inside
  ext 10 the truncated columns cost 4 iterations at 12k. A larger ext alone saves nothing; above 12 Bohr the build
  (cubic in the block size) eats the saving.
- n = 5, median step (ms), default -> radius 10:

| system | 8 threads | 1 thread |
|---|---|---|
| peo_12k | 471.7 [469.5-473.3] -> 414.8 [413.2-419.1] (-12.1 %) | 1441.1 [1439.3-1442.7] -> 1322.6 [1320.9-1388.6] (-8.2 %) |
| polymer_2x | 152.0 [150.1-154.6] -> 137.3 [136.1-137.8] (-9.7 %) | 456.1 [455.8-465.9] -> 412.8 [411.8-413.1] (-9.5 %) |
| peo_12k, radius 12 / ext 12 | 403.6 [397.2-404.9] (-14.4 %) | not run |
| peo_12k, radius 10 + H8 aspc 2 | 398.6 [396.8-403.4] (-15.5 %) | 1293.6 [1292.0-1301.3] (-10.2 %) |
| polymer_2x, radius 10 + H8 aspc 2 | 134.4 [133.8-136.2] (-11.6 %) | 407.4 [407.0-410.1] (-10.7 %) |

- Cost: build per rebuild at 8 threads 35 -> 47 ms (12k), 8.0 -> 9.4 ms (polymer_2x); RSS +42 MB at 12k.
- Accuracy (`-sp`, 8 threads): radius 10 vs default |dE| <= 1.0e-11 Eh, max|dG| <= 8.4e-13 Eh/Bohr (caffeine,
  pw500, polymer_2x, peo_12k); distance to a Cholesky solve 1.3e-11 / 3.1e-11 / 6.8e-11 Eh (default 1.5e-11 /
  3.3e-11 / 5.8e-11), max|dG| <= 8.4e-13 Eh/Bohr for both.
- Not measured: the CUDA and ROCm ppcg with radius 10 (both read the same parameter), periodic cells, charged
  systems, rebuild frequency at higher temperature.

## Tested / not tested / not implemented

- Tested: CPU, non-periodic, neutral PEO/water systems and caffeine, `topology_mode constant`, MD with and without
  CSVR, in-process FD and a jump; switch off: bitwise gate (10 SP + 10 MD, caffeine 3000 steps at 1500 K,
  peo_12k/polymer_2x SP, `eeq_matrix_free`/`eeq_fp32`/`eeq_ppcg_max_iter 2` runs, CUDA SP on three structures).
- Not tested: charged systems with the ensemble charge model, periodic cells (ppcg is redirected to `pcg` there),
  `topology_mode auto|react`, optimisations and ConfSearch with the switch on, MD beyond the measured lengths,
  ROCm/Vulkan builds, multi-GPU.
- Not implemented: the GPU ppcg ignores the switch (a history of k+2 device vectors and one combination kernel
  before the warm-start copy in `cuda/eeq_solver_gpu.cu` would do it).
