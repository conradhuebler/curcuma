# GFN-FF / revgfnff CPU thread scaling (Nov 15, 2026)

🤖 AI-generated, ⚙️ machine-tested (CPU build, AVX-512, Ryzen 9 9950X3D: 16 cores, SMT 2, 32 logical CPUs, one NUMA
node, two CCDs), **not** human production tested. Worktree `feature/cpu-thread-scaling` on d2f70edb; scripts, logs
and raw tables in the session scratchpad `cpu_scaling/` (`decomp.py`, `mdslope.py`, `accept.py`, `fd.py`, `BERICHT.md`).
The machine ran other jobs during every measurement (2-9 cores busy outside curcuma, recorded per run from
`/proc/stat`); all numbers carry that load.

## 1. Where the step went (HEAD, MD, 1296 waters without a cell)

Method: MD at `-verbosity 3` prints the verbosity-2 GFN-FF report every step; mean per step over 38 steps (HB/XB refresh
every 10th step included), median of n = 5 runs, ms of one energy+gradient call.

| | 1 thr | 8 thr | 16 thr | 32 thr |
|---|---:|---:|---:|---:|
| gfnff call | 38.7 | 13.9 | 13.7 | 73.1 |
| of it: EEQ solve | 5.1 | 2.4 | 3.3 | 59.7 |
| HB coordination numbers (serial) | 1.6 | 1.7 | 1.8 | 1.8 |
| partition pool (wall) | 24.5 | 5.6 | 4.5 | 5.5 |
| revgfnff call | 50.8 | 15.5 | 15.1 | 74.0 |

- The 5-6x collapse at 32 threads is in the EEQ solve alone. The projected PCG runs its matvec on the CxxThreadPool,
  but `dispatchSolve()` raises the OpenMP thread count to `-threads` (ScopedBlasThreads, meant for LAPACK), so the
  Eigen sparse product of the local-inverse preconditioner opened an OpenMP team of that size at every iteration
  (gdb: 262 `GOMP_parallel` calls from `LocalInversePreconditioner::apply` in 30 steps). libgomp threads spin-wait after
  a region, so 2T threads competed for the cores. `OMP_WAIT_POLICY=passive` on HEAD: EEQ solve at 32 threads 5.4 ms
  instead of 73 ms (n = 1). Not a machine property; SMT and the foreign load only amplify it.
- Serial before every partition dispatch: HB coordination numbers (1.6-1.8 ms at every thread count; 46k (H, B) pairs
  stored at 1296 waters, of which 38k have count term and derivative both exactly zero) and, for revgfnff, the hbcoop triple filter (1.0 ms).
- `FFWorkspace` printed `reduce` = `pool_execute` (timer read before it was set).

## 2. Changes (all bitwise: no summation order changed)

- EEQ projected PCG: `ScopedBlasThreads(1)` around the CG (`eeq_solver.cpp`), the sparse product runs serially
  (each row was one thread's dot product in a fixed order before as well).
- `computeHBCoordinationNumbers`: entry blocks on the pool, block lists concatenated in order, per-H sums on the main
  thread in the former order (dense vector instead of `unordered_map`); pairs with count term and derivative both
  exactly 0 are not stored (they added +0.0).
- `buildHBCoopPairs`: the filter over `m_hbonds` in pool blocks, concatenated in order.
- Accumulator `reset()` on each partition's own worker; `reduce()` sums the per-atom arrays in atom-row blocks on the
  pool (partitions in ascending order per element, as before); the timer bug fixed.
- False sharing: block lists that grew by `push_back` through neighbouring vector headers now grow in a stack-local
  vector (HB coordination numbers, hbcoop, `rebuildBondHBDataCore`, `generateRepulsionPairsNative` cell-list branch).
- `CURCUMA_GFNFF_STEPPHASE=1` adds an `HBCN` line (pairs, ms) to the existing stderr diagnostics.

## 3. Result (MD step, slope 50 -> 250 steps, CSVR 300 K, dt 0.5 fs, HEAD and new alternating, median (min-max), n = 5)

| structure | method | thr | HEAD ms | new ms | speed-up | foreign cores HEAD / new |
|---|---|---:|---:|---:|---:|---:|
| 1296 waters | gfnff | 4 | 17.65 (16.92-18.14) | 16.30 (15.36-16.65) | 1.08x | 5.3 / 5.3 |
| 1296 waters | gfnff | 8 | 13.34 (12.85-14.30) | 11.46 (11.24-11.90) | 1.16x | 5.5 / 5.4 |
| 1296 waters | gfnff | 16 | 12.95 (12.79-13.72) | 9.78 (9.37-9.85) | 1.32x | 5.6 / 5.8 |
| 1296 waters | gfnff | 24 | 18.59 (18.43-18.65) | 10.47 (10.15-10.67) | 1.78x | 5.1 / 5.6 |
| 1296 waters | gfnff | 32 | 71.71 (67.08-71.95) | 11.62 (11.22-11.90) | 6.17x | 3.5 / 4.5 |
| 1296 waters | revgfnff | 4 | 20.70 (20.08-22.61) | 18.49 (18.24-19.58) | 1.12x | 4.8 / 4.2 |
| 1296 waters | revgfnff | 8 | 15.21 (15.07-15.64) | 13.13 (12.39-14.02) | 1.16x | 2.7 / 2.5 |
| 1296 waters | revgfnff | 16 | 13.56 (13.27-13.99) | 11.30 (10.92-11.76) | 1.20x | 2.6 / 2.8 |
| 1296 waters | revgfnff | 24 | 17.02 (16.07-18.29) | 11.16 (11.07-11.45) | 1.53x | 2.5 / 2.6 |
| 1296 waters | revgfnff | 32 | 83.19 (74.88-83.48) | 15.26 (14.77-15.73) | 5.45x | 7.7 / 8.6 |
| urea/water 6200 | gfnff | 8 | 181.75 (162.54-187.03) | 168.41 (158.81-168.99) | 1.08x | 8.4 / 8.4 |
| urea/water 6200 | gfnff | 16 | 167.74 (155.39-176.37) | 152.69 (148.52-158.62) | 1.10x | 8.2 / 8.4 |
| urea/water 6200 | gfnff | 32 | 303.44 (297.73-310.91) | 145.14 (140.83-145.81) | 2.09x | 7.9 / 8.1 |
| urea/water 6200 | revgfnff | 8 | 198.37 (196.54-205.97) | 188.35 (188.29-197.57) | 1.05x | 8.3 / 8.3 |
| urea/water 6200 | revgfnff | 16 | 181.74 (147.61-192.63) | 165.92 (165.52-171.49) | 1.10x | 8.4 / 8.4 |
| urea/water 6200 | revgfnff | 32 | 329.02 (318.78-329.93) | 162.52 (159.13-165.30) | 2.02x | 7.6 / 8.2 |

n = 5 (6200 atoms: n = 3, slope 10 -> 30 steps). Repeat of revgfnff 1296 waters under 8 foreign cores: 16 thr 16.2 -> 12.7
ms (1.28x), 24 thr 31.8 -> 13.4 ms, 32 thr 83.5 -> 15.3 ms. Trisaccharide (66 atoms, slope 200 -> 2200 steps): no change
outside the spread (0.3-0.9 ms per step in both binaries); above 4 threads it gets slower with every thread in HEAD and new
(pool dispatch costs more than the work). Second set at low foreign load (1.8-2.9 cores), 1296 waters, n = 5: gfnff
8 / 16 / 32 thr 1.17x / 1.28x / 6.2x (HEAD 64.6 ms at 32), revgfnff 1.13x / 1.19x / 5.3x. The 25 % goal at 8-16
threads is not met; closest is gfnff at 16 threads (22-24 % less time in the two sets).

## 4. Acceptance

- `-sp -dump_gradient` md5 (15-digit energy and gradient), 12 structures (24 to 6200 atoms, two reversed-order copies)
  x gfnff/revgfnff: 1 thread 24/24 identical to HEAD; 4, 8, 16 threads 72/72 identical to HEAD at the same thread
  count; two runs per thread count identical. Multi-thread vs 1 thread: <= 2.5e-12 Eh up to 1296 atoms, 1.3e-11 Eh at
  6200 atoms (identical in HEAD, partition sums of the other terms), <= 4.6e-15 Eh/A.
- FD gate of the assembled gradient at 8 threads (Richardson, h = 1e-3 A, 9 components each, 4 structures x 2 methods):
  identical numbers for HEAD and new; worst 8.1e-9 Eh/A except revgfnff 1296 waters 6.8e-5 Eh/A, **which HEAD shows
  identically** (pre-existing, not root-caused, see REV_GFNFF_TODO #40).
- ctest `-L "gfnff|rev|react"` (CPU build, `CURCUMA=` set to the build): 144/145; `cli_simplemd_18` fails with the HEAD
  binary in the same way (gfnff drift slope 6.4e-6 > 2e-6 Eh/ps).

## 5. Not done, next bottleneck

- 1296 waters, revgfnff, 8 threads, after the change (per call, ms, n = 5, 8 foreign cores): partition pool 5.9 (CPU sum
  38.0 / 8 = 4.8: imbalance and dispatch), EEQ 2.3 (one `-sp` probe, n = 1: matrix 1.7, PCG 1.3), HB/XB refresh 1.3 (every 10th step,
  ~13 ms), E_over 1.1, CN + dCN + D4 weights 1.3, hbcoop pair building 0.8 (serial), HB coordination numbers 0.3
  (was 1.6). At 6200 atoms (8 thr) the EEQ solve is 72 of 189 ms and hardly scales beyond 8 threads (69 ms at 16).
- Candidates, not done: dynamic partitions (more partitions than threads, fixed per thread count; costs accumulator
  memory and changes the summation order against HEAD), a thread cap by system size for small molecules (66 atoms are
  fastest at 4 threads), the serial part of `buildHBCoopPairs`, the EEQ matrix build and PCG at 6200 atoms (memory bound by assumption, not measured).
- `-threads` above the 16 physical cores is not capped (operator decision): with the fix 32 threads are 1.16x slower
  than 16 at 1296 waters and 2 foreign cores (alternating, n = 6), 1.2-1.4x with 4.5-8.6 foreign cores; HEAD at 32 threads
  was 64.6 ms also at 2 foreign cores, so the collapse was the code; the remainder is SMT (CPU sum of the partitions
  32 ms at 8 threads, 50 ms at 32 for the same work).
- Not built: CUDA/ROCm (the GPU hybrid runs `computeHBCoordinationNumbers`, `buildHBCoopPairs` and `reduce` on the host).
