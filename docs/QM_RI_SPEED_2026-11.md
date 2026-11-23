# RI-JK on the CPU: the cheap speedups of the root-cause analysis, implemented and measured (Nov 8, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -L qm_ri_kernel`, see section 8). Not ✅ TESTED.
> One machine (Intel Core Ultra 9 285K, 8 P + 16 E cores, AVX2, PL1 125 W, 263 GB RAM, shared; the load before each
> run is in the tables), n = 2-3 per cell unless stated. Human production test pending.

Follow-up of [QM_RI_WHY_SLOWER_2026-11.md](QM_RI_WHY_SLOWER_2026-11.md), section 7, items 5-9: the avoidable overheads
of the stored-tensor RI-JK build. Items 5-7 are now the default; 8 (fusing the J pass into the build) was built,
measured and dropped; 9 was dropped without code.
The N^4 build itself, the setup solve and the def2-SVP/JKFIT ratio (items 1-4) are untouched: RI-JK with def2-SVP
beyond ~600 basis functions stays slower than the integral-direct exact exchange on this machine (section 7).

Setup: CPU-only Release builds with MKL sequential (`BLA_VENDOR=Intel10_64lp_seq`, `MKLROOT` set at configure time;
`ldd`: only `libmkl_intel_lp64/sequential/core`), baseline = `0f15de13` (`feature/qm`), new = this branch. HF, default
thresholds, `-verbosity 2`, wall = the whole `curcuma -sp` call (`-no_bmt`), "build" = the steady-state J/K build
time from the `RI-JK J/K builds` line, structures as in the root-cause document (all-trans alkanes, (H2O)20 cluster,
benzene, PEO8 from `test_cases/structures/medium/peo8-chain.h-capped.xyz`).

## 1. What changed (defaults)

| item | before (`0f15de13`) | now | switch |
|---|---|---|---|
| A (5) kernel | `-qm.ri_kernel classic` | `blocked` is the default | `-qm.ri_kernel classic` restores the old loop bitwise |
| B (7) schedule | static batch ranges per thread, K summed in thread order (bitwise only at a fixed thread count) | `dynamic`: batches taken by any free thread, 64 fixed accumulator slots for K, fixed summation order: J and K bitwise independent of the thread count and the schedule | `-qm.ri_schedule static` = the Nov 6 code |
| C (6) first build | eigen-factor of the superposed atomic start density, r = 2-2.3 n_occ columns | the start density is projected onto its n_occ natural orbitals (idempotent), the first build takes the orbital factor like every later one | `-qm.scf_guess_idempotent false` (auto = RI-JK only, true = every SCF) |
| D (8) J pass | J = B^T g as a separate memory-bound pass over the tensor after the K loop | unchanged. Fusing J_s += g_q B^q into each batch (rows re-read while in cache, per-slot J) was built and measured (section 2/3, variants): slower at nq = 2-4 rows per batch (+6 % C32/SVP, +13 % C16/TZVP), at nq = 16 at best 1 % faster at C32/SVP and 2 % slower at C16/TZVP; the full-length read-modify-write of J per batch costs what the pass costs | dropped, code removed |
| E (9) staging copy | 48-row packed block copied into an L2-sized buffer | unchanged: the packed row is ragged (row m has m+1 entries), a GEMM needs a strided operand; the copy is 4 % and removing it would need another tensor layout for every consumer of `tensor()` (RI-MP2, gradient, device upload, batched rows, sparse tiles) | dropped |

### B: how the result stays bitwise without a static schedule

`RIJK::buildStoredBlocked` (`qm_ri.cpp`, section 4). The fit rows are cut into batches of nq rows (nq = 256/r + 1,
as before). One atomic counter hands the batches out in order to whichever thread is free. The rank update of batch b
goes into slot s = b mod 64 (K_s, n x n lower triangle): the thread holds the slot exclusively and first waits (yield)
until the slot has absorbed batch b - 64, so slot s always sums its batches in the order s, s + 64, s + 128, ...; at
the end the 64 slots are summed in slot order (columns in parallel, each element sequential). g_Q is written once per
row by the thread of its batch, and J = B^T g is the same one pass with Q in order as before. The sum order of every
element of J and K is therefore fixed by the batch index alone, not by threads or timing. Deadlock-free: the earliest
unfinished batch never waits. Waits are rare as long as fewer than ~40 batches are in flight (24 threads with a P/E
speed ratio of 1.5 keep at most ~35 handed-out batches unfinished); with more threads than 64 the code is still
correct, only slower. Memory: 64 n^2 doubles beside the tensor (section 6). The slot count is a constant on purpose: a
thread-count-derived value would make the bits depend on the thread count again.

### C: the idempotent start density

`QMEngine::projectIdempotent` (`qm_scf.cpp`; the operations of the density extrapolation of Oct 27 2026, now shared):
M = (S X)^T P (S X) with X = S^-1/2, the n_occ largest eigenvalues kept, C = X V_occ, P' = 2 C C^T, Tr(P' S) = N exactly.
The orbital factor sqrt(2) C is handed to the first RI-JK build (`riOccFactor`), so no `factorDensity` runs for it.
Psi4 does the same by default (`sad_frac_occ false`: the SAD density is reduced to n_alpha columns). The SCF fixed
point is unchanged, only the path (section 4). Not applied to warm starts, extrapolated densities, the `h0` guess and
the UHF/UKS loop (`qm_uscf.cpp`, own guess; its first per-spin build still factorises the spin density).
Since Nov 23 2026 `auto` also skips Kohn-Sham: on polar systems the projected density is ionic and b3lyp converged
slowly or not at all ([QM_B3LYP_RI_CONVERGENCE_2026-11.md](QM_B3LYP_RI_CONVERGENCE_2026-11.md)).

## 2. C32H66/def2-SVP (n 778, naux 3588, n_occ 129), 24 threads

11 SCF iterations and 11 J/K builds in every run, E = -1249.3741161757 Eh in every run (10 decimals). "build" = the
average over the 11 builds (the first one included, so the idempotent guess shows up here), wall = whole `-sp`.
Load before each run 6-21 (own tail plus other users).

| variant (24 threads) | items | build ms (run 1 / 2) | wall s (1 / 2) | SCF-line md5 |
|---|---|---|---|---|
| baseline `0f15de13`, default (classic kernel) | - | 1957 / 2007 | 29.4 / 30.4 | 06941482 |
| baseline, `-qm.ri_kernel blocked` | A | 1409 / 1391 | 23.8 / 23.6 | 2536f8c1 |
| new, `-qm.ri_schedule static -qm.scf_guess_idempotent false` | A | 1383 / 1382 | 23.5 / 23.4 | 2536f8c1 (= baseline blocked, bitwise) |
| new, `-qm.ri_schedule static` | A + C | 1270 / 1237 | 22.3 / 21.9 | 09bb5c2a |
| new, `-qm.scf_guess_idempotent false` (dynamic, fused J) | A + B + D | 1476 / 1475 | 24.5 / 24.5 | 10384686 |
| new default (dynamic, fused J, idempotent guess) | A + B + C + D | 1335 / 1328 / 1329 | 23.1 / 23.0 / 23.0 | eff353d6 (3 runs) |

The first version of the dynamic schedule fused J into the batches; it was slower than static on every core set, so the
two effects were separated with probe switches (same binary, env variables, not committed; all with the idempotent
guess; load 0.8 for the first row, then 6-22 rising through the sequence):

| variant (24 threads, probe binary) | build ms (run 1 / 2) | wall s | md5 |
|---|---|---|---|
| static (= A + C) | 1172 (load 0.8) / 1234 | 20.9 / 21.9 | 09bb5c2a |
| dynamic, separate J pass, nq 2 (**the committed default**) | 1173 / 1178 | 21.1 / 21.2 | 09bb5c2a |
| dynamic, fused J, nq 2 (the first version) | 1311 / 1330 | 22.4 / 23.0 | eff353d6 |
| dynamic, fused J, nq 8 | 1153 / 1162 | 21.0 / 21.2 | 657e9594 |
| dynamic, fused J, nq 16 | 1141 / 1150 | 20.9 / 21.0 | b6c0fe56 |
| dynamic, separate J pass, nq 16 | 1166 / 1157 | 21.2 / 21.0 | b6c0fe56 |
| static, nq 8 | 1246 / 1252 | 22.1 / 22.1 | 0e3187ab |

Pinned core sets (same binaries, `taskset`), one run each, load 5-10, first-version (fused) binary:

| cores, threads | baseline blocked | new static | new dynamic + fused J (dropped) |
|---|---|---|---|
| 8 P-cores (0-7), 8 | 2018 ms, 35.3 s | 1809 ms, 32.9 s | 1835 ms, 33.2 s |
| 16 E-cores (8-23), 16 | - | 1532 ms, 27.8 s | 1702 ms, 29.7 s |
| unpinned, 4 | - | - | 3513 / 3516 ms, 61.4 / 61.4 s |

Committed form (dynamic K slots, separate J pass, probe switches removed), same binary for both rows, load 5-15:

| variant (final binary) | build ms (run 1 / 2) | wall s | md5 |
|---|---|---|---|
| default (A + B + C), 24 threads | 1121 (load 4.7) / 1162 | 20.4 / 21.1 | 09bb5c2a |
| `-qm.ri_schedule static`, 24 threads | 1272 / 1259 | 22.3 / 22.2 | 09bb5c2a |
| default, 4 threads | 3517 | 61.4 | c0c4043a |
| default / static, 8 P-cores pinned | 1791 / 1841 | 32.8 / 33.4 | 0e3187ab / 004b8dda |
| default / static, 16 E-cores pinned | 1542 / 1579 | 27.9 / 28.3 | 09bb5c2a / 0e3187ab |

Whole chain for C32H66/def2-SVP at 24 threads: old default 1957-2007 ms per build and 29.4-30.4 s wall ->
1121-1178 ms and 20.4-21.2 s (1.7x per build, 1.4x on the wall; the setup, 6.4 s, and the eigensolves are unchanged).
The exact integral-direct path takes 19.7 s here (root-cause document), so RI-JK is now within 5 % of it at C32/SVP
on this machine instead of 1.2x slower.

Reading: item A (blocked default) is the big step, 1.42x per build and 1.27x on the wall; item C (idempotent guess)
takes the average build from 1383 to 1254 ms (the first build drops from 2.2 to 1.0 steady-state builds, -1.4 s per
SCF, as the root-cause document predicted); item B (dynamic schedule, separate J pass) gains 5 % per build at 24
threads over static at the same load (1173-1178 vs 1234; the root-cause probe measured 7 % for a plain
`schedule(dynamic)`); the fused J (item D) costs +12 % at nq = 2 (a full-length read-modify-write of the slot's J per
batch of two rows, about twice the traffic of the pass) and even at nq = 16 only reaches 1-2 % below the pass, so it was
dropped. Larger batches do not help the static schedule (nq 8: +1 %).

## 3. C16H34/def2-TZVP (n 700, naux 1812, n_occ 65), 24 threads

11 iterations, 11 builds, E = -625.9281401498 Eh in every run. Load 9-19.

| variant (24 threads) | items | build ms (runs) | wall s | SCF-line md5 |
|---|---|---|---|---|
| baseline, default (classic) | - | 533 / 530 | 9.1 / 9.1 | 6efe589d |
| baseline, `-qm.ri_kernel blocked` | A | 339 / 340 | 7.0 / 7.0 | 544c27f0 |
| new, static, idempotent guess off | A | 343 | 7.0 | 544c27f0 (= baseline blocked) |
| new, static | A + C | 320 / 317 / 299 | 6.8 / 6.8 / 6.5 | b7f9095c |
| new, dynamic + fused J, idempotent guess off | A + B + D | 385 / 388 | 7.5 / 7.5 | 6efe589d |
| new default (dynamic, fused J, idempotent guess) | A + B + C + D | 360 / 361 / 358 | 7.3 / 7.3 / 7.3 | 751a78da |
| new default, 4 threads | | 842 / 852 | 17.1 / 17.2 | ceedd457 |

Variants (probe binary, idempotent guess, load 18-23):

| variant (24 threads) | build ms (run 1 / 2) | wall s | md5 |
|---|---|---|---|
| static | 318 / 318 | 6.8 / 6.8 | b7f9095c |
| dynamic, separate J pass, nq 4 (**the committed default**) | 302 / 300 | 6.7 / 6.6 | b7f9095c |
| dynamic, fused J, nq 4 (first version) | 360 / 359 | 7.3 / 7.3 | 751a78da |
| dynamic, fused J, nq 16 | 314 / 312 | 6.8 / 6.8 | b7f9095c |
| dynamic, separate J pass, nq 16 | 307 / 308 | 6.7 / 6.7 | b7f9095c |

Committed form, final binary, load 12-15: default 298 / 298 ms per build, wall 6.6 / 6.6 s; `-qm.ri_schedule static`
316 / 317 ms, 6.8 / 6.8 s (md5 b7f9095c in all four). Whole chain: 533 ms and 9.1 s -> 298 ms and 6.6 s (1.8x per
build, 1.4x on the wall).

Same picture: A 1.57x per build, C another 7 % (first build r = 148 -> 65), B (dynamic, separate pass) 6 % below
static, the fused J 19 % above the pass at nq = 4 and still 4 % above it at nq = 16.

## 4. Determinism and energies

**Kernel bits** (`CURCUMA_QM_RI_KERNEL_HASH=1`, new in this change: FNV-1a hash of the bytes of J and K of the first
build; run with `-qm.scf_guess_idempotent false` so that the input density is the thread-independent superposed
atomic density and its single-threaded eigen-factor, r = 148):

| C16H34/def2-SVP, dynamic schedule | J | K |
|---|---|---|
| 1, 4, 8, 24 threads unpinned; 24 threads twice; 8 threads on the P-cores; 16 threads on the E-cores | e3ce38ed61e21d64 (all) | d3bce219f83a46a9 (all) |
| static, 4 threads (twice) | 433e24c2af5950c8 | f8d27348103710f7 |
| static, 8 threads | 433e24c2af5950c8 | 59debefe856c93f9 |

The dynamic kernel gives the same bits for every thread count and core set tried; the static one changes K with the
thread count (its J pass is thread-independent). C32H66/def2-SVP (r = 292, probe binary): 4 and 24 threads
J = bf1f05893d8e38d2, K = 547f4ebf7c0c1f88, identical. The committed form (separate J pass) on C16H34/def2-SVP:
J = 433e24c2af5950c8 (= the static pass), K = d3bce219f83a46a9, again identical at 1/4/8/24 threads, P-cores and E-cores;
C16H34/def2-TZVP (r = 148) J = 7c88fe606801fcc4, K = 800e055a3b6d0238 at 1/4/8/24 threads.

**SCF lines** (md5 of the printed `SCF iter` lines, 10 decimals): run to run at a fixed thread count identical (C32/SVP
24 threads 3 runs, 4 threads 2 runs; C16/TZVP 24 threads 3 runs, 4 threads 2 runs; tables above), but NOT across thread
counts (4 vs 24 threads differ in the last digits, 16 E-core threads equal the 24-thread run, 8 P-core threads differ).
That is not the J/K build (hashes above): the rest of the SCF (the threaded eigensolver `solveSymmetric(.., m_threads)`,
`gemmThreaded` in the Loewdin/DIIS/guess-projection steps) sums in thread-dependent chunks. The statement that holds is:
J and K of the default RI-JK build are bitwise independent of the thread count and of the schedule; the whole SCF is
bitwise reproducible at a fixed thread count (as before).

**Energies, new default vs old default** (same binaries, 24 threads, 10-decimal E_elec + E_nn from the logs):

| system | old default (classic, SAD first build) | new default | difference | iterations old / new |
|---|---|---|---|---|
| benzene/def2-SVP | -230.5356317088 | -230.5356317088 | 0 | 9 / 9 |
| C16H34/def2-SVP | -625.2675602722 | -625.2675602722 | 0 | 10 / 11 |
| (H2O)20/def2-SVP | -1519.2393617609 | -1519.2393617609 | 0 | 12 / 12 |
| PEO8/def2-SVP (58 atoms) | -1223.3031104414 | -1223.3031104414 | 0 | 13 / 13 |
| benzene/def2-TZVP | -230.7849357350 | -230.7849357351 | -1e-10 | 9 / 9 |
| C32H66/def2-SVP | -1249.3741161757 | -1249.3741161757 | 0 | 11 / 11 |
| C16H34/def2-TZVP | -625.9281401498 | -625.9281401498 | 0 | 11 / 11 |

All within 1e-9 Eh (the SCF threshold is the only source of the difference: the blocked kernel changes J/K by ~1e-14,
the idempotent guess changes the path). The idempotent guess cost one extra SCF iteration on C16H34/def2-SVP (10 -> 11;
the run was still faster, 2.08 vs 2.26 s), none on the other six. Natural occupations of the projected `atom` density
at the cut (benzene/SVP): lowest kept 0.634, highest dropped 0.380, i.e. the superposed density has no clean
occupied/virtual gap; the projection is a start density, nothing more.

## 5. C64H130/def2-SVP, once

n 1546, naux 7140, n_occ 257, tensor 68.3 GB, 11 iterations and 11 builds in both runs, one run each (new default at
load 8.6, baseline at load 22 = the tail of the first run plus other users):

| | build ms (average of 11) | J/K builds s | setup s (3-index / solve) | wall s | peak RSS | E (Eh) |
|---|---|---|---|---|---|---|
| baseline `0f15de13`, default (classic) | 33460 | 368.1 | 97 (not split in this log) | 473.8 | 69.5 GB | -2497.5872276388 |
| new default | 19965 | 219.6 | 96.8 (22.0 / 68.5) | 327.0 | 69.8 GB | -2497.5872276387 |

1.45x on the wall, 1.68x per build, 1e-10 Eh apart. The root-cause document's numbers for comparison: exact
integral-direct 109.6 s, RI blocked (static, SAD first build) 368.1 s, sparse tensor 236 s. So the committed default
(327 s) is still 3.0x the exact path at C64/SVP: the setup (97 s) and the N^4 build are what remains, as predicted
there (the cheap items were estimated at 1.5x, measured 1.45x).

## 6. Memory (item G)

Stored packed FP64 tensor naux x n(n+1)/2 x 8 B, plus the 64 K slots of the dynamic schedule 64 n^2 x 8 B,
plus per thread the staged batch Y (nq n r x 8 B) and the 48-row buffer (48 n x 8 B):

| system | n / naux | tensor | slots (dynamic) | measured peak RSS: baseline classic / new static / new dynamic (first version with J slots, 64 x 1.5 n^2) |
|---|---|---|---|---|
| benzene/SVP | 114 / 558 | 0.03 GB | 0.01 GB | 0.19 / - / 0.18 GB |
| C8H18/SVP | 202 / 924 | 0.15 GB | 0.03 GB | not run |
| C16H34/SVP | 394 / 1812 | 1.13 GB | 0.08 GB | 1.70 / - / 1.62 GB |
| (H2O)20/SVP | 480 / 2260 | 2.09 GB | 0.12 GB | 2.56 / - / 2.91 GB |
| PEO8/SVP | 506 / 2428 | 2.49 GB | 0.13 GB | 3.00 / - / 3.33 GB |
| C16H34/TZVP | 700 / 1812 | 3.56 GB | 0.25 GB | 4.57 / 4.11 / 4.57 GB |
| C32H66/SVP | 778 / 3588 | 8.70 GB | 0.31 GB | 9.48 / 9.44 / 9.77 GB (first version with J slots, 0.47 GB); committed form 9.60-9.61 GB |
| (H2O)40/SVP | 960 / 4520 | 16.7 GB | 0.47 GB | not run |
| C32H66/TZVP | 1388 / 3588 | 27.7 GB | 0.99 GB | not run |
| C64H130/SVP | 1546 / 7140 | 68.3 GB | 1.22 GB | 69.5 / - / 69.8 GB (final form) |
| C64H130/TZVP | 2764 / 7140 | 218 GB | 3.9 GB | not run (does not fit this machine's limit) |

(n, naux and tensor sizes from the `RI naux` log line, (H2O)40 and the TZVP sizes computed from n and naux.) The peak RSS
is the tensor plus the setup's transient copies (raw 3-index block, metric), 0.3-0.5 GB above the tensor for the
alkanes; the dynamic slots add their size on top (C32/SVP 9.44 -> 9.76 GB).

Automatic storage choice (unchanged, `-qm.ri_storage auto`, `RIJK::setup`): stored when the tensor fits
`-qm.ri_max_memory_mb` (0 = `MemAvailable` from `/proc/meminfo` at setup time minus max(8 GB, 15 %); 16000 MB where
`/proc/meminfo` is not readable), else batched (3-index integrals recomputed per build, no tensor; several times
slower per build, same energies to rounding). `stored` above the limit is an error naming the size, never a silent
switch to the exact path. The slot memory of the dynamic schedule is not part of that test (it is 2-5 % of the tensor
for n >= 400, the first version with J slots is what the RSS column shows); on a machine where the tensor fills the limit to within that margin the build may touch swap, the
remedy is `-qm.ri_schedule static` (threads x n^2 instead) or a lower `-qm.ri_max_memory_mb`. The thresholds were not
changed: no measurement here argues for another default.

GPU (`-gpu cuda` with `-qm.ri jk`, not measured here, CPU-only build): the device path `QMGpuRI` (cuBLAS GEMM + SYRK on
the uploaded packed tensor, streamed from pinned host memory when it does not fit the card, `-qm.gpu_ri_stream`) does
not read `ri_kernel` or `ri_schedule` and does not fall back for the dense default; it falls back to the CPU (counted
`qm_ri`) only for `-qm.ri_sparse_threshold`, `-qm.ri_occ_threshold` and `-qm.ri_qcomp_threshold` > 0. The idempotent
start density reaches the device build too (its exchange call takes V with r columns, so the first device build drops
from r = 2-2.3 n_occ to n_occ as on the CPU; not measured). What the device build costs on the RTX 5090 (FP64 at 1/64
of FP32) is in [QM_EXCHANGE_BENCHMARK_2026-11.md](QM_EXCHANGE_BENCHMARK_2026-11.md), not re-measured.

## 7. BLAS linkage of `release/` (item F)

Finding (the earlier agent's `ldd`): `release/curcuma` loads `libmkl_intel_lp64/sequential/core.so.3` AND
`liblapack.so.3` + `libblas.so.3` (the reference LAPACK/BLAS of the distribution, package `blas 3.12.1-2`).

Cause, from `release/CMakeCache.txt` and `release/CMakeFiles/curcuma.dir/link.txt`: `release/` was configured with
`USE_BLAS=ON`, `USE_MKL=OFF` and no `BLA_VENDOR`. `find_package(BLAS)` found MKL (`BLAS_mkl_intel_lp64/sequential/core_LIBRARY`
set in the cache, MKL on the link line), `find_package(LAPACK)` did not (`LAPACK_mkl_lapack_LIBRARY-NOTFOUND`, then the
generic `/usr/lib/liblapack.so`), so `LAPACK_LIBRARIES` is the reference LAPACK, which carries `libblas.so.3` as its own
dependency. `readelf -d`: `NEEDED` lists the three MKL libraries before `liblapack.so.3`; `libblas.so.3` is not a direct
dependency of the executable. The CMake logic (`CMakeLists.txt` around line 1600: `target_link_libraries(curcuma_core
${BLAS_LIBRARIES})`, then `${LAPACK_LIBRARIES}`) is not at fault; it links what the two find modules return. A fresh
configure in this session WITHOUT `BLA_VENDOR` and without `MKLROOT` found neither MKL for BLAS nor for LAPACK (reference
`libblas.so` + `liblapack.so`); with `-DBLA_VENDOR=Intel10_64lp_seq` but without `MKLROOT` in the environment,
`find_package(BLAS)` found nothing and the fallback `target_link_libraries(curcuma_core blas)` linked the reference BLAS
silently (`cmake.log`: "BLAS requested via USE_BLAS but not found"); with `MKLROOT=/opt/intel/oneapi/mkl/latest` set at
configure time both BLAS and LAPACK resolve to MKL and no `liblapack`/`libblas` is linked (`ldd` of both measurement
binaries). So the mixed state of `release/` depends on what `find_package` could see at its configure time, not on a
bug in `CMakeLists.txt`.

Does the reference BLAS win any symbol? No. `LD_DEBUG=bindings release/curcuma -sp benzene.xyz -method hf -qm.ri jk`:
every BLAS/LAPACK symbol of the executable (`dgemm_`, `dgemv_`, `dsymm_`, `dsyrk_`, `dtrsm_`) binds to
`libmkl_intel_lp64.so.3`, and the calls from INSIDE `liblapack.so.3` (`dgemm_`, `dpotrf_`, `dsyevd_`, `dsyrk_`, ... and their
`_64_` variants) bind to MKL as well, because the MKL libraries precede `liblapack.so.3` in the load order and the
reference LAPACK is not linked with `-Bsymbolic`. `libblas.so.3` is loaded and resolves nothing. Consequence: no
performance effect; the earlier measurements with `release/` were MKL throughout. The only cost is an unnecessary
dependency on `liblapack.so.3`/`libblas.so.3` (a machine without them cannot start that binary).

Not fixed in CMake (no obvious one-line fix that I could verify: I could not reproduce the configuration in which
FindBLAS sees MKL and FindLAPACK does not). Recommendation: configure every MKL build with
`-DBLA_VENDOR=Intel10_64lp_seq` and `MKLROOT` set; check `ldd` for a single BLAS/LAPACK provider (the pre-merge parity
check could add that line). The silent fallback `target_link_libraries(curcuma_core blas)` when `find_package(BLAS)`
fails is worth a `message(WARNING)` naming the library, but that is a separate change.

## 8. Tests

`test_cases/qm_ri_kernel/` (`ctest -L qm_ri_kernel`, 21 tests, all pass): `default_<mol>` now checks no flag ==
`-qm.ri_kernel blocked -qm.ri_schedule dynamic` line by line and the log marker "kernel blocked, schedule dynamic";
new `static_<mol>` (static vs dynamic |dE| <= 1e-10, static first build vs classic <= 1e-11 via
`CURCUMA_QM_RI_KERNEL_CHECK`, unknown schedule name fails loud) and `guess_<mol>` (`-qm.scf_guess_idempotent false`
vs the default: |dE| <= 1e-10, the projection logged at verbosity 3 in the default run only); the existing energy,
gradient, FD-gate, repeat, threads, opt and unknown-name checks unchanged (they run the blocked kernel, which is now
also the default).

Full `ctest -j4` in the measurement tree (CPU-only build, MKL, 1622 tests, 692 s): 89 failures on the first pass, 76
of them because CLI scripts and `test_cases/scripts` look for `release/curcuma` in the project root (none in this
tree); rerun with `CURCUMA=<tree>/build_ri/curcuma`: 13 remain, all pre-existing or environmental, none in QM: the
known `xtb_cpscf`, `gfnff_charge_groups`, `cli_deltaml_04_label_consistency` (`hbond_energies_cuda` is not built
here); `parameter_io_tests` and `cli_errors_01..06` hardcode `release/curcuma` (documented trap in `test_cases/CLAUDE.md`);
`gfnff_cn_zero_guard` and `opt_lbfgs_atom_step_cap` need numpy (not installed for this python); `cli_confsearch_05_seed_cold_bias`
fails identically on the baseline tree `0f15de13` (cold-stage seed count / bias report). Every test of the labels
`qm_ri`, `qm_ri_kernel`, `qm_ri_sparse`, `qm_ri_occk`, `qm_ri_qcomp`, `qm_cosx` (107 tests), `qm_mp2` (RI-MP2 reuse of
the SCF tensor), `qm_dh`/`qm_dh_grad` (double hybrids), `qm_uhf`/`qm_uks` (open shell, per-spin RI builds), `qm_lmp2`,
`qm_b3lyp` and `method_catalog_consistency` passed on the first pass.

## 9. Not measured / not verified

- One machine (hybrid 8P+16E, AVX2, MKL sequential), one BLAS; the dynamic schedule was not run on a homogeneous
  machine, only emulated by pinning to the 8 P-cores (equal to static) and to the 16 E-cores; AVX-512, AMD, OpenBLAS,
  reference BLAS and 4-core machines are untested, which is why `-qm.ri_schedule static` and `-qm.ri_kernel classic`
  stay selectable.
- n = 2-3 per cell on a shared machine (load 0.8-22 noted per run): differences below ~5 % are not significant; the
  C32/SVP static value at load 0.8 (1172 ms) against the 1234-1272 ms at load 10-21 shows the size of the load effect.
- Thread-count independence of the kernel was verified by the hash of the first build on the SAD density (C16H34 SVP
  and TZVP, C32H66 SVP); the whole SCF is not thread-count bitwise (other parts), and that was not changed here.
- Open shell (UHF/UKS call the same `RIJK::build` per spin density, so kernel and schedule reach them; the idempotent
  guess does not): one ctest-level check only (`ctest -L "qm_uhf|qm_uks"` in the full run), no timing.
- Kohn-Sham with RI-JK (same build, V_xc from the projected start density): only the ctest runs (`qm_b3lyp`, `qm_dh`),
  no timing; MP2/RI-MP2/LMP2/double hybrids after an RI-JK SCF: ctest only.
- GPU (`-gpu cuda -qm.ri jk`): not run (CPU-only build); the device path does not read the new switches, the idempotent
  guess reaches it (not measured).
- The idempotent guess on systems with a small or no HOMO-LUMO gap (metals, radicals, charged systems), with ECPs, with
  `-qm.scf_guess sad` instead of `atom` on large systems, and in `-opt`/`-md` after the first geometry (warm starts skip
  it): not measured beyond the ctest molecules.
- C64H130/def2-SVP once (section 5); C128, TZVP beyond C16, (H2O)40: not run.
- Whether 64 slots is the right constant for machines with more than 32 threads (waits become frequent above ~40
  batches in flight): not measured; the result stays bitwise, only the time changes.
