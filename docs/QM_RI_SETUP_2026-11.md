# RI-JK setup on the CPU: profile and what was made faster (Nov 19, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -R qm_ri_kernel_fitsolve`, section 5). Not ✅ TESTED.
> One machine (Intel Core Ultra 9 285K, 8P+16E, AVX2, PL1 125 W, 24 threads, MKL sequential, shared: the load before
> each run is in the tables). Human production testing is pending.

> **Default changed (Nov 19, 2026, operator decision): `-qm.ri_fit_solve compact` is the default.** The operator accepted
> that the last bits of B differ from the earlier tensor. `skip` (the old tensor bit for bit) and `all` stay selectable.
> The tables below were measured while `skip` was the default; their rows are labelled by the option value.

Question ([QM_RI_WHY_SLOWER_2026-11.md](QM_RI_WHY_SLOWER_2026-11.md), ranked cause 2): the setup of the stored RI-JK
tensor B = L^-1 (P|mn) is 26-28 % of the RI wall time (C64H130/def2-SVP ~97 s). Which part of it is avoidable?

Setup of the measurement: branch `feature/qm-ri-setup` on `4a6d4747` (`feature/qm`), CPU-only Release build,
`BLA_VENDOR=Intel10_64lp_seq` with `MKLROOT` set (`ldd`: only `libmkl_intel_lp64/sequential/core`). Baseline = the
binary of `4a6d4747` from the same build directory before the first edit. HF, `-qm.ri jk`, default thresholds,
`-threads 24`, `-verbosity 2`, `-no_bmt`; wall = the whole `curcuma -sp` call. Structures from
`scripts/qm_timing/geometries.py` (`alkane16/32/64`, `benzene`, `water20`): the same generator as the earlier RI
documents, but not their files, so absolute energies are not comparable with those documents.

## 1. Profile of the baseline setup

The baseline prints Schwarz, "3-index", metric and "factor/B" (Cholesky + solve). Two parts were hidden: the
single-threaded zero-fill of the tensor (`Matrix::Zero`, inside "3-index") and the single-threaded Coulomb
normalisation of the rows (in no timer). The split below uses the new timers for the hidden parts (zero-fill =
baseline "3-index" minus the integral time of the new binary; normalisation = setup total minus the printed phases).

| phase | C32H66/SVP (n 778, naux 3588, 8.7 GB), n = 2, load 5-21 | C64H130/SVP (n 1546, naux 7140, 68.3 GB), n = 1, load 24 |
|---|---|---|
| Schwarz factors | 0.06 s | 0.17 s |
| 3-index integrals (29.4e6 of 91.2e6 / 122e6 of 714e6 shell blocks) | ~1.15 s (15 %) | ~5.0 s (5 %) |
| tensor zero-fill, one thread | ~1.0 s (13 %) | ~10 s (10 %) |
| row normalisation, one thread | ~0.6 s (8 %) | ~4.6 s (5 %) |
| metric (P\|Q) | 0.02 s | 0.08 s |
| Cholesky of the metric (Eigen LLT, one thread) | 0.29 s (4 %) | 2.2 s (2 %) |
| solve B = L^-1 T (dtrsm per 256-column chunk) | 4.3-4.6 s (59 %) | 77.9 s (78 %) |
| setup total | 7.4-7.7 s | 100.1 s |

A second C64 baseline run under foreign load ~25 (setup followed by one SCF iteration): "3-index" 17.8 s, factor/B 87.1 s.

The earlier estimate "3-index kernel 16 s at C64" was wrong: two thirds of it was the serial zero-fill of 68 GB. The
integral kernel itself is 5 s at C64.

Where the solve time goes: a packed column mn whose orbital shell pair fails the Schwarz screen
(`-qm.eri_screening`, 1e-12) for every auxiliary shell is never written, i.e. exactly zero, and L^-1 0 = 0. Non-zero
columns: C16H34/SVP 54 %, C16H34/TZVP 55 %, (H2O)20/SVP 61 %, C32H66/SVP 30.6 %, C64H130/SVP 16.2 %, benzene 99 %.
The baseline solves all of them.

## 2. What was kept

| change | default | bits | effect |
|---|---|---|---|
| Zero-fill of the tensor in parallel (rows, static) | yes | same values | C64 ~10 -> 3.1-3.5 s, C32 ~1.0 -> 0.4 s (page-fault bound) |
| Coulomb normalisation applied in `fillRows` as the value is written (`scale`), no separate pass | yes | the same single product per element | C64 -4.6 s, C32 -0.6 s (an intermediate parallel pass took 2.7 / 0.35 s) |
| `-qm.ri_fit_solve skip`: the same 256-column chunks on the same grid, a chunk is not solved when all its columns are zero | opt-out (default until the decision above) | every solved chunk is the same dtrsm call on the same data | C64 solve 77.9 -> 47.3 s (59.8 % of the columns); C32 3.6 % of the columns skipped, no gain; C16 none |
| `-qm.ri_fit_solve compact`: only the non-zero columns, gathered into chunks of 256, solved, scattered | **yes** (since the decision above; opt-in before) | last bits of B differ (a column shares its dtrsm with other neighbours) | C64 solve -> 14.2 s, C32 4.4 -> 1.73 s, C16/TZVP 0.92 -> 0.65 s |
| `-qm.ri_fit_solve all` | opt-out | the code up to Nov 2026 | |
| Timers: zero-fill, solve and solved/total columns in the `QM: RI naux ...` line | | | |

The zero-column mask (`Direct::colnz`) is built from the kept shell pairs, the same list `fillRows` loops over. The
option also reaches the column-chunk solves of the FP32 and sparse setups (their chunk grid is unchanged, so `skip` is
bitwise there too); the device solve (`-qm.gpu_ri_fit`) and the batched storage ignore it.

`skip` gains only where zero columns fill whole 256-column chunks, which needs rows of the packed triangle much wider
than 256 (C64: yes, C32: hardly). `compact` takes all of it but is not bitwise, so it was opt-in under the rule
"bitwise or opt-in" when this was written. It is exact mathematics (no threshold beyond the Schwarz screen the tensor
already has); the operator made it the default on Nov 19, 2026.

## 3. What was dropped or not done

- Faster 3-centre integral kernel (templated McMurchie-Davidson): not started. The kernel is 5.0 s at C64 and 1.15 s at
  C32, not 16 s; a 2-3x gain would be ~3 s at C64, changes the last bits and is below the 5 s bar set for this work.
- Parallel or LAPACK Cholesky of the metric (2.2 s at C64, one thread): not done, changes the bits of L and of all of B.
- Avoiding the zero-fill (3.1-3.5 s at C64 after the change): the time is the kernel's page zeroing; not avoidable
  while the tensor is stored densely.
- Restricting the triangular solve to a row range per column: not applicable, a non-zero column of (P|mn) has no
  leading block of zero rows (the aux screen removes scattered blocks, the Coulomb tail is long-ranged).
- The J/K build kernels were not touched (task limit). Note for a later attempt: the same zero columns of B (69 % at
  C32, 84 % at C64) are streamed and multiplied in every build; `-qm.ri_sparse_threshold` drops them as part of its tiles.

## 4. Measurements

Setup = the `QM: RI-JK with ... ms total` line; wall = whole run; load = 1-min load average before the run (mostly the
tail of the previous run of this series). 11 SCF iterations and 11 builds in every C32/C16T/C64 run.

| system | variant | n | load | setup s | wall s | E_elec (Eh) |
|---|---|---|---|---|---|---|
| C32H66/SVP | baseline | 2 | 5, 21 | 7.37, 7.71 | 22.6, 23.3 | -3839.8562094106 |
| | `skip` | 2 | 13, 23 | 6.44, 6.48 | 21.9, 22.2 | -3839.8562094106, SCF lines identical |
| | compact | 2 | 18, 25 | 3.72, 3.71 | 19.3, 19.3 | -3839.8562094106, SCF lines differ in dE (-7.6e-11 vs -8.8e-11) |
| C16H34/TZVP | baseline | 2 | 22, 24 | 2.38, 2.39 | 7.25, 7.21 | -1643.3920801433 |
| | `skip` | 2 | 22, 24 | 1.97, 1.97 | 6.87, 6.85 | identical lines |
| | compact | 2 | 22, 24 | 1.71, 1.70 | 6.59, 6.54 | identical lines |
| C64H130/SVP | baseline | 1 | 24 | 100.1 | 343.2 | -8830.4646906520 |
| | `skip` | 1 | 25 | 58.6 | 308.2 | -8830.4646906520, SCF lines identical |
| | compact | 1 | 28 | 25.2 | 274.5 | -8830.4646906520, SCF lines differ |

J/K build times are unchanged (C32 1235-1270 ms, C64 21.0-21.6 s per build in all variants). Differences below ~5 %
are not significant at this n and load.

## 5. Verification

- Energies against the baseline binary, 24 threads (md5 of all `SCF iter` and `E_elec` lines): benzene, C16H34/SVP,
  (H2O)20/SVP, C16H34/TZVP, C32H66/SVP, C64H130/SVP: `skip` (default) and `all` identical lines in all six. `compact`:
  identical lines for benzene, (H2O)20, C16H34/TZVP; C16H34/SVP E_elec -1642.7307197501 against -1642.7307197502
  (1e-10 Eh in the last printed digit); C32 and C64 same E_elec to 10 decimals, other dE digits.
- Thread counts (C16H34/SVP at 1, 4, 24 threads, `CURCUMA_QM_RI_KERNEL_HASH=1`): `skip` gives the baseline's first-build
  J/K hash and SCF lines at each count. The baseline's own hash differs between 1, 4 and 24 threads with `-threads N`
  (seen here, not investigated, not caused by this change). `compact`: E_elec the same at the three counts, one dE digit
  of iteration 10 differs between 1 and 4/24 threads.
- `ctest -R qm_ri_kernel_fitsolve` (new, `test_cases/qm_ri_kernel/`): generated chain of 120 He atoms 10 Angstrom apart
  (n 600): `skip` == `all` in SCF lines and J/K hash while `skip` solves 121932 and `compact` 1800 of 180300
  columns; default == `compact` in SCF lines and J/K hash (since the default change); |E compact - E all| <= 1e-10 on
  the chain and on benzene; benzene `skip` == `all`, default == `compact`; unknown name fails loud.
- Gradient with `compact` against `skip` (`-gradient -dump_gradient`, 4 threads, tight SCF): benzene dE 5e-13 Eh,
  max |dg| 3e-14 Eh/Angstrom; C16H34/SVP dE 1.4e-12 Eh, max |dg| 1.2e-13 Eh/Angstrom.
- `ctest -j6 -L "^(qm_ri|qm_ri_kernel|qm_ri_sparse|qm_ri_occk|qm_ri_qcomp|qm_mp2|qm_lmp2|qm_b3lyp|qm_dh|qm_uhf|qm_uks|qm_cosx)$"`
  with the branch binary (CPU-only build): 427 of 427 pass, 24 of them `qm_gpu_*` tests that skip without a GPU plugin;
  `ctest -R method_catalog`: 2 of 2. The full ctest was not run.

## 6. Not tested

- Other CPUs, BLAS libraries (OpenBLAS, AMD, AVX-512) and thread counts other than 1, 4, 24; idle-machine timings.
- `compact` beyond the energies and the two gradients above: RI-MP2/LMP2 reuse of the tensor, Kohn-Sham, UHF/UKS, the FP32
  (`-qm.ri_mixed_precision`) and sparse (`-qm.ri_sparse_threshold`) setups (they take the option; when this was written
  only `skip` had run through their ctests; since the default change the RI labels run with `compact`, see
  [QM_RI_COLCOMPACT_2026-11.md](QM_RI_COLCOMPACT_2026-11.md)).
- Compact 3D systems larger than (H2O)20, def2-TZVP beyond C16H34, C64H130 with n > 1.
- `-gpu cuda` (CPU-only build): the device solve does not use the mask.
- Whether `skip` ever loses time: the mask scan is np bytes; not measurable in the runs above.

## 7. Lever 2 of "RI-JK beyond N^4": what is left of the setup (Nov 22, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -R qm_ri_kernel_3c`, section 7.6). Not ✅ TESTED. The same
> machine as above (24 threads, MKL sequential, `-DUSE_BLAS=ON -DBLA_VENDOR=Intel10_64lp_seq -DUSE_MARCH_NATIVE=ON
> -DUSE_AVX2=ON`, CPU-only build). Branch `feature/qm-ri-l2`; baseline = the binary of `d7c2fb96` (`feature/qm`) from the
> same build directory before the first edit. HF/def2-SVP, `-qm.ri jk`, `-threads 24`, `-verbosity 2`, `-no_bmt`; structures
> of the project test set (`alkane32/64`, `water40` generated, `aaa-bglc.conf76` from `test_cases/structures`).

Question: with the local RI-K (`-qm.ri_k_local`, [QM_RI_LOCALK_2026-11.md](QM_RI_LOCALK_2026-11.md)) the setup is 18.4 s of
about 60 s at C64H130 and 8 s of 37 s at (H2O)40. How much of it can go without changing the result (no new
approximation, energy within 1e-10 Eh)?

### 7.0 Result in short

| | C64H130 | (H2O)40 | C32H66 | aaa-bglc.conf76 |
|---|---|---|---|---|
| setup before (s, n = 3) | 18.42 | 8.10 | 2.92 | 16.62 |
| setup after (s, n = 3) | 14.53 | 6.52 | 2.14 | 13.35 |
| change | -3.90 s (-21.1 %) | -1.58 s (-19.5 %) | -0.78 s (-26.7 %) | -3.28 s (-19.7 %) |

- **Kept (both exact, default):** a table-driven kernel for the 3-index integrals (`-qm.ri_3c_kernel tables`, 1.9 to 2.1
  times faster than the pair-pair kernel, integrals equal to 4e-15) and the Cholesky factorisation of the metric on one
  extra thread beside the integrals (the same `Eigen::LLT` call, L bit for bit the same).
- **The solve B = L^-1 T is at the limit and stays**: 76 % of the new setup at C64H130. It runs at 887-914 GF/s with
  23.6-23.8 of 24 threads busy; six other blockings gave the same time within the run-to-run scatter (7.2). Its flops
  (naux^2 per non-zero column) cannot be reduced exactly: the kept columns are 92-98 % non-zero, and the exact zeros
  that exist would save 3-10 % of the flops only with a global reordering of the fit functions (7.3).
- The setup total falls by a fifth (a quarter at C32H66), not by more. A larger step needs an approximation; a
  single-precision solve halves the solve but misses K4 at both target systems (7.5, probe only).

### 7.1 Profile of the setup before the change (`d7c2fb96`, n = 3, load 7-22)

| phase | C64H130 (n 1546, naux 7140, 193400 of 1195831 columns) | (H2O)40 (n 960, naux 4520, 195852 of 461280) | C32H66 (n 778, naux 3588) | aaa-bglc (n 1080, naux 5265, 317296 of 583740) |
|---|---|---|---|---|
| Schwarz factors | 0.14 s | 0.09 s | 0.05 s | 0.12 s |
| 3-index integrals (reference kernel) | 4.60 s (25 %) | 2.55 s (31 %) | 1.10 s (38 %) | 5.30 s (32 %) |
| tensor zero-fill | 0.46 s | 0.30 s | 0.12 s | 0.57 s |
| metric (P\|Q) | 0.10 s | 0.04 s | 0.02 s | 0.05 s |
| Cholesky of the metric, one thread | 1.88 s (10 %) | 0.51 s (6 %) | 0.27 s (9 %) | 0.80 s (5 %) |
| solve B = L^-1 T | 11.09 s (60 %) | 4.54 s (56 %) | 1.31 s (45 %) | 9.65 s (58 %) |
| setup total | 18.42 s | 8.10 s | 2.92 s | 16.62 s |

Thread use and rate (`CURCUMA_QM_RI_PROFILE=1`, process CPU time over wall time, n = 1): the integral phase keeps 23.2-23.5
threads busy with the reference kernel, the solve 23.5-23.8. Solve rate, counted as naux^2 flops per solved column:
C64H130 899 GF/s (9.86e12 flops), (H2O)40 894, C32H66 918, aaa-bglc 911. The Cholesky factorisation (naux^3 / 3 flops)
runs on one thread: 65 GF/s at C64H130. The split of the integral phase at C64H130 (env-gated probes, removed again):
without the kernel call 1.14 s of 4.4-4.6 s (loop, transformation, store), without the store 4.29 s; so the kernel was
about three quarters of the phase and the scattered store about 0.2 s.

### 7.2 The solve: blockings tried, none faster

One variable per run, setup plus one build, n = 1 per variant, C64H130 (solve 11.25 s in the reference run of the
series, 10.44-10.69 s in two runs that differ only in the integral phase, i.e. a scatter of about 0.4 s) and (H2O)40
(4.50-4.51 s in the two reference runs):

| variant | C64H130 solve s | (H2O)40 solve s |
|---|---|---|
| chunks of 256 columns, one dtrsm per chunk (the code) | 11.25 | 4.51, 4.50 |
| chunks of 128 / 512 / 1024 columns | 11.56 / 10.62 / 10.66 | |
| chunk copied into a contiguous buffer, solved, copied back | 11.93 | |
| left-looking by hand (GEMM with all earlier rows, dtrsm with the diagonal block of 512 rows), chunks of 256 | 10.54 | |
| the same, blocks of 1024 rows, chunks of 512 | 10.78 | |
| row panels outside, column chunks inside (all threads share one panel of L): panel 512 x chunk 512 | | 4.50 |
| panel 1024 x 512 / 256 x 256 | | 4.45 / 4.42 |
| panel 512 x 1024 / 1024 x 1024 | | 5.58 / 5.13 |

Nothing is outside the scatter except the variants that are slower. The rate (0.88-0.94 TF/s) is near that of the J/K
rank update (816 GF/s) and below the 1.07 TF/s quoted for dgemm on this machine; whether the difference is the
power limit of a 10 s all-core AVX2 load or the triangular shape was not separated. No blocking was kept.

### 7.3 Exact zeros in the kept columns (the row structure of T)

A block (P|mn) is skipped, and exactly zero, when sqrt((mn|mn)) sqrt((P|P)) < `eri_screening`. The bound does not depend
on the distance, only on the two factors, so for a given column the non-zero rows are exactly the auxiliary shells
with a Schwarz factor above a limit. With the auxiliary shells sorted by ascending Schwarz factor the zeros of every
column would be its leading rows, and a forward substitution may skip leading zero rows exactly (b_Q = 0 until the
first non-zero right-hand side). This is different from the restricted substitution rejected in P1 (H4): there rows
with small but non-zero b were left out, here nothing is left out. Counted from the Schwarz factors
(`CURCUMA_QM_RI_PROFILE=1`, no integrals needed):

| | C64H130 | (H2O)40 | C32H66 | C16H34 | (H2O)10 | aaa-bglc |
|---|---|---|---|---|---|---|
| kept columns with at least one screened block | 6.7 % | 12.4 % | 6.4 % | 5.6 % | 9.1 % | 9.9 % |
| non-zero elements of the kept columns | 97.5 % | 92.2 % | 97.7 % | 98.1 % | 94.4 % | 97.2 % |
| solve flops with the leading-zero skip, current order (atoms) | 99.99 % | 99.97 % | 99.98 % | 99.97 % | 99.91 % | 99.99 % |
| the same, shells sorted by ascending Schwarz factor | 96.8 % | 90.3 % | 97.0 % | 97.5 % | 93.0 % | 96.3 % |

The auxiliary Schwarz factors span less than two decades (0.10 .. 10.5), so few columns are cut. In the current
order the skip saves nothing. The sorted order would save 3.2 % (0.36 s at C64H130) to 9.7 % (0.44 s at (H2O)40) of the
solve, changes every bit of L and B, and destroys the atom order of the fit rows that the local RI-K groups its
selection by. Not built.

### 7.4 What was kept

**(a) 3-centre kernel with tables** (`-qm.ri_3c_kernel tables`, default; `reference` = the code before; `qm_ri.cpp`
`block3c`, `makeBra3c`, `makeAux3c`). The McMurchie-Davidson formula is unchanged,

    (ab|P) = sum_prim 2 pi^(5/2) / (p q sqrt(p+q))  sum_{tuv} E^ab_{tuv}  sum_k (-1)^|k| E^P_k R_{tuv+k}

but everything that does not depend on the partner leaves the block loop:

- bra, once per orbital shell pair and reused for all auxiliary shells: contraction coefficients times the three
  Hermite factors per component pair on the simplex t+u+v <= LA+LB, already in the output (spherical) functions.
  The reference kernel gathered the factors and transformed the block for each of the 1480-2380 auxiliary shells again.
- ket, once per auxiliary shell: for each output (spherical) function the list of its non-zero Hermite terms. A real
  solid harmonic times a Gaussian has terms of order L only (the lower orders cancel exactly or to rounding in the
  transformation), so the list is short; the reference kernel computed all (L+1)(L+2)/2 cartesian components with all
  orders and transformed afterwards.
- a block is then one gather per auxiliary function and term and one axpy per (Hermite index, auxiliary function).

No threshold: only terms that are exactly 0.0 are left out. The summation order differs, so the integrals agree to
rounding: largest element difference 4.4e-15 (elements up to 7.4, def2-SVP, def2-TZVP, cartesian functions; ctest). The
kernel serves every caller of `RIJK::fillRows` (stored, batched, FP32, sparse setups, the RI-MP2/LMP2 tensor); the
metric, the Schwarz factors, the RI gradient and the LMP2 local fit (`ThreeIndexDirect`) keep the pair-pair kernel.

**(b) Cholesky of the metric beside the integrals** (`BackgroundLLT`). (P|Q) and (P|mn) are independent. The metric is
now formed first and factorised on one extra `std::thread` while the OpenMP team computes Schwarz factors and
integrals. It is the same `Eigen::LLT` call on the same matrix: the hash of L equals the baseline's at 1, 4 and 24
threads (`CURCUMA_QM_RI_KERNEL_HASH=1`). With `-threads 1` it runs on the calling thread as before. The thread shares
a core with the team, so its own time rises (C64H130 1.87 -> 2.7-3.2 s, (H2O)40 0.51 -> 0.9-1.3 s), but it is hidden
as long as it ends before the integrals: fully at (H2O)40, C32H66 and aaa-bglc, not quite at C64H130 with the new
kernel (the solve waits 0.1-0.5 s, n = 4). The factorisation grows as naux^3, the integrals as N^2: on longer chains
the wait grows. A threaded blocked factorisation (estimated 0.2-0.3 s at C64H130 at the solve's rate) would remove it
and changes the bits of L; not built.

### 7.5 Not done, and the approximate options

- Threaded Cholesky (above); sorted auxiliary order (7.3); another solve blocking (7.2).
- Zero-fill (0.3-0.6 s): page zeroing of the tensor by the kernel; it got 0.03-0.1 s slower beside the extra thread
  (static schedule). Not touched.
- Kernel beyond 2x: Boys function and R recursion are now about a third of the integral phase (perf, (H2O)20, one run),
  the rest is the gather, the contraction and the store. Not pursued, the phase is 16-25 % of the new setup.
- **Approximations, none in the code, for a decision by the operator:** the solve (4.5 s of 6.5 s at (H2O)40, 11.0 of
  14.5 s at C64H130) only gets cheaper with fewer or cheaper flops.
  (1) Single-precision solve, measured with a throwaway probe (T and L cast to float per chunk, strsm, cast back; not
  committed, n = 1, converged dense RI-JK runs, same iteration count):

  | | (H2O)20 | C32H66 | (H2O)40 | C64H130 |
  |---|---|---|---|---|
  | solve FP64 -> FP32 (s) | 0.39 -> 0.25 | 1.31 -> 0.71 | 4.50 -> 2.37 | 10.93 -> 5.94 |
  | E(FP32 solve) - E(FP64) (Eh) | +1.24e-5 | +4.48e-5 | +6.67e-5 | +1.28e-4 |
  | per atom (Eh) | 2.1e-7 | 4.6e-7 | 5.6e-7 | 6.6e-7 |

  The error stays in B for the whole SCF (the existing `-qm.ri_mixed_precision` ends with exact builds, this would
  not), it grows with the system and is above K4 (5e-7 Eh/atom) at the two target systems. Not an option as it stands.
  (2) The local fit of P1 section 6.5 (2-3 s instead of 11 s on a chain by estimate, nothing on water at K4). Not built.
  (3) No dense B at all for local RI-K runs is not available: the dense selection builds and J need it.

### 7.6 Measurements

Setup and phases, one SCF iteration, base and new alternating, n = 3 (mean, range in brackets where it exceeds 2 %);
1-min load before the runs 7-23 (the tail of the previous run of the series), no other process above 50 % CPU:

| system | binary | load | setup s | Schwarz | 3-index | zero-fill | metric | Cholesky (own time) | solve | solve waits for L | peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| C64H130 | base | 7-22 | 18.42 | 0.14 | 4.60 (4.52-4.64) | 0.46 | 0.10 | 1.88 | 11.09 (10.97-11.24) | | 13.2 |
| C64H130 | new | 15-22 | 14.53 (14.28-14.74) | 0.17 | 2.26 (2.23-2.29) | 0.50 | 0.09 | 3.04 (2.67-3.25) | 11.02 | 0.33 (0.11-0.47) | 13.1 |
| (H2O)40 | base | 18-23 | 8.10 | 0.09 | 2.55 | 0.30 | 0.04 | 0.51 | 4.54 | | 8.1 |
| (H2O)40 | new | 18-23 | 6.52 | 0.11 | 1.36 | 0.38 (0.32-0.41) | 0.04 | 1.11 (0.99-1.33) | 4.51 | 0.05 | 8.1 |
| C32H66 | base | 18-23 | 2.92 | 0.05 | 1.10 | 0.12 | 0.02 | 0.27 | 1.31 | | 3.4 |
| C32H66 | new | 18-21 | 2.14 | 0.06 | 0.53 | 0.14 (0.12-0.15) | 0.03 | 0.38 | 1.31 | 0.03 | 3.4 |
| aaa-bglc | base | 19-21 | 16.62 | 0.12 | 5.30 | 0.57 | 0.05 | 0.80 | 9.65 | | 14.5 |
| aaa-bglc | new | 20-22 | 13.35 | 0.13 | 2.70 | 0.61 | 0.05 | 1.51 (1.46-1.61) | 9.67 | 0.06 | 14.5 |

"solve waits for L" = factor/B minus solve: the time after the integrals in which the factorisation was still running
(0.03-0.06 s is the join and the copies of L). The 3-index phase is 2.04 (C64H130), 1.88 ((H2O)40), 2.08 (C32H66) and
1.96 (aaa-bglc) times faster. The same binary with `-qm.ri_3c_kernel reference` (n = 1): 3-index 4.72, 2.54, 1.09, 5.31 s.

Whole runs to convergence, base and new alternating, n = 3:

| system | run | binary | load | wall s (three runs) | setup s | ms per J/K build | iterations | E_elec (Eh), all three runs | peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| C64H130 | dense RI-JK | base | 22-24 | 120.3, 119.9, 119.8 | 18.44 | 8310 | 10 | -8830.4646906519 | 13.7 |
| C64H130 | dense RI-JK | new | 22-23 | 116.0, 116.0, 116.1 | 14.40 | 8319 | 10 | -8830.4646906519 | 13.7 |
| C64H130 | local RI-K, `-qm.ri_k_loc boys` | base | 22-23 | 60.3, 60.3, 60.3 | 18.43 | 2882 | 10 | -8830.4646906671 | 13.8 |
| C64H130 | local RI-K, `-qm.ri_k_loc boys` | new | 21-23 | 56.6, 56.3, 56.2 | 14.51 | 2883 | 10 | -8830.4646906671 | 13.8 |
| (H2O)40 | dense RI-JK | base | 19-21 | 44.0, 44.2, 44.2 | 8.11 | 2770 | 11 | -10567.0531082738 | 8.4 |
| (H2O)40 | dense RI-JK | new | 20-23 | 42.5, 42.5, 42.5 | 6.48 | 2768 | 11 | -10567.0531082738 | 8.4 |
| (H2O)40 | local RI-K, `-qm.ri_k_loc boys` | base | 22-23 | 36.7, 36.7, 36.8 | 8.06 | 2156 | 11 | -10567.0531082998 | 8.6 |
| (H2O)40 | local RI-K, `-qm.ri_k_loc boys` | new | 20-21 | 35.2, 35.0, 35.0 | 6.41 | 2157 | 11 | -10567.0531082998 | 8.5 |
| C32H66 | dense RI-JK | base | 20-21 | 11.9, 11.9, 11.9 | 2.91 | 678 | 10 | -3839.8562094105 | 3.6 |
| C32H66 | dense RI-JK | new | 21-22 | 11.1, 11.1, 11.1 | 2.13 | 677 | 10 | -3839.8562094105 | 3.6 |
| aaa-bglc | dense RI-JK | base | 21-22 | 86.8, 86.8, 86.8 | 16.60 | 4376 | 14 | -11323.1670595789 | 14.8 |
| aaa-bglc | dense RI-JK | new | 23 | 83.5, 83.4, 83.7 | 13.32 | 4378 | 14 | -11323.1670595789 | 14.8 |

Wall: C64H130 dense -4.0 s (-3.3 %), local -3.9 s (-6.5 %); (H2O)40 dense -1.6 s (-3.7 %), local -1.7 s (-4.5 %); C32H66
-0.8 s (-6.7 %); aaa-bglc -3.3 s (-3.8 %). The wall difference is the setup difference; the builds are unchanged. The exact
path was not re-run in this campaign: with the 99.8 s (C64H130) and 39.9 s ((H2O)40) of the lever-1 campaign of the day
before, the local RI-K with Boys orbitals stands at R = 0.57 and 0.88 (0.60 and 0.92 before); a ratio across two
sessions, not a K1 measurement.

Energies: E_elec of base and new is the same to the ten printed decimals in all 36 converged runs and in the 24
one-iteration runs, with the same iteration counts. Peak RSS is unchanged (K6).

### 7.7 Verification

- Bits. `-qm.ri_3c_kernel reference` in the new binary against the baseline binary, 24 threads
  (`CURCUMA_QM_RI_KERNEL_HASH=1`): hashes of the metric, of L, of T before the solve, of J and K of the first build
  and the md5 of all SCF lines identical on C16H34, (H2O)20 and the trisaccharide; C64H130 and (H2O)40 with only the
  background factorisation (an intermediate binary): the same hashes of L, T, B, J, K as the baseline. So the
  factorisation beside the integrals changes no bit, and every changed bit comes from the kernel.
- `tables` against the baseline: SCF lines identical on C16H34 and (H2O)20, E_elec identical to ten decimals with
  other dE digits on the trisaccharide; the systems of 7.6 as stated there.
- Thread counts (C16H34, `-qm.scf_guess_idempotent false`, 1, 4, 24 threads): the hash of L equals the baseline's at
  each count; the hashes of T, J and K of the new kernel are the same at the three counts (K9 holds).
- `ctest -R qm_ri_kernel_3c` (new, H2O and formaldehyde): raw tensor of both kernels element by element in def2-SVP,
  def2-TZVP (f orbital shells, g fit shells) and with cartesian functions: max difference 4.4e-15, largest element 7.4,
  limit 1e-13; |dE| 0 at the printed digits; gradient max |dg| 2.5e-14 Eh/Bohr; batched storage, ri-mp2 and lmp2
  (their own RI setup) |dE| 0 at the printed digits; He120 chain (777600 of 70178400 blocks computed, pairs whose
  first blocks are screened); the default reports and equals `tables`; an unknown name fails loud.
- `ctest -R "qm_ri|qm_uhf|qm_hf|method_catalog" -j8`: 225 of 225 pass. Full `ctest -j8` (CPU-only build): 1644 of 1651
  pass. Failed: `xtb_cpscf`, `gfnff_charge_groups`, `cli_deltaml_04_label_consistency`, `cli_confsearch_05_seed_cold_bias`
  (known), `gfnff_cn_zero_guard` and `opt_lbfgs_atom_step_cap` (`No module named 'numpy'` in the system python), and
  `cli_gfnff_09_farfield_shortcut` (passes alone). With the baseline binary of `d7c2fb96` put into the same build
  directory the same six fail and `cli_gfnff_09` passes alone; none of them runs the RI code.

### 7.8 Contradictions with earlier documents, not tested

- Section 3 of this document (Nov 19) set the faster kernel aside as "about 3 s at C64H130, below the 5 s bar": the
  measured gain is 2.3 s there and 2.6 s at aaa-bglc. It also said a parallel Cholesky changes the bits of L: running the
  unchanged factorisation beside the integrals does not.
- Section 3 said a non-zero column has no leading block of zero rows. More precisely: 6-12 % of the kept columns have
  screened blocks; in the atom order they are scattered (flops 99.9 %), in a Schwarz-sorted order they would lead (7.3).
- P1 section 6.1 estimated 1.7 s (C64H130) and 0.45 s ((H2O)40) for a threaded Cholesky. Hidden instead: 1.88 s minus
  a wait of 0.33 s (0.11-0.47), and 0.51 s.
- The task assumed a dgemm peak of 1.07 TF/s as the reference for the solve: no run exceeded 0.95 TF/s (10.44 s at C64H130).
- The one-iteration runs of the probe series scatter by 0.4 s in the solve at C64H130; a single FP64 run of the probe
  binary had builds 4 % slower than the campaign runs (8677 against 8310 ms). Differences of that size at n = 1 mean nothing.

Not tested: other CPUs, BLAS libraries (OpenBLAS, threaded MKL: the factorisation thread would then run a threaded
BLAS beside the OpenMP team), a build without `-DUSE_BLAS=ON`, thread counts other than 1, 4, 24 for the bits and 24
for the times, an idle machine; def2-TZVP and larger bases beyond the two ctest molecules, elements beyond the second
period, ECP atoms, contracted fitting sets other than def2-universal-JKFIT; the FP32 (`-qm.ri_mixed_precision`), sparse
and batched setups beyond the ctests; Kohn-Sham and UHF timings; `-gpu cuda` (CPU-only build: the device paths take the
tensor of `fillRows`, not run); chains longer than C64H130, where the factorisation outlasts the integrals; the exact
path in the same session (K1 not re-measured). The FP32 probe is n = 1 on four systems.
