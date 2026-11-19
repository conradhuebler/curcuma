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
