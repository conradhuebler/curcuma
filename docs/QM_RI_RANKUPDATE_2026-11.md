# RI-JK on the CPU: the rank update K += X X^T, profiled and tiled (Nov 20, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -R qm_ri_kernel_rankupdate`, section 6). Not ✅ TESTED.
> One machine (Intel Core Ultra 9 285K, 8P+16E, AVX2, 24 threads, MKL 2026.0 sequential, 256 GB, shared: the load before
> each run is in the tables). Human production testing is pending.

Question: after the column compaction ([QM_RI_COLCOMPACT_2026-11.md](QM_RI_COLCOMPACT_2026-11.md)) the dense rank update
K += X X^T is more than half of a CPU RI-JK build. Does it multiply exact zeros that can be left out, and if not, what
else is exact and pays?

Answer in short:

- **No exact restriction of the rank update exists.** It already uses the symmetry (one `dsyrk` on the lower triangle,
  n (n + 1) r flops per fit row), and X^Q = B^Q V has no exact zero at all: 0 of 3.6e8 elements at C32H66/def2-SVP, 0 of
  2.8e9 at C64H130. Block pairs whose contribution is below 1e-14 of max|K| carry 0.05-0.12 % of the flops. Nothing to skip.
- **Two exact changes are kept, both on by default with an opt-out** (together -11 % per build at C32H66 and at
  C64H130/def2-SVP, -7 % at C16H34/def2-TZVP, -1 to -4 % at (H2O)20 and C16H34/def2-SVP, benzene unchanged):
  `-qm.ri_rank_tile 160` updates each K slot in column panels of 160 columns (one SYRK on the diagonal block, one GEMM
  below it) instead of one SYRK on the whole triangle: the same flops at a higher rate (rank update 839 -> 916 GF/s at
  C32H66, 754 -> 816 at C64H130); `-qm.ri_row_blocks band` cuts the row blocks of the column-compact kernel where the band
  start of the rows changes, so X = B V multiplies fewer zeros inside the band (1.68 -> 1.38 executed per useful flop at
  C32H66, 1.78 -> 1.45 at C64H130).
- `-qm.ri_rank_tile 0 -qm.ri_row_blocks fixed` is the build of Nov 19 bit for bit.
- C64H130/def2-SVP whole run: 131.5 -> 120.2 s (n = 1). The integral-direct exact path (110 s, earlier documents) is still
  faster there.

Setup: branch `feature/qm-ri-rankupdate` on `f5f6285e` (`feature/qm`). CPU-only Release build,
`-DUSE_BLAS=ON -DBLA_VENDOR=Intel10_64lp_seq -DUSE_MARCH_NATIVE=ON -DUSE_AVX2=ON`, `MKLROOT` set (`ldd`: only
`libmkl_intel_lp64/sequential/core`). Baseline = the binary of `f5f6285e` from the same build directory, copied aside
before any edit; first check 737 ms per build at C32H66/def2-SVP (765 in the colcompact document: the fast path). HF,
`-qm.ri jk`, default thresholds, `-threads 24`, `-verbosity 2`, `-no_bmt`; "build" = the average of the
`RI-JK J/K builds` line (first build included), wall = the whole `curcuma -sp` call. Structures from
`scripts/qm_timing/geometries.py` (`alkaneN`, `benzene`, `waterN`). The timed binary differs from the committed code only
in help texts and comments (edited after the measurements); the ctest runs of section 6 used the committed code.

## 1. Profile of a steady-state build before the change

`CURCUMA_QM_RI_PROFILE=1` (kept in the code, section 4) prints per build the wall time of each part and, summed over the
24 threads, the time inside each phase of the batch loop. Baseline kernel, last build of the SCF, load 2-6:

| | C32H66/def2-SVP (n 778, naux 3588, r 129) | C64H130/def2-SVP (n 1546, naux 7140, r 257) |
|---|---|---|
| build, wall | 730 ms | 9400 ms |
| batch region (X and rank update, 24 threads) | 670 ms | 9161 ms |
| zeroing the 64 K slots (inside the region) | 15 ms | 39 ms |
| sum of the 64 K slots | 4 ms | 15 ms |
| J pass (stream over the compact tensor) | 53 ms | 216 ms |
| output (J scatter, K back to the caller's order) | 2 ms | 8 ms |
| thread s in the batch loop | 15.6 | 218.4 |
| - staging copy (rows of B into the block buffer) | 0.80 (5 %) | 3.9 (2 %) |
| - X = B V (two GEMMs per row block) | 6.5 (42 %) | 69.6 (32 %) |
| - g_Q (dot products) | 0.29 (2 %) | 5.1 (2 %) |
| - waiting for a K slot | 0.000 | 0.001 |
| - rank update (SYRK) | 8.0 (51 %) | 139.7 (64 %) |

Flops per build and rate (rate = flops x 24 / thread seconds of the phase, i.e. the rate of the average thread):

| | C32H66 | C64H130 |
|---|---|---|
| X = B V executed (what the GEMMs multiply) | 2.87e11 | 2.51e12 |
| X = B V useful (stored elements only) | 1.71e11 | 1.41e12 |
| executed / useful | 1.68 | 1.78 |
| X rate, executed / useful | 1058 / 629 GF/s | 866 / 487 GF/s |
| rank update, n (n + 1) r naux (all useful, X is dense) | 2.81e11 | 4.39e12 |
| rank update rate | 841 GF/s | 754 GF/s |
| whole build, executed / useful flops per wall second | 778 / 618 GF/s | 734 / 617 GF/s |

Reference: an L2-resident 256^3 dgemm repeated on all 24 threads runs at 1070-1106 GF/s sustained on this machine
([QM_RI_WHY_SLOWER_2026-11.md](QM_RI_WHY_SLOWER_2026-11.md), section 2); the same test inside the micro-benchmark of
section 3 gave 1084-1250 GF/s (the higher values within the first seconds after an idle phase).

Reading: the X step runs at the dense peak but wastes 40-44 % of its flops on zeros inside the band; the rank update
wastes nothing and runs at 70-77 % of the peak. The slots (zeroing, waiting, sum) are 3 % at C32H66 and below 1 % at
C64H130; the J pass is 7 % and 2 %.

## 2. What the rank update does, and why it cannot shrink exactly

- **Symmetry: used.** `rankUpdateBlocked` calls `selfadjointView<Lower>().rankUpdate`, which is one `dsyrk` with
  `-DUSE_BLAS=ON`: only the lower triangle, n (n + 1) k flops for a batch of k = (rows per batch) x r columns. A full GEMM
  would be twice that.
- **Zero blocks of X: none.** The zero pattern of B belongs to the orbital pair (m, k), not to Q (B = L^-1 (P|mk) is
  dense in Q), and every row m keeps at least its own diagonal pair; X^Q_mi = sum_k B^Q_mk V_ki with a delocalised
  canonical orbital i is therefore non-zero for every Q, m, i. Counted on the second build (`CURCUMA_QM_RI_PROFILE=2` of
  the probe, not kept): exact zeros in X 0 of 360,098,856 (C32H66) and 0 of 2,836,879,080 (C64H130).
- **Numerically negligible blocks: none worth a test.** Per batch and 48-row block I the Frobenius norm s_I of X; share of
  the rank-update flops in block pairs with s_I s_J < eps max|K| (max|K| = 7.19):

  | eps | 1e-16 | 1e-14 | 1e-12 | 1e-10 | 1e-8 | 1e-6 | 1e-4 |
  |---|---|---|---|---|---|---|---|
  | C32H66 | 0.00 % | 0.05 % | 0.25 % | 3.4 % | 21 % | 56 % | 86 % |
  | C64H130 | 0.05 % | 0.12 % | 1.4 % | 12 % | 42 % | 76 % | 94 % |

  Smallest block norm 2.1e-8 (C32H66), 5.8e-10 (C64H130), largest 3.4. Skipping at 1e-14 would save a tenth of a percent;
  what pays starts at 1e-8, which is the approximation `-qm.ri_sparse_threshold` already offers. Not built.

So the flop count n^2 r naux of the exact dense rank update stands. What is left is the rate at which it runs.

## 3. Why the rate is below the peak: micro-benchmark of the rank update alone

Throwaway program (not in the repository): 24 threads, the dynamic schedule with 64 K slots as in the kernel, every
batch a rank update with a fixed random Y (n x k), no X step; sustained runs of 2.7-3.9 s. GF/s over the wall time:

| variant | n 778, k 258 (C32H66) | n 1546, k 514 (C64H130) |
|---|---|---|
| one `dsyrk` per batch (the kernel so far) | 711-731 | 633-651 |
| one `dsyrk`, one K per thread instead of 64 slots | 875 | not run |
| full `dgemm` without symmetry (twice the flops; short run) | 754 | not run |
| column panels of 48 / 64 | 855-915 / 843-848 | - / 655-661 |
| column panels of 80 / 96 / 112 | 924-928 / 922-923 / 914-920 | - / 731-733 / 746-749 |
| column panels of 128 | 912-914 | 759-761 |
| column panels of 160 | 897-900 | 791-792 |
| column panels of 192 | 945 (other sweep, 128 gave 1016 there) | 788-806 |
| column panels of 200 / 208 / 224 / 240 | 706 / 702 / 696 / 678 (same sweep as 192) | 537 / 550 / 562 / 575 |
| panels of 96 resp. 160, rows also cut into chunks | within 3 % of the panels alone | within 2 % |
| panels, k cut into chunks of 129 resp. 257 | no gain (921; the unchunked call gave 1017 and 911 in that sweep) | lower (763-782 against 801-804) |
| L2-resident 256^3 dgemm, same flop count | 1249 | 1084 |

"Column panels of w": for J = [j0, j0 + w) one `dsyrk` on K[J, J] and one `dgemm` on K[j0 + w : n, J]: the same products,
the lower triangle only. Other shapes (panels of 96-192 against one `dsyrk`): n 700, k 260 (C16H34/def2-TZVP) 906-940
against 715; n 480, k 300 ((H2O)20) 953-961 against 899; n 394, k 260 (C16H34/def2-SVP) 951-958 against 951; n 114
(benzene) no difference.

Findings:

- The panel update is 23-28 % faster than the single `dsyrk` in isolation for n >= 700, and nothing for n <= 400.
- The rate falls off a cliff between a panel width of 192 and 200 (-25 to -33 %), at both sizes. That is a property of
  this MKL (2026.0, AVX2 code path, sequential): its `dgemm` evidently takes another code path when the result has 200 or
  more columns, and the single `dsyrk` of n >= 700 runs at the slow path's rate. Not derived, not looked up; measured.
- The machine state moves single numbers by up to 10 % (the same call 1016 and 912 GF/s in one sweep, the first runs
  after an idle phase being the fast ones), so only neighbours inside one sweep compare.
- Deeper batches (more fit rows per update: fewer passes over a K slot) in isolation, panels of 192 resp. 128: n 1546
  +4 % and +9 % at 4 and 8 rows (833, 874 against 801-804 GF/s); n 778 969 and 848 GF/s at 4 and 8 rows in a sweep in
  which 2 rows gave 1017 at its start and 911 at its end, so no statement beyond "8 rows is not faster".

## 4. What was built

**`-qm.ri_rank_tile <columns>`** (default 160; 0 = one SYRK, the old code bitwise; negative = error).
`rankUpdateBlocked` runs the panel update of section 3 with Eigen expressions on blocks of the K slot and on row ranges
of the staged batch, so it is `dsyrk` + `dgemm` with BLAS and Eigen's own kernels without. A basis with n <= tile takes
the single SYRK (benzene/def2-SVP: nothing changes, not even the bits). It applies to both schedules and to the packed
and the column-compact tensor; the sparse, classic, batched and FP32 loops keep their own rank updates. 160 and not 192:
192 was 1 % faster at C64H130 in the kernel (8294 against 8376 ms, n = 1) and is 8 columns from the cliff of this
library; 128 was 2 % slower than 192 there.

**`-qm.ri_row_blocks band|fixed`** (default `band`; `fixed` = whole shells, at least 48 rows, the old code bitwise;
other names = error). The kernel stages a row block I = [m0, m0 + w) from the smallest band start klo of its rows and
multiplies kc w + h w elements (kc = m0 + w - klo, h = m0 - klo). In a fixed block a row of a tight shell, whose band is
short, carries the zeros of the diffuse row next to it. `makeColCompactTables` (step 3b) now chooses the cuts by dynamic
programming over the row index, minimising the sum over blocks of kc w + h w + 500 with 12 <= w <= 96; blocks need not
end at a shell boundary. Executed elements per useful one, from the dumped non-zero patterns:

| pattern | C32H66/SVP | C64H130/SVP | (H2O)20/SVP | C16H34/TZVP |
|---|---|---|---|---|
| fixed blocks of >= 48 rows (Nov 19) | 1.68 | 1.78 | 1.52 | 1.45 |
| fixed blocks of >= 32 / 24 / 16 rows | 1.62 / 1.58 / 1.52 | 1.70 / 1.66 / 1.61 | 1.48 / 1.48 / 1.45 | 1.43 / 1.41 / 1.35 |
| cuts by band start, at least 12 rows, constant 1000 | 1.41 | 1.47 | 1.42 | 1.23 |
| the same, at least 4 rows, constant 200 | 1.18 | 1.19 | 1.35 | 1.12 |
| limit: every row its own band | 1.10 | 1.12 | 1.30 | 1.07 |
| the kept rule (12 rows, constant 500), from the profile | 1.38 (41 blocks) | 1.45 (89 blocks) | not printed | not printed |

The limit is not reached on purpose: blocks of 4-8 rows multiply fewer zeros and are not faster (section 5.3).

**`CURCUMA_QM_RI_PROFILE=1`** prints the numbers of section 1 for every build of the dynamic schedule (one line on
stdout). Timers only: no numerical path reads it.

Both switches are exact (no threshold); J and K differ from the old kernel in the last bits. The bitwise thread-count
independence of J and K is kept (section 6).

## 5. Measurements

### 5.1 Per build and wall, 24 threads

Interleaved baseline / new / new with `-qm.ri_rank_tile 0 -qm.ri_row_blocks fixed` ("opt-out"), n = 3 per cell (C64H130:
n = 1); load = 1-min load average before the runs of the row (mostly the tail of the previous runs); 11 builds per run
(benzene 9).

| system | n / naux | variant | load | build ms | wall s | E_elec (Eh) |
|---|---|---|---|---|---|---|
| benzene/SVP | 114 / 558 | baseline | 2.0 | 1.35, 1.29, 1.28 | 0.09 | -433.6724276570 |
| | | new | 2.0 | 1.29, 1.33, 1.28 | 0.09 | -433.6724276570 |
| | | new, opt-out | 2.0 | 1.31, 1.28, 1.38 | 0.09 | -433.6724276570 |
| C16H34/SVP | 394 / 1812 | baseline | 2.0-3.7 | 70.7, 71.2, 71.6 | 1.54, 1.55, 1.56 | -1642.7307197502 |
| | | new | 2.0-3.7 | 69.7, 70.2, 70.1 | 1.53, 1.56, 1.54 | -1642.7307197502 |
| | | new, opt-out | 2.0-5.4 | 71.2, 71.4, 72.0 | 1.56, 1.56, 1.57 | -1642.7307197502 |
| (H2O)20/SVP | 480 / 2260 | baseline | 5.4-9.6 | 206.8, 206.8, 208.8 | 3.75, 3.76, 3.87 | -3840.3398907391 |
| | | new | 6.9-9.6 | 205.2, 205.5, 200.6 | 3.75, 3.74, 3.79 | -3840.3398907391 |
| | | new, opt-out | 8.3-10.7 | 206.7, 207.0, 208.4 | 3.75, 3.77, 3.86 | -3840.3398907391 |
| C16H34/TZVP | 700 / 1812 | baseline | 11.8-15.7 | 232.8, 232.3, 233.3 | 5.08, 5.07, 5.09 | -1643.3920801433 |
| | | new | 12.4-14.5 | 216.4, 216.1, 216.5 | 4.90, 4.87, 4.89 | -1643.3920801433 |
| | | new, opt-out | 13.3-15.0 | 233.4, 233.7, 232.0 | 5.08, 5.09, 5.07 | -1643.3920801433 |
| C32H66/SVP | 778 / 3588 | baseline | 12.4-18.5 | 762.9, 762.7, 762.0 | 12.82, 12.80, 12.80 | -3839.8562094106 |
| | | new | 14.2-19.8 | 675.9, 676.3, 677.2 | 11.86, 11.87, 11.90 | -3839.8562094106 |
| | | new, opt-out | 14.8-19.6 | 763.1, 764.8, 764.8 | 12.81, 12.85, 12.85 | -3839.8562094106 |
| C64H130/SVP | 1546 / 7140 | baseline | 20.5 | 9366 | 131.5 | -8830.4646906521 |
| | | new | 23.7 | 8319 | 120.2 | -8830.4646906521 |
| | | new, opt-out | 22.2 | 9327 | 131.1 | -8830.4646906521 |

Change per build, new against baseline: benzene none (0.0 +- 0.05 ms), C16H34/SVP -1.6 %, (H2O)20 -1.7 %, C16H34/TZVP
-7.1 %, C32H66 -11.3 %, C64H130 -11.2 % (n = 1). The opt-out rows equal the baseline within 0.5 %.

The C32H66 baseline depends on the state of the machine: 733-745 ms in a run that follows an idle phase (load 2-9; four
such runs in this work), 762-766 ms inside a long series. Against the cool value the new default (670-676 ms in the same
state) is -8 to -9 %. The interleaved series is the comparison to trust; the size of the gain at C32H66 is 9-11 %.

Peak RSS: C32H66 3.72 -> 3.58 GB, C64H130 13.94 -> 13.70 GB, C16H34/TZVP 2.86 -> 2.95-3.04 GB, C16H34/SVP 1.03 -> 1.24-1.28 GB,
(H2O)20 unchanged. The increase on the two C16H34 runs comes mostly with the band blocks (C16H34/SVP 1.20-1.21 GB with them
alone, 1.07-1.11 GB with the tile alone) and does not appear in the build without BLAS (5.3). Hypothesis, not checked:
MKL's per-thread buffers for the new GEMM shapes.

### 5.2 The profile after the change

| | C32H66, old kernel | C32H66, new | C64H130, new (4 builds) |
|---|---|---|---|
| build, wall | 728 ms | 668 ms | 8282 ms |
| staging copy, thread s | 0.80 | 0.57 | 2.7 |
| X = B V, thread s | 6.48 | 6.03 | 56.5 (before 69.6) |
| X executed / useful flops | 1.68 | 1.38 | 1.45 (before 1.78) |
| X rate executed / useful, GF/s | 1064 / 633 | 936 / 680 | 869 / 601 (before 866 / 487) |
| rank update, thread s | 8.03 | 7.35 | 129.1 (before 139.7) |
| rank update rate, GF/s | 839 | 916 | 816 (before 754) |
| build, useful flops per wall second | 620 GF/s | 676 GF/s | 701 GF/s (before 617) |

In the kernel the panel update gains 8-9 % of the rank-update time, a third of what the micro-benchmark shows in
isolation: there the single `dsyrk` ran at 711-731 GF/s, in the kernel, alternating with the X step, at 839. The
thinner row blocks cost the X GEMMs 12 % of their rate at C32H66 (1064 -> 936 GF/s executed) and nothing at C64H130.

### 5.3 Each switch alone, and a build without BLAS

n = 2 per cell, interleaved, build ms. MKL build: load 16-23. Eigen build: the same source configured with
`-DUSE_BLAS=OFF` (Eigen's own kernels, `-march=native`), load 8-20.

| system | build | opt-out | tile only | band blocks only | both (default) |
|---|---|---|---|---|---|
| C16H34/SVP | MKL | 73.0, 73.3 | 74.3, 71.6 | 72.1, 70.3 | 73.0, 69.5 |
| (H2O)20/SVP | MKL | 209.2, 208.5 | 204.0, 202.9 | 207.7, 206.8 | 201.5, 200.8 |
| C16H34/TZVP | MKL | 233.8, 234.1 | 224.0, 224.7 | 228.0, 227.3 | 216.9, 216.0 |
| C32H66/SVP | MKL | 766.7, 765.5 | 716.2, 711.8 | 741.9, 743.4 | 676.9, 677.8 |
| C16H34/SVP | Eigen | 75.2, 75.8 | 74.3, 74.8 | 74.2, 73.9 | 73.5, 73.7 |
| C16H34/TZVP | Eigen | 256.4, 259.1 | 236.3, 236.3 | 251.9, 252.7 | 231.7, 230.2 |
| C32H66/SVP | Eigen | 877.7, 878.7 | 763.4, 763.5 | 861.9, 863.6 | 741.0, 742.1 |

C32H66 with MKL: tile -6.8 %, band blocks -3.1 %, both -11.6 %. With Eigen's kernels the tile gains more (-13 %; both
-15.6 %): the gain is not only the MKL code path of section 3. Both builds gain on every system measured; no case of a
loss was found. (The Eigen build at 878 ms is far from the 2240 ms the colcompact document reports for a build without
`USE_BLAS`; that binary was presumably built without `-march=native`. Not followed up.)

### 5.4 Constants and variants scanned in the kernel (probe with environment switches, removed)

Build ms; C32H66: 5 SCF iterations, n = 1-2, load 2-16, noise +-3 %; C64H130: 3 iterations, n = 1, load 11-24.

| variant | C32H66/SVP | C64H130/SVP |
|---|---|---|
| old kernel | 734-766 (6 runs) | 9409-9441 (4 runs) |
| tile 96 / 128 / 192, fixed blocks | 704 / 700, 708 / 703 | - / 8815 / 8569 |
| band blocks only: (constant, min rows) (200, 8) / (200, 4) / (1000, 12) / (0, 12) / (3000, 12) | 718 / 727 / 723 / 729 / 785 | not run |
| tile 128 + band (200, 8) / (200, 12) / (500, 8) | 678, 697 / 675 / 675 | - / 8481 / - |
| tile 160 + band (200, 12) | not run | 8376 |
| tile 192 + band (200, 12) | not run | 8294 |
| tile 192, fixed blocks, orbital columns of the X GEMMs cut into chunks of 160 | not run | 8531 (against 8569) |
| tile 192 + band (200, 12), column chunks of 129 / 86 | not run | 8281 / 8344 (against 8294) |
| tile 192 + band (200, 8), column chunks of 160 | not run | 8277 |
| tile 128 + band (200, 8) resp. tile 192 + band (200, 12), 4 fit rows per rank update instead of 2 | 688 (against 678, 697) | 8176 (against 8294) |
| the same with 1 row / 8 rows per rank update | 670 / 728 | 8679 / not run |

(H2O)20 and C16H34 (8 iterations, n = 2, tile 160): band (500, 12) 200.7-201.3 / 217.3-217.6 ms, (200, 12) 202.3-209.9 /
217.4, (200, 8) 208.4-218.4 / 219.0-220.0, against 206.9-210.1 / 233.9-234.1 for the old kernel. (500, 12) was taken.

## 6. Verification

- **Opt-out is the old code**: `-qm.ri_rank_tile 0 -qm.ri_row_blocks fixed` against the baseline binary: every printed SCF
  line of the C32H66 run identical; energy and gradient of the seven systems below identical to the last printed digit
  (dE = 0, max|dg| = 0).
- **Energies against the baseline binary** (5.1): E_elec identical to the 10 printed decimals for benzene, C16H34 (SVP,
  TZVP), (H2O)20, C32H66 (n = 3 each) and C64H130 (n = 1).
- **Gradients** (`-gradient -dump_gradient`, `-qm.scf_threshold 1e-10`, 24 threads; energy from the dump file, 17 digits),
  new default against the baseline binary:

  | system | layout | dE (Eh) | max abs dg (Eh/Angstrom) |
  |---|---|---|---|
  | benzene/SVP, HF | packed, one tile | 0 | 0 |
  | C16H34/SVP, HF | compact | +1.1e-12 | 1.1e-13 |
  | (H2O)20/SVP, HF | compact | +2.3e-12 | 7.4e-14 |
  | C16H34/TZVP, HF | compact | -2.7e-12 | 1.2e-13 |
  | C32H66/SVP, HF | compact | +3.2e-12 | 3.3e-13 |
  | C12H26/SVP, B3LYP (RKS) | compact | +4.5e-13 | 6.2e-14 |
  | C12H26/SVP, UHF triplet (`-spin 2`) | compact | -1.4e-12 | **5.9e-12** |

  Limits set for this work: 1e-10 Eh and 1e-12 Eh/Angstrom. Met everywhere except the gradient of the UHF triplet.
  That case does not separate the kernel from the SCF: its UHF SCF stops at dP = 5-6e-11 after 57-61 iterations
  (`-qm.scf_threshold 1e-12` does not converge in 100), and any rounding-level change of J/K moves its gradient by
  2-6e-12: the baseline binary against itself with `-qm.ri_schedule static` 2.5e-12, with `-qm.ri_colcompact false`
  6.1e-12; the new binary with the tile alone 2.9e-12, the band blocks alone 4.2e-12, tile 96 4.3e-12. The 1e-12 limit is
  therefore not demonstrated for UHF, and not shown to be violated by the kernel either.
- **Thread counts** (`CURCUMA_QM_RI_KERNEL_HASH=1`, `-qm.scf_guess_idempotent false`, MKL build, first build): the J and K
  hashes are identical at 1, 2, 4, 8, 16, 24 threads for C16H34/def2-SVP and at 4, 8, 16, 24 threads for C32H66/def2-SVP
  (three tiles resp. five, band blocks); on the He120 test chain at 1, 3, 4, 8 threads for tile 160 and tile 64.
- **Kernel against the classic loop** (`CURCUMA_QM_RI_KERNEL_CHECK=1`, He120 chain, 1/3/4/8 threads, tile 160 and 64):
  max|dJ| 1.8e-14, max|dK| 8.9e-15.
- **ctest** `qm_ri_kernel_rankupdate_formaldehyde`, `_benzene` (new): He120 chain default against tile 0 + fixed blocks
  |dE| <= 1e-10 (measured 0 to the printed digits), static schedule the same, first build against the classic loop
  <= 1e-11 at four thread counts for two tile widths, the setup line names the block rule; on the molecule tile 32
  against one SYRK for HF (packed and compact), B3LYP and UHF: |dE| <= 1e-10 Eh, gradient <= 1e-9 Eh/Bohr (measured
  <= 4.0e-13 Eh, <= 1.8e-12 Eh/Bohr); `-qm.ri_rank_tile -1` and `-qm.ri_row_blocks foo` fail loud.
  `qm_ri_kernel_fd_tiles_benzene` (new): the finite-difference gate of the assembled surface with
  `-qm.ri_rank_tile 32 -qm.ri_colcompact true` (four tiles, band blocks, compact tensor; the first FD run on a compact
  tensor): max deviation 2.95e-10 Eh/Bohr (tolerance 1e-7).
- `ctest -j6 -L "^(qm_ri|qm_ri_kernel|qm_ri_sparse|qm_ri_occk|qm_ri_qcomp|qm_mp2|qm_lmp2|qm_b3lyp|qm_dh|qm_uhf|qm_uks|qm_cosx)$"` with
  the final branch binary (CPU-only MKL build, all targets built, `CURCUMA` set): 432 of 432 pass, 24 of them `qm_gpu_*`
  tests that skip without a GPU plugin; `ctest -R method_catalog`: 2 of 2.

## 7. Dropped or measured without effect

- Restricting the rank update to non-zero blocks of X: there are none (section 2). Skipping batches or block pairs by
  norm at 1e-14 relative: 0.05-0.12 % of the flops, not built.
- SYRK instead of GEMM for the diagonal blocks: the update was a SYRK already; the panels keep a SYRK on each diagonal
  block.
- K slots: zeroing, waiting and summing are 3 % of a build at C32H66 and below 1 % at C64H130; slot count and layout
  unchanged. One K per thread instead of 64 slots was 20 % faster in the isolated micro-benchmark (875 against 711-731
  GF/s) but is the static schedule, which loses more through the P/E imbalance
  ([QM_RI_SPEED_2026-11.md](QM_RI_SPEED_2026-11.md)); not re-measured in the kernel.
- Batch depth (fit rows per rank update): 4 rows instead of 2 gave -1.4 % at C64H130 (n = 1) and nothing certain at
  C32H66; 8 rows and 1 row were slower in one of the two systems each. Rule unchanged (rows x r >= 256, at least 2).
- Cutting the panels in the row direction as well, or the k direction into chunks: no gain in the micro-benchmark.
- Cutting the orbital columns of the X GEMMs into chunks below 200 (to reach the same MKL path): no gain at C64H130.
- Row blocks down to 4 rows (1.18 executed per useful element instead of 1.38-1.45): slower than 8-12 rows, the GEMM rate
  falls faster than the flop count.
- Reordering the shells inside a block by reach, and staging one rectangle per (row block, column block) instead of
  one band: evaluated on the dumped patterns only (C32H66 and C64H130: reordered, cuts at 12 rows 1.25-1.29 with 56-107
  blocks; rectangles 1.30-1.33 with 3.3-3.6 times as many GEMM pairs); both stay above what the plain cuts reach with 4-row blocks, which
  already did not pay. Not built.
- FP32 rank update: not retried (no new evidence against the earlier result that FP32 CPU RI-JK is slower here).
- occ-RI-K, Q-index compression, low-rank dP: not touched ([QM_RI_EXPERIMENTS_2026-11.md](QM_RI_EXPERIMENTS_2026-11.md)).

## 8. Not tested

- Any other CPU, BLAS library or MKL version; AVX-512; thread counts other than 24 for timing. The cliff at 200 columns
  and the choice of 160 are from MKL 2026.0 sequential on this machine. With Eigen's own kernels the default gained on
  the three systems measured (5.3). OpenBLAS, AOCL and a threaded MKL were not run: if a build is slower with the
  default, `-qm.ri_rank_tile 0` restores the single SYRK.
- C64H130 with n > 1; anything larger; def2-TZVP beyond C16H34; molecules other than n-alkanes, (H2O)20, benzene and the
  He test chain (no 2D or 3D covalent system, no heavy elements, no diffuse basis). The band-block constants (500, 12,
  96) were chosen on C32H66, C64H130, C16H34 and (H2O)20 only.
- Timing of UHF/UKS, of gradients, of RI-MP2/LMP2/double hybrids (they do not use this kernel after the SCF), of the
  static schedule and of the packed tensor with tiles (`-qm.ri_colcompact false` with n > 160): correctness only (ctest),
  no timing.
- The other rank updates in `qm_ri.cpp` (classic kernel, sparse tensor, batched and FP32 builds, device path) still call
  one SYRK; whether the panel form helps them was not measured.
- `-gpu cuda`: CPU-only build; the device contractions do not run this kernel.
- An idle machine: every run shared the machine; the C32H66 baseline alone moves by 4 % with the machine state (5.1).
- The full ctest was not run (the RI labels and `method_catalog` only).

## Wall-time split at C64H130/def2-SVP after the Nov 2026 changes (Nov 20, 2026)

🤖 ⚙️ One run, n = 1, `release/` at 1efd393b, HF, `-qm.ri jk -threads 24`, load about 1 at the start, `-verbosity 2`
(note: without `-threads` the run is single threaded and took more than 10 minutes, aborted).

| part | s | share of 119 s |
|---|---|---|
| J/K builds (11 builds, 8.27 s each) | 91.0 | 76 % |
| RI setup (3-index 4.5, Cholesky 1.9, solve 11.2, rest) | 18.4 | 15 % |
| eigensolves | 5.3 | 4 % |
| remainder (basis, one-electron integrals, guess, start-up) | about 4 | 3 % |

The J/K builds are the only large part left; they run at the dgemm rate (see above), so a further factor needs fewer
flops, not a better kernel. The exact integral-direct path (110 s in the earlier session, not re-measured here) is
still about as fast as RI-JK at this size. Not measured: exact path on the same binary in the same session.
