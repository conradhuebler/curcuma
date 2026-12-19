# RI-JK on the CPU: column-compact tensor for the J/K builds (Nov 19, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -R qm_ri_kernel_colcompact`, section 5). Not ✅ TESTED.
> One machine (Intel Core Ultra 9 285K, 8P+16E, AVX2, 24 threads, MKL sequential, 256 GB, shared: the load before each
> run is in the tables). Human production testing is pending.

Question ([QM_RI_SETUP_2026-11.md](QM_RI_SETUP_2026-11.md), section 3, last item): the J/K builds stream and multiply the
exactly-zero columns of the fitted tensor B in every build (69 % of the packed columns at C32H66/def2-SVP, 84 % at
C64H130). How much of the build is that, and can it be removed without touching the other readers of the tensor?

Answer: new `-qm.ri_colcompact auto|true|false` (default `auto`). The CPU blocked kernel stores and multiplies only the
non-zero columns, in a reordered orbital basis in which they form a band. Per build at 24 threads against the baseline:
C64H130/def2-SVP 19.8 -> 9.3 s (-53 %; whole run 279 -> 131 s), C32H66/def2-SVP 1151 -> 765 ms (-34 %; 19.9 -> 12.8 s),
C16H34/def2-TZVP 290 -> 235 ms (-19 %), C16H34/def2-SVP 88 -> 72 ms (-19 %), (H2O)20 229 -> 208 ms (-9 %), (H2O)40 3381 ->
3026 ms (-10 %, against the packed kernel of the same binary); benzene keeps the packed tensor (`auto`), unchanged.
Tensor memory C64H130/def2-SVP 68.3 -> 11.0 GB (peak RSS 69.8 -> 14.0 GB). C64H130/def2-TZVP, whose packed tensor (218 GB)
is above the memory limit of this machine and ran `batched` before, now runs stored with 35.8 GB at 26.8 s per build.
The rank update K += X X^T stays dense and is now more than half of a build.

Setup of the measurement: branch `feature/qm-ri-colcompact` on `59747cd6` (`feature/qm`), CPU-only Release builds,
`-DUSE_BLAS=ON -DBLA_VENDOR=Intel10_64lp_seq -DUSE_MARCH_NATIVE=ON -DUSE_AVX2=ON` with `MKLROOT` set (`ldd`: only
`libmkl_intel_lp64/sequential/core`; `nm qm_ri.cpp.o` lists `dgemm_`, `dsyrk_`, `dtrsm_`). Baseline = `59747cd6` built
with the same options from an exported tree. HF, `-qm.ri jk`, default thresholds, `-threads 24`, `-verbosity 2`,
`-no_bmt`; "build" = the average of the `RI-JK J/K builds` line (first build included), wall = the whole `curcuma -sp`
call. Structures from `scripts/qm_timing/geometries.py` (`alkaneN`, `benzene`, `waterN`), as in the setup document.

**Build trap found on the way:** `USE_BLAS` is `OFF` by default in `CMakeLists.txt`. A build configured with only
`BLA_VENDOR` and `MKLROOT` links MKL and never calls it from Eigen: the RI kernel then runs Eigen's own products (C32H66
2240 instead of 1150 ms per build here) and its bits depend on the thread count (section 6). Every number below is from
`-DUSE_BLAS=ON` builds; the first measurements of this work were taken on the wrong binary and were repeated.

## 1. What a zero column contributes

A packed column (m, k) belongs to one orbital shell pair. When that pair fails the Schwarz screen
(`-qm.eri_screening`, 1e-12) for every auxiliary shell, `RIJK::fillRows` never writes the column: it is exactly 0.0 in
(P|mk), and B = L^-1 (P|mk) of a zero column is zero (with `-qm.ri_fit_solve compact`, the default, it is not even
solved). What the build does with such a column, term by term (`RIJK::buildStoredBlocked`):

- X^Q = B^Q V (n x r, V = sqrt(2) C_occ): the element B^Q_mk enters row m as B^Q_mk V_k. and, for k < m, row k as
  B^Q_mk V_m.. A zero element adds exactly nothing to either. X^Q itself is dense: X^Q_mi is a half-transformed
  integral with a delocalised canonical orbital i.
- g_Q = sum_i s_i v_i . X^Q_i: a function of X^Q only.
- K = sum_Q sum_i s_i X^Q_i X^Q_i^T (SYRK): dense, no column of B appears. Nothing to remove here.
- J_mk = sum_Q g_Q B^Q_mk: exactly 0 for a zero column (a sum of zeros).

So the contraction X = B V and the J stream can run on the non-zero columns only and give the same mathematics; the
rank update cannot shrink (with canonical orbitals). What changes numerically is the summation order inside the GEMMs
(another operand shape, another orbital order) and inside the J and g sums: rounding, no threshold.

## 2. Profile before the change (C32H66/def2-SVP, n 778, naux 3588, r 129, 24 threads)

Thread-seconds summed over the 24 threads per build (temporary timers, removed), load 8-20, packed kernel: staging copy
and the two GEMMs per row block 13.8-15.0 s, rank update (SYRK) 7.5-7.8 s; then, wall, the K slot sum and the J pass
177-179 ms; build 1108-1153 ms. Of the wall time: staging and GEMMs 52 %, SYRK 28 %, slot sum and J pass 16 %.

## 3. Design

**Storage.** `RIJK::m_Tc` (nfit x nnz) holds the non-zero columns; the packed `m_T` is then empty. The setup decides
after the Schwarz screen, writes the integrals straight into their compact column (`fillRows` with a column map) and
solves B = L^-1 T on chunks of 256 consecutive stored columns. The packed tensor is never allocated, so the peak
memory of the setup shrinks too. The memory test of `-qm.ri_storage` uses the compact size: `auto` keeps `stored` where
the packed tensor would have gone to `batched`, and `-qm.ri_mixed_precision auto` prefers the compact FP64 tensor to the
FP32 one when it fits.

**Kernel order.** In the caller's orbital order the non-zero columns are scattered: the atoms of a chain need not be
numbered along it (the generator used here writes all C, then all H). The compact tensor is stored in a permuted
orbital order: the orbital shells in reverse Cuthill-McKee order of the graph of kept shell pairs
(`makeColCompactTables`), which makes the pattern a band, as narrow as the molecule allows. Only `qm_ri.cpp` sees the
permutation: V is gathered into kernel order per build, K and J are returned in the caller's order.

**Kernel** (`stageBatchCompact`): the packed kernel on a band, with the same batches, slots and schedule. Per fit row
and row block I = [m0, m0 + w) (whole shells, at least 48 functions) the stored runs of the block's rows are staged into
A (kc x w) for the columns [klo, m0 + w), klo = the first column that is non-zero for a row of the block;
X[I, :] = A^T V[klo : m0 + w, :] and X[klo : m0, :] += A[0 : m0 - klo, :] V[I, :], both in place. The packed kernel is
the case klo = 0. J = B^T g runs over the stored columns and is scattered into the packed J.

**Consumers.** RI-MP2, LMP2 (global fit), the double hybrids' RI-PT2 and the RI gradient read the tensor through
`tensorRows()` and `unpackRow()`, which serve both layouts; `coulomb()` (a build without K, COSX) and the first loop of
`gradientDensities` sum over the stored columns. `tensor()` (the packed matrix itself, used by the device upload) expands
the compact tensor to the packed layout on its first call and drops the compact copy; both exist during that copy, and
above `-qm.ri_max_memory_mb` it throws instead. No CPU path calls it with a compact tensor.

**Where it does not apply** (the packed tensor or the mode's own layout is used; with `-qm.ri_colcompact true` a warning
names the reason, with `auto` the reason is in the setup line at verbosity 3): `-qm.ri j`, `-qm.ri_metric eigen` (also the
fallback after a failed Cholesky: the compact tensor is expanded), `-qm.ri_storage batched`, `-qm.ri_fit_radius`,
`-qm.ri_sparse_threshold`/`-qm.ri_occ_threshold`/`-qm.ri_qcomp_threshold`, `-qm.ri_mixed_precision true`,
`-qm.ri_kernel classic`, `-gpu` with device contractions (they upload the packed tensor), `CURCUMA_QM_RI_DUMP`.
`auto` also keeps the packed tensor with `-qm.ri_fit_solve skip|all` (those ask for the bits of the old solve) and
above 85 % non-zero columns (section 4.2), unless only the compact tensor fits the memory limit.

**Not bitwise.** B in compact storage has the bits of `-qm.ri_fit_solve compact`; J and K differ from the packed
kernel in the last bits (first build against the classic loop on the test chain: max|dJ| 1.8e-14, max|dK| 1.0e-14).

## 4. Measurements

### 4.1 Per build and wall, 24 threads

n = 2 per cell (C64H130 and (H2O)40: n = 1), interleaved baseline / new / new with `-qm.ri_colcompact false`; load =
1-min load average before the run (mostly the tail of the previous run). 11 builds in every run except benzene (9) and
(H2O)40, C64H130/TZVP (12).

| system | n / naux | non-zero columns | variant | load | build ms | setup s | wall s | E_elec (Eh) | printed SCF lines vs baseline |
|---|---|---|---|---|---|---|---|---|---|
| benzene/SVP | 114 / 558 | 99.2 % | baseline | 5.0, 17.2 | 1.26, 1.28 | 0.03, 0.03 | 0.09, 0.09 | -433.6724276570 | - |
| | | | new (auto: packed) | 5.0, 17.2 | 1.39, 1.37 | 0.03, 0.03 | 0.09, 0.09 | -433.6724276570 | identical |
| | | | new, `false` | 5.0, 17.2 | 1.40, 1.30 | 0.03, 0.03 | 0.08, 0.09 | -433.6724276570 | identical |
| C16H34/SVP | 394 / 1812 | 54.4 % | baseline | 5.0, 17.2 | 88.1, 88.6 | 0.62, 0.64 | 1.87, 1.92 | -1642.7307197502 | - |
| | | | new (compact) | 5.0, 17.2 | 72.7, 71.0 | 0.50, 0.51 | 1.57, 1.60 | -1642.7307197502 | differ |
| | | | new, `false` | 4.6, 17.7 | 89.0, 88.0 | 0.59, 0.60 | 1.84, 1.86 | -1642.7307197502 | differ |
| (H2O)20/SVP | 480 / 2260 | 61.4 % | baseline | 4.6, 17.7 | 228.0, 229.7 | 1.27, 1.30 | 4.22, 4.32 | -3840.3398907391 | - |
| | | | new (compact) | 4.3, 18.2 | 207.1, 208.6 | 1.04, 1.07 | 3.78, 3.87 | -3840.3398907391 | identical |
| | | | new, `false` | 5.9, 17.2 | 226.7, 229.5 | 1.17, 1.21 | 4.11, 4.21 | -3840.3398907391 | identical |
| C16H34/TZVP | 700 / 1812 | 55.0 % | baseline | 7.4, 17.8 | 288.2, 292.2 | 1.76, 1.80 | 6.03, 6.13 | -1643.3920801433 | - |
| | | | new (compact) | 6.9, 16.4 | 237.5, 233.3 | 1.34, 1.37 | 5.03, 5.07 | -1643.3920801433 | identical |
| | | | new, `false` | 8.2, 15.2 | 288.8, 292.6 | 1.54, 1.58 | 5.81, 5.92 | -1643.3920801433 | identical |
| C32H66/SVP | 778 / 3588 | 30.6 % | baseline | 9.7, 15.9 | 1150, 1152 | 5.72, 5.68 | 19.87, 19.86 | -3839.8562094106 | - |
| | | | new (compact) | 13.7, 16.8 | 766.1, 764.0 | 2.92, 2.90 | 12.86, 12.81 | -3839.8562094106 | differ |
| | | | new, `false` | 15.8, 18.4 | 1149, 1152 | 3.43, 3.47 | 17.59, 17.66 | -3839.8562094106 | differ |
| C64H130/SVP | 1546 / 7140 | 16.2 % | baseline | 22.0 | 19803 | 50.1 | 279.4 | -8830.4646906521 | - |
| | | | new (compact) | 19.7 | 9310 | 18.5 | 131.0 | -8830.4646906521 | differ |
| (H2O)40/SVP | 960 / 4520 | 42.5 % | new (compact) | 22.6 | 3026 | 8.13 | 47.2 | -10567.0531082738 | - |
| | | | new, `false` | 21.0 | 3381 | 9.28 | 52.7 | -10567.0531082738 | differ |
| C64H130/TZVP | 2764 / 7140 | 16.4 % | new (compact) | 21.7 | 26829 | 52.5 | 439.7 | -8833.1015971285 | - |

"differ" = other digits in the dE/|g|/dP columns of some iteration; E_elec agrees to the 10 printed decimals in every
pair. The `false` rows differ from the baseline too where the fit solve changed bits (default `compact`, step 0).
Benzene: 9 builds of 1.3 ms; the 0.1 ms between the rows is run-to-run scatter (an earlier pass gave baseline 1.32, 1.37
and new 1.30, 1.35), the build runs the same packed code in all three. The C64H130 baseline is one run at load 22.

The setup gain of the "new" rows is two things: the default `-qm.ri_fit_solve compact` (step 0 of this branch, the
`false` rows have it too) and the smaller tensor (zero-fill, no gather and scatter around the solve).

### 4.2 Where compact pays: the `auto` rule

`-qm.ri_colcompact true` against `false`, same binary, 24 threads, n = 2, load 8-15:

| system | n | non-zero | band / stored | build ms compact | build ms packed | change |
|---|---|---|---|---|---|---|
| C64H130/SVP (vs baseline, n = 1) | 1546 | 16.2 % | 1.96 | 9310 | 19803 | -53 % |
| C32H66/SVP (4.1) | 778 | 30.6 % | 1.88 | 766, 764 | 1149, 1152 | -34 % |
| C24H50/SVP | 586 | 39.2 % | 1.85 | 280.1, 285.5 | 382.6, 400.3 | -28 % |
| (H2O)40/SVP (n = 1) | 960 | 42.5 % | 2.29 | 3026 | 3381 | -10 % |
| C16H34/SVP | 394 | 54.4 % | 1.72 | 72.7, 72.1 | 90.0, 87.7 | -19 % |
| C16H34/TZVP (4.1) | 700 | 55.0 % | 1.58 | 237.5, 233.3 | 288.8, 292.6 | -19 % |
| (H2O)20/SVP | 480 | 61.4 % | 1.67 | 208.6, 209.6 | 228.1, 228.8 | -8 % |
| C12H26/SVP | 298 | 66.7 % | 1.52 | 29.5, 29.5 | 33.2, 33.8 | -12 % |
| (H2O)10/SVP | 240 | 68.6 % | 1.70 | 16.6, 16.8 | 18.5, 18.6 | -10 % |
| C8H18/SVP | 202 | 83.5 % | 1.37 | 8.34, 8.53 | 9.05, 8.89 | -6 % |
| benzene/TZVP | 222 | 99.2 % | 1.21 | 7.01, 7.11 | 6.79, 6.90 | +3 % |
| benzene/SVP | 114 | 99.2 % | 1.39 | 1.40, 1.39 | 1.27, 1.34 | +7 % |

"band / stored" = elements the kernel multiplies per stored one (zeros inside the band). The chains gain more than the
water clusters at the same fraction: in a compact 3D molecule the band is wide ((H2O)40: 0.425 x 2.29 = 97 % of the
packed triangle is still multiplied; the gain there is the J pass, the staging copy and the smaller tensor). Compact
wins wherever columns are missing and loses 3-7 % (of 1-7 ms) where 99 % are there: the permutation and the run-wise
staging then buy nothing. `auto` uses the compact tensor up to 85 % non-zero columns; nothing was measured between 84 % and 99 %, so the
threshold is a guess inside that gap. `true` and `false` override it.

### 4.3 Variants measured and what was kept

C32H66/def2-SVP, 24 threads, build ms; (H2O)20 and (H2O)40 where they decided:

| variant | multiplied / stored (C32) | C32H66 | (H2O)20 | (H2O)40 |
|---|---|---|---|---|
| packed kernel | - | 1108-1153 | 225-230 | 3381-3390 |
| gather kernel, natural order, blocks of 48 | 1.91 | 932 (n = 1) | | |
| gather kernel, clustered order, blocks of 48, 2 fit rows per rank update | 1.65 | 847-868 | 238-248 | 3922 (n = 1) |
| same, blocks of 32 / 24 / 64 | 1.44 / 1.36 / 1.90 | 864 / 877-880 / 948-949 | | |
| same, blocks of 48, 4 / 8 / 16 / 32 fit rows per rank update | 1.65 | 838-842 / 794-823 / 763-807 / 800-813 | 240-247 (11 rows) | 3781 (11 rows, n = 1) |
| gather kernel with X transposed (scatter as column adds), 16 rows | 1.65 | 824-856 | 240-248 | 3703 (n = 1) |
| band kernel on the natural order | 2.65 | 871 (n = 1) | 212 (n = 1) | |
| band kernel, reverse Cuthill-McKee order, 2 rows per rank update (**kept**) | 1.88 | 731-766 | 207-210 | 3026 (n = 1) |
| same, 8 / 16 rows per rank update | 1.88 | 721-746 / 722-740 | 217-219 (11 rows) | |

"Gather kernel" = the first working version: per row block the union of the rows' non-zero columns (gathered rows of
V, one copy per block), the transposed half scattered back into X; "clustered" = shells grouped into row blocks by a
greedy clustering of their partner sets. Deeper rank updates (more fit rows per SYRK, fewer passes over a K slot of
n^2 doubles) helped the gather kernel at n 778 by 6 % and cost 9 % at n 394; with the band kernel the gain at n 778 is
1-3 % and the loss on the smaller systems remains (C16H34 70.6 -> 77.0 ms), so the batch rule of the packed kernel
(nq r >= 256) was kept for both.

The gather kernel was 26-30 % faster than the packed kernel on C32H66 and 6-16 % SLOWER than it on the water clusters:
in a 3D molecule the union consists of many short runs, the scatter cost 40 % of the GEMM time at (H2O)40
(thread-seconds per build: GEMMs 39, scatter 15, SYRK 26; packed kernel: staging and GEMMs 46, SYRK 26) and the
gathered copies of V (one per row block, 12 MB together) left the L2 cache. Holding X transposed, so that the scatter
becomes contiguous column adds, recovered 2-5 % there and lost 3 % on C32H66. The band kernel has neither the gather nor
the scatter; it multiplies more zeros (1.88 instead of 1.65 per stored element at C32H66) and is still faster on every
system measured. The gather kernel, the clustering and the transposed layout were removed from the code.

### 4.4 Memory

Stored FP64 tensor (`QM: RI naux` line); RSS = peak of the whole run.

| system | packed tensor | compact tensor | peak RSS baseline / new |
|---|---|---|---|
| C16H34/SVP | 1.13 GB | 0.61 GB | 1.49 / 0.96 GB |
| (H2O)20/SVP | 2.09 GB | 1.28 GB | 2.83 / 2.05 GB |
| C16H34/TZVP | 3.56 GB | 1.96 GB | 4.29 / 2.76 GB |
| C32H66/SVP | 8.70 GB | 2.66 GB | 9.62 / 3.72 GB |
| (H2O)40/SVP | 16.7 GB | 7.08 GB | 17.9 (new, `false`) / 8.66 GB |
| C64H130/SVP | 68.3 GB | 11.0 GB | 69.8 / 14.0 GB |
| C64H130/TZVP | 218 GB (above the 209-213 GB limit of this machine: `batched` before) | 35.8 GB | not run / 42.5 GB |

Beside the tensor as before: the 64 K slots of the dynamic schedule (64 n^2 doubles: C64H130/SVP 1.2 GB, C64H130/TZVP
3.9 GB) and per thread the staged batch. New: the run tables (8 bytes per stored column plus a few ints per run) and V
in kernel order (n r doubles). `tensor()` on a compact tensor (device upload only, which `-gpu` avoids by not using
compact storage) needs packed + compact during the copy.

## 5. Verification

- **Energies against the baseline binary** (24 threads, section 4.1): E_elec identical to the 10 printed decimals for
  benzene, C16H34 (SVP, TZVP), (H2O)20, C32H66, C64H130; (H2O)40 against `-qm.ri_colcompact false` likewise.
- **Gradients** (`-gradient -dump_gradient`, tight SCF, 24 threads; energy from the dump file, 17 digits; new = default
  `auto`), new against the baseline binary / new against `-qm.ri_colcompact false`:

  | system | layout (auto) | dE (Eh) | max abs dg (Eh/Angstrom) |
  |---|---|---|---|
  | benzene/SVP, HF | packed | +5.7e-14 / 0 | 5.0e-14 / 0 |
  | C16H34/SVP, HF | compact | -4.5e-13 / -2.3e-12 | 9.7e-14 / 1.2e-13 |
  | (H2O)20/SVP, HF | compact | -2.3e-12 / -2.7e-12 | 1.8e-13 / 1.1e-13 |
  | C16H34/TZVP, HF | compact | -2.1e-12 / -1.4e-12 | 1.6e-13 / 2.1e-13 |
  | C32H66/SVP, HF | compact | -1.8e-12 / +9.1e-13 | 3.4e-13 / 4.4e-13 |
  | C12H26/SVP, B3LYP (RKS) | compact | -4.5e-13 / -2.3e-13 | 8.5e-14 / 1.3e-13 |
  | C12H26/SVP, UHF triplet (`-spin 2`) | compact | +1.1e-12 / +6.8e-13 | 5.7e-13 / 5.8e-13 |

  All below the limits set for this work (1e-10 Eh, 1e-12 Eh/Angstrom). Wall time of the C32H66 gradient run: 61.4 s
  baseline, 41.9 s new (n = 1).
- **Correlated methods on the rows of the compact SCF tensor** ("RI tensor of the SCF reused" in the log), total energy,
  new against baseline / against `false`: RI-MP2 C12H26/SVP 0 / 0 (12 printed decimals); b2plyp C12H26/SVP (RI-PT2) 0 / 0;
  LMP2 C8H18/SVP with `-qm.lmp2_fit global` 0 / -1.0e-12 Eh.
- **Kernel against the classic loop** (`CURCUMA_QM_RI_KERNEL_CHECK=1`, first build, He120 test chain, 1/3/4/8 threads):
  max|dJ| 1.8e-14, max|dK| 1.0e-14.
- **Storage decisions** ((H2O)20/SVP, packed 2087 MB, compact 1282 MB; benzene/TZVP, 110.5 / 109.6 MB), run once each:
  `-qm.ri_max_memory_mb 1500`: compact stored (before: batched); the same with `-qm.ri_mixed_precision auto`: compact
  FP64, no FP32 tensor; with `-qm.ri_colcompact false -qm.ri_storage stored`: error naming 2087 MB; limit 1000 with
  `stored`: error naming the compact size and the packed column count; limit 1000 with `auto` storage: batched, same
  E_elec (...7392); benzene/TZVP (99.2 % non-zero, above the `auto` threshold) with limit 110: compact, because only
  it fits; `-qm.ri_colcompact true` with `-qm.ri_metric eigen`, `-qm.ri_sparse_threshold 1e-8`, `-qm.ri_mixed_precision
  true`, `-qm.ri_storage batched`, `-qm.ri_kernel classic`: each runs its own layout and prints the warning with the reason.
- **ctest** `qm_ri_kernel_colcompact_formaldehyde`, `_benzene` (new): He120 chain auto vs `false` |dE| <= 1e-10, compact
  first build vs classic <= 1e-11 at 1, 3, 4, 8 threads; forced `true` vs `false` on the molecule: HF, B3LYP, UHF energy
  and gradient (<= 1e-10 Eh, 1e-9 Eh/Bohr; measured on benzene <= 3.4e-13 Eh, 9.3e-13 Eh/Bohr), RI-MP2 and b2plyp on the
  SCF tensor <= 1e-10 Eh, LMP2 <= 1e-9 Eh (measured -6.9e-11); warning with the classic kernel; unknown name fails loud.
  `qm_ri_kernel_fitsolve` adapted to the new default of the fit solve (skip == all bitwise, default == compact bitwise).
- `ctest -j6 -L "^(qm_ri|qm_ri_kernel|qm_ri_sparse|qm_ri_occk|qm_ri_qcomp|qm_mp2|qm_lmp2|qm_b3lyp|qm_dh|qm_uhf|qm_uks|qm_cosx)$"` with the branch binary (CPU-only build, all targets built, `CURCUMA` set): 429 of 429 pass, 24 of them `qm_gpu_*` tests that skip without a GPU plugin; `ctest -R method_catalog`: 2 of 2. A first pass with only the `curcuma` target built failed 227 tests for missing helper executables (`test_qm_dh`, `dump_qm_energy`, ...), not for results. The full ctest was not run.
- The finite-difference gate of the assembled surface was not run on a compact tensor: `qm_ri_kernel_fd_*` (H2O,
  benzene) use the default, which is the packed tensor for these molecules. What stands in for it: the compact gradient
  equals the packed one to 6e-13 Eh/Angstrom on five systems (table above), and the packed one passes the gate.

## 6. Thread-count independence of the J/K bits, re-measured

The setup document reported that the baseline's first-build hash at C16H34/SVP differs between 1, 4 and 24 threads.
Re-measured on C16H34/def2-SVP (`CURCUMA_QM_RI_KERNEL_HASH=1`, which now also prints hashes of the inputs P, V, B and of
the metric, its Cholesky factor and the raw tensor):

| build | start density | 1 / 2 / 4 / 8 / 16 / 24 threads |
|---|---|---|
| `-DUSE_BLAS=ON` (MKL): baseline, new packed, new compact | `-qm.scf_guess_idempotent false` | P, V, metric, L, raw T, B, J, K identical at all six counts (each variant its own J, K) |
| `-DUSE_BLAS=ON`: baseline and new | default (idempotent projection), 1 / 4 / 24 | B identical; P and V differ between the three counts, so J and K differ |
| `USE_BLAS=OFF` (Eigen kernels), packed | `-qm.scf_guess_idempotent false` | P, V, metric, raw T identical; L differs between <= 16 and >= 20 threads (so B, J, K); K at 1 thread differs from 2-16 with identical inputs; the 1-thread K also changed when an unrelated environment variable was set |

Reading:

- The kernel claim holds where it was made: with MKL, J and K of the first build are bitwise independent of the thread
  count when the inputs are the same, for the packed and for the compact kernel.
- The difference the setup document saw is the input: the default start density is projected onto its natural
  orbitals (`projectIdempotent`) with the threaded eigensolver, whose result depends on the thread count. The hash must
  be taken with `-qm.scf_guess_idempotent false` (the Nov 8 document says so; the setup document's runs did not).
- Without `-DUSE_BLAS=ON` the claim is false: Eigen's own GEMM/SYRK/TRSM kernels and its Cholesky choose their blocking
  from the number of threads (`Eigen::nbThreads()` follows `omp_set_num_threads`), so the bits depend on it even in a
  single-threaded call. Not investigated further (which kernel, whether alignment plays a part at 1 thread).

`qm_methods/CLAUDE.md` now states both conditions. Not changed: the SCF as a whole is bitwise reproducible only at a
fixed thread count (eigensolver, start density), as before.

## 7. Dropped or not done

- Gather/scatter kernel on the natural or a clustered order, transposed X, other block sizes, deeper rank updates:
  measured, section 4.3.
- Reducing the rank update: not possible exactly with canonical orbitals (section 1); the approximate routes are the
  existing opt-in `-qm.ri_sparse_threshold` and the inactive occ-RI-K.
- Narrowing the band per row instead of per row block (a tight shell needs fewer columns than the diffuse one next to
  it; 1.5-1.9 multiplied elements per stored one remain): not built. Blocks of 24 or 32 rows had less of it and were not
  faster in the gather kernel; not re-measured for the band kernel. Built on Nov 20 2026 as `-qm.ri_row_blocks band`
  ([QM_RI_RANKUPDATE_2026-11.md](QM_RI_RANKUPDATE_2026-11.md)); the finite-difference gate below runs on a compact tensor since then.
- Column-compact storage for the FP32 tensor, the device upload and the batched rows: not done (other layouts and
  kernels; the device kernel would need the run tables).
- `USE_BLAS` default in `CMakeLists.txt`: not changed (TODO.md).

## 8. Not tested

- Other CPUs, BLAS libraries (OpenBLAS, AMD, AVX-512), thread counts other than 1-24, an idle machine. The `auto`
  threshold is from this machine only.
- Molecules other than n-alkanes, water clusters, benzene and the He test chain: no 2D or 3D covalent system (graphene
  flake, protein fragment), no folded chain, no heavy elements or ECPs, no diffuse (aug-) basis. Reverse Cuthill-McKee
  was not compared with another bandwidth ordering.
- C64H130 and (H2O)40 with n > 1; def2-TZVP beyond C16H34 except the one C64H130 run.
- `-gpu cuda` (CPU-only build): the engine switches compact storage off when device contractions are requested; that
  branch was compiled, not run. `tensor()` expansion: not reached by any CPU path, exercised by no test.
- Open shell, Kohn-Sham, RI-MP2, LMP2 and b2plyp on the compact tensor: the ctest molecules and the runs of section 5,
  no timing.
- `-opt`/`-md` with compact storage beyond single gradients (each geometry rebuilds the tables; their cost is inside the
  setup time of section 4.1, not measured separately).
- Not triggered by any run: the Cholesky failure with a compact tensor (expansion and eigen fallback) and the throw of
  `tensor()` above the memory limit. The memory-driven choices were run once each on small systems with an artificial
  limit (section 5), never at a real limit.
