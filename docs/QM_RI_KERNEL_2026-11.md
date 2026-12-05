# Blocked CPU RI-JK J/K kernel, `-qm.ri_kernel blocked` (Nov 6, 2026)

> 🤖 AI-generated code and measurement, ⚙️ machine-tested (`ctest -L qm_ri_kernel`). Not ✅ TESTED. Tuned and timed on
> ONE machine (Intel Core Ultra 9 285K, 8 P + 16 E cores, AVX2, no AVX-512, MKL sequential under OpenMP). Human
> production test pending.

Switch `-qm.ri_kernel classic|blocked`; `blocked` is the default since Nov 8 2026 (`classic` = the loop of Oct 2026,
bitwise unchanged; the default decision, a thread-count-independent schedule and the idempotent first build:
[QM_RI_SPEED_2026-11.md](QM_RI_SPEED_2026-11.md)). This document describes the opt-in state of Nov 6 2026. It only
changes the CPU J/K build on the stored FP64 tensor (`RIJK::build` in `src/core/energy_calculators/qm_methods/qm_ri.cpp`,
new `RIJK::buildStoredBlocked`). Batched, FP32 (`-qm.ri_mixed_precision`), local-fit and device builds, the RI gradient
densities and the RI-MP2/LMP2 users of `tensor()` do not read it. Motivation and the earlier profile:
[QM_EXCHANGE_BENCHMARK_2026-11.md](QM_EXCHANGE_BENCHMARK_2026-11.md).

## What the blocked kernel does differently

Same quantities (X^q = B^q V, g_q = Tr(B^q P), K = sum_q X^q X^q^T, J = sum_q g_q B^q), other order of operations:

| Step | classic | blocked |
|---|---|---|
| X^q = B^q V | packed row copied into the upper triangle of a full n x n buffer (4-5 MB, larger than L2), one `dsymm` (MKL packs the buffer again) | row block of 48 rows of the packed triangle staged into a 48 x m1 buffer (<= 0.3 MB, in L2), two `dgemm` per block: X[m0:m1] = A^T V[0:m1], X[0:m0] += A[0:m0] V[m0:m1] |
| J | J_p += g_q B^q_p per fit row into a thread-private n(n+1)/2 array (one read-modify-write of 2-2.4 MB per row) | J = B^T g after the K loop, column chunks, Q summed in order (one more stream over B, J chunk in L1) |
| K | SYRK per batch of nq rows, nq r >= 512 | same SYRK, nq r >= 256 |

Determinism: batches statically distributed, K summed in thread order (as classic); J of the blocked kernel does not
depend on the thread distribution (per-row products, fixed Q order). 4 vs 4 threads bitwise identical (ctest), 1/3/8
vs 4 threads within 3.4e-13 Eh and 2.2e-14 Eh/Bohr.

## Step 1: standalone micro-benchmark

`scripts/ri_kernel_bench/ri_kernel_bench.cpp` (not built by CMake; build line in its header). Random packed tensor and
V with the shapes of the real runs, MKL sequential, OpenMP, best of 5 (3 for C32/8 threads), times in ms. "Jend" = J
after the K loop; "tiledM" = row blocks of M rows; "-nqX" = SYRK batch of X rows (default nq = 512/r + 1: 8 at r = 65,
4 at r = 129). max|dK| <= 5.1e-13, max|dJ| <= 2e-14 against classic in every cell (K up to 3.6e2).

| Kernel | C16/TZVP shape (n 700, naux 1812, r 65), 24 thr | same, 8 thr | C32/SVP shape (n 778, naux 3588, r 129), 24 thr | same, 8 thr |
|---|---|---|---|---|
| classic | 489.5 | 477.4 | 1756.1 | 1982.8 |
| classic + Jend | 366.4 (1.34x) | 441.2 | 1523.1 (1.15x) | 1935.3 |
| classic, J per batch | 367.6 | 446.9 | 1545.5 | 1902.6 |
| classic, nq 32 | 457.3 | 492.5 | 1687.8 | 2007.0 |
| full unpack + dgemm per row | 528.8 | 494.8 | 2075.4 | 2188.5 |
| stacked full unpack, one dgemm per batch | 846.7 | 752.2 | 2560.5 | 2474.2 |
| tiled32 / 64 / 128 / 256, J per row | 367 / 390 / 409 / 434 | 407 / 425 / 431 / 452 | 1327 / 1375 / 1421 / 1597 | 1856 / 1922 / 1914 / 1968 |
| tiled32 / 64 / 128 / 256 + Jend | 301 / 310 / 309 / 322 | 407 / 422 / 422 / 434 | 1239 / 1247 / 1251 / 1357 | 1824 / 1881 / 1870 / 1908 |
| tiled48 + Jend, nq 4 | 294.1 (1.66x) | 395.7 (1.21x) | 1235.0 (1.42x) | 1823.2 (1.09x) |
| tiled64 + Jend, nq 2 / 4 / 8 / 32 | 290 / 300 / 305 / 306 | 407 / 409 / 438 / 458 | 1236 / 1245 / 1231 / 1239 | 1874 / 1878 / 1902 / 1968 |
| J = B^T g pass alone | 66.5 | 60.9 | 165.9 | 150.7 |
| classic parts: copy only / copy + dsymm / SYRK only | 84 / 189 / 83 | 67 / 255 / 106 | 203 / 866 / 387 | 173 / 1111 / 531 |

Reading: the per-row J update cost ~190 ms of the 490 ms classic C16 build at 24 threads (classic+Jend saves 123 ms, the
separate J pass costs 66 ms); the row-block staging saves another ~65 ms. Above 8 threads only the blocked variants
gain, i.e. the classic loop was limited by its memory traffic, the blocked one is closer to the dense flop rate (C32/SVP
24 threads: dgemm part ~0.8 TFlop/s, SYRK ~0.7 TFlop/s). At 8 threads the build is compute bound and the gain is
1.1-1.2x. Full storage (both triangles) and one stacked dgemm per batch are slower than classic. Go (>= 1.3x at 24
threads); chosen: block 48 rows, J after the loop, nq = 256/r + 1 (at least 2).

## Step 2: full builds in curcuma (HF, `-qm.ri jk`, stored FP64, 24 threads)

`-verbosity 2`, build time from `RI-JK J/K builds: N in X ms (Y ms each ...)`, wall = whole `curcuma -sp` call.
Base = binary of the base commit 98a97312 (same build options). 11 builds per run in every case.

| System | nbf / naux | runs | ms per build base / classic / blocked | speedup per build | wall s base / blocked |
|---|---|---|---|---|---|
| C16H34 def2-TZVP | 700 / 1812 | 3 | 518.8-521.4 / 517.1-522.0 / 319.2-337.4 | 1.55-1.63x | 8.8 / 6.7-6.9 |
| C32H66 def2-SVP | 778 / 3588 | 2 | 1965-2076 / 1979-1992 / 1366-1404 | 1.42-1.48x | 29.4-30.9 / 23.1-23.6 |
| C32H66 def2-TZVP | 1388 / - | 1 | 6879 / 6934 / 4372 | 1.57x | 102.4 / 75.2 |
| C16H34 def2-TZVP, 8 threads | 700 / 1812 | 2 | 517.5-518.9 / 517.5-519.0 / 441.7-458.2 | 1.13-1.17x | 10.3 / 9.5-9.7 |

(At `-verbosity 3` the same C16 run reports 13 builds instead of 11 with the same SCF trace; not investigated, the
table uses verbosity 2 throughout.)

Agreement with classic (same binary, `CURCUMA_QM_RI_KERNEL_CHECK=1` compares both kernels on the first build of a
setup): max|dJ| / max|dK| = 3.2e-14 / 7.1e-15 (benzene SVP), 6.4e-14 / 2.2e-15 (C8H18 SVP), 9.9e-14 / 8.0e-15
(C16H34 TZVP, max|J| 28.6). E_elec identical to all 10 printed decimals for benzene, C8H18, C16H34/TZVP, C32H66/SVP and
C32H66/TZVP; the SCF trace (md5 of the SCF lines) is identical to classic for benzene and C8H18 and differs in the last
printed digits of dE for C16H34/TZVP. Classic unchanged: md5 of the SCF trace of base, new default and new
`-qm.ri_kernel classic` identical for benzene/SVP, C8H18/SVP, C16H34/TZVP (24 threads), and E_elec identical for
C32H66 SVP/TZVP.

## Tests (`ctest -L qm_ri_kernel`, 15 tests, `test_cases/qm_ri_kernel/`)

Default == explicit classic (every SCF line), blocked vs classic for H2O, formaldehyde, benzene/def2-SVP (first-build
max|dJ|, max|dK| <= 1e-11, |dE| <= 1e-10 Eh, gradient <= 1e-9 Eh/Bohr; measured <= 2.9e-14, 0, 2.3e-14), blocked vs
PySCF DF energy (1e-8) and gradient (5e-10, measured <= 6.1e-11), 4 vs 4 threads bitwise, 1/3/8 vs 4 threads, the
finite-difference gate of the assembled surface (`-dump_gradient` vs four-point central differences of `-sp` energies,
h = 1e-3 A: H2O 4.6e-11, benzene 2.4e-10 Eh/Bohr, tol 1e-7; the two-point difference has a 1.1e-6 Eh/Bohr O(h^2) error
at this h for both kernels), `-opt` to the PySCF RI-JK minimum, unknown kernel name = error.

## Not tested / not done

- Other CPUs (AVX-512, AMD, 4-core machines), other BLAS (OpenBLAS, reference BLAS: the kernel calls Eigen products,
  which map to `dgemm` only with `USE_BLAS`), MKL threaded. The block size 48 and the J placement were tuned here only.
- Open shell: UHF/UKS call the same `RIJK::build` once per spin (factorised spin density), so the switch reaches them.
  Checked once by hand (benzene cation, def2-SVP, `-spin 1`, 4 threads): UHF and UKS-B3LYP E_elec identical to the 10
  printed decimals, first-build max|dJ| 1.8e-14, max|dK| 3.6e-15, same iteration counts; no ctest, no timing.
- GPU paths: untouched (they do not read the switch; a counted CPU fallback of a device build runs the selected CPU
  kernel); the `qm_gpu_ri*` ctests pass unchanged.
- Systems larger than C32H66/TZVP, other functionals than HF (the J/K build is the same for hybrids), def2-QZVP,
  densities with negative eigenvalues: the sign split is the classic code; the first SCF build factorises the guess
  density (r = 148 > nocc = 65 for C16H34), whether that factor had negative columns was not checked.
- Default switch: left to the operator. Data for that decision: 1.4x-1.6x per build at 24 threads, 1.1x-1.2x at 8,
  energies identical to 10 decimals, the default `classic` stays bitwise the old code.
