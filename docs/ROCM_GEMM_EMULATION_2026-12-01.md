# FP64 GEMM emulation and partial eigensolvers on gfx1200, 2026-12-01

Rates of rocBLAS per data type, an FP64 GEMM emulated by int8 slices (Ozaki scheme), and rocSOLVER partial-spectrum
eigensolvers against the full solvers (P11 of [ROCM_POTENTIAL_REVIEW_2026-11.md](ROCM_POTENTIAL_REVIEW_2026-11.md),
findings L5 and L7). Measurement only, in stand-alone programs.

- AMD Radeon RX 9060 XT (gfx1200, the only GPU), ROCm 7.2.4, rocBLAS 5.2.0, rocSOLVER 0.7 (library soname), Linux 6.18.55.
  Repository at `8a80cc64`, the two programs below are the only new code. Measured 2026-12-01, one process at a time,
  2.5 s gap and one discarded small run before each measured process.
- Programs: `scripts/rocm_gemm_rates.cpp` (Part 1, and Part 3 with `--eig`), `scripts/rocm_ozaki_int8.cpp` (Part 2);
  build line and call in the file heads (`hipcc -O2 --offload-arch=gfx1200 ... -lrocblas -lrocsolver`).
- GPU times are hipEvent intervals; GEMM: median of 10 after 3 warm-up calls; eigensolvers: median of 5 after 1.
- Parts 1 and 2 use rocBLAS only (hipBLASLt was not installed when they were measured); the section hipBLASLt below
  repeats the rates and the Ozaki timings through hipBLASLt.

## Part 1: rocBLAS rates (TFLOPS, int8 in TOPS), square n x n x n, column major

`dsyrk`: C = A A^T with A of n x n/3, rate counted as n^2 k (the computed half). int8: `rocblas_gemm_ex` int8 in,
int32 out and compute; NN = no transposition, TN = A transposed. Every type ran (rocblas_status_success); rocBLAS 5.2
documents no alignment or leading-dimension condition for int8 (the int8x4 packing flag was removed in ROCm 6.0), and
n = 3222 and 6222 (not multiples of 4) ran.

| n | dgemm | dsyrk | sgemm | f16 -> f32 | bf16 -> f32 | int8 NN | int8 TN |
|---|---|---|---|---|---|---|---|
| 1024 | 0.387 | 0.303 | 5.89 | 5.85 | 5.33 | 4.00 | 7.54 |
| 2048 | 0.391 | 0.380 | 7.05 | 7.18 | 6.52 | 5.35 | 11.07 |
| 3222 | 0.401 | 0.399 | 7.08 | 7.60 | 6.50 | 5.66 | 11.16 |
| 4096 | 0.434 | 0.428 | 7.36 | 7.66 | 6.49 | 5.88 | 8.90 |
| 6222 | 0.432 | 0.426 | 7.38 | 7.48 | 6.35 | 5.56 | 9.89 |

Times at n = 6222: dgemm 1116 ms, dsyrk (k = 2074) 188 ms, sgemm 65 ms, f16 64 ms, int8 TN 49 ms.
f16 and bf16 run at the sgemm rate and int8 TN at 1.3x to 1.6x of it: rocBLAS on gfx1200 delivers no matrix-unit
speed-up beyond 1.6x over FP32 for any of these types.

## Part 2: Ozaki scheme on int8

A is scaled per row, B per column, by a power of two (row/column maximum in (-1, 1) after scaling); each entry is split
into s signed 7-bit digits (truncation, |digit| <= 127); the s(s+1)/2 digit products A_t B_u with t + u <= s + 1 run as
int8 TN GEMMs, those with the same t + u summed in int32 (exact for k s 127^2 < 2^31), then added in FP64 with factor
2^(e_i + f_j - 7(t+u)). Reference: x87 `long double` dot products over all elements (n = 512, 1024) or over 1000 random
elements (n = 3222). Metrics (maxima): rel = |dC|/|C_ref|, cw = |dC|/(|A||B|)_ij, nrm = |dC|/max|C_ref|.
Bar: an emulation passes a metric when its error is at most 2x the `rocblas_dgemm` error in the same metric.
Classes: uniform [-1,1]; decay = exp(-|i-j|/10) times uniform; rowscale = row i times 10^(-6 i/n) (for A and B, so B is
scaled along the inner dimension); density = P = Q diag(occ) Q^T, Q from QR of a uniform matrix, occ = 2 for n/2
columns, C = P P.

### Errors (rel / cw / nrm)

| case | dgemm | s = 6 | s = 7 | s = 8 | s = 9 |
|---|---|---|---|---|---|
| uniform 512 | 2.0e-10 / 4.4e-16 / 1.4e-15 | 1.9e-7 / 3.6e-13 / 1.2e-12 | 8.9e-10 / 2.9e-15 / 9.7e-15 | 3.0e-11 / 3.6e-17 / 1.1e-16 | 2.7e-13 / 2.7e-17 / 8.4e-17 |
| decay 512 | 1.2e-10 / 1.7e-15 / 1.5e-15 | 5.4e3 / 0.29 / 6.5e-12 | 2.6e4 / 0.25 / 5.6e-14 | 1.6e3 / 0.24 / 5.3e-16 | 7.9e3 / 0.22 / 8.0e-17 |
| rowscale 512 | 9.4e-12 / 1.9e-15 / 2.4e-15 | 3.8e-7 / 6.0e-12 / 5.0e-12 | 3.3e-9 / 5.8e-14 / 5.0e-14 | 3.4e-11 / 5.0e-16 / 4.2e-16 | 3.0e-13 / 5.3e-17 / 6.8e-17 |
| density 1024 | 2.4e-10 / 3.9e-15 / 3.6e-15 | 2.9e-4 / 6.3e-10 / 5.7e-10 | 2.5e-6 / 5.5e-12 / 5.1e-12 | 2.5e-8 / 5.3e-14 / 4.8e-14 | 2.0e-10 / 5.5e-16 / 5.0e-16 |
| uniform 3222 (1000) | 6.8e-13 / 2.3e-16 / 3.2e-15 | 4.1e-10 / 1.0e-13 / 1.4e-12 | 3.1e-12 / 7.9e-16 / 1.1e-14 | 2.5e-14 / 8.4e-18 / 1.1e-16 | 4.8e-16 / 4.3e-18 / 5.9e-17 |
| rowscale 3222 (1000) | 1.9e-13 / 8.0e-16 / 4.3e-15 | 4.4e-9 / 1.4e-12 / 8.5e-12 | 2.3e-11 / 1.4e-14 / 7.4e-14 | 2.1e-13 / 1.2e-16 / 6.7e-16 | 3.8e-15 / 1.5e-17 / 5.0e-17 |

s = 3 to 5 miss the bar in every case (each slice lowers the error by about 2^7; full table in the program output).
Smallest s passing all three metrics, s*: uniform 8 (both n), rowscale 8 at n = 3222 and 9 at n = 512 (rel 3.4e-11 at
s = 8 against a bar of 1.9e-11), density 9. Decay: nrm passes at s = 8, rel and cw fail for every s <= 9 (cw stays at
0.22: elements far from the diagonal are far below the row and column maxima the slices are scaled to).

### Time (ms, median of 10) against rocBLAS, uniform matrices, C(n x n) = A(n x k) B(k x n)

| n, k | dgemm | dsyrk | s | total | split | int8 GEMMs | FP64 accumulation | GEMMs | extra memory (MB) |
|---|---|---|---|---|---|---|---|---|---|
| 3222, 3222 | 167.9 | | 8 | 237.4 | 5.1 | 227.1 | 5.1 | 36 | 198 |
| 3222, 3222 | | | 9 | 294.9 | 5.5 | 283.4 | 5.8 | 45 | 218 |
| 6222, 6222 | 1114.9 | | 8 | 1732.5 | 16.9 | 1694.7 | 20.9 | 36 | 738 |
| 6222, 6222 | | | 9 | 2152.7 | 18.5 | 2110.4 | 23.6 | 45 | 812 |
| 3222, 1074 | 57.5 | 28.0 | 8 | 84.8 | 1.8 | 77.6 | 5.2 | 36 | 92 |
| 6222, 2074 | 379.4 | 188.3 | 8 | 576.1 | 5.8 | 550.6 | 19.7 | 36 | 345 |
| 6222, 2074 | | | 9 | 717.3 | 6.3 | 688.3 | 22.6 | 45 | 369 |

s = 6 is the largest s faster than dgemm (n = 3222: 140 ms; 6222: 1011 ms); its error there is 4e2 to 2e5 times the
dgemm error. Extra memory: s slices of A and B (1 byte per element each) plus an int32 n x n buffer.
The int8 GEMMs run at 10.2 to 10.6 TOPS. Rate at which s = 8 would equal the rocBLAS time (same split and accumulation
cost): square GEMM 15.3 TOPS (n = 3222) and 16.1 TOPS (6222); s = 9: 19.2 and 20.2 TOPS. Density shape against
`dsyrk` (which computes one triangle): s = 8 38.2 TOPS (n = 3222) and 35.5 TOPS (6222); s = 9: 49.8 and 45.3 TOPS.

## Part 3: partial-spectrum eigensolvers

rocSOLVER 7.2.4 exports `syevx`, `sygvx`, `syevdx`, `sygvdx` (s and d, plus batched and strided-batched) and the complex
`heevx` family. Problem: F v = e S v, F_ii = -1 + 2 i/n + u, F_ij = u/sqrt(n), S = I + 0.1 R^T R/n (u, R uniform in
[-1, 1]), lowest nocc = 0.31 n eigenpairs (range = index, abstol 0). dE = max |e - e_dsygvd| over those nocc,
res = max |F v - e S v| in FP64 with the FP64 F and S (also for the FP32 solvers).

| n = 3222, nocc = 999 | time (ms) | dE | res |
|---|---|---|---|
| dsygvd (all) | 1319 | 0 | 7.3e-15 |
| dsygvx | 19195 | 1.2e-14 | 7.4e-15 |
| dsygvdx | 8812 | 2.2e-16 | 7.6e-15 |
| ssygvd (all) | 398 | 4.7e-6 | 9.3e-7 |
| ssygvx | 14620 | 1.0e-6 | 8.4e-7 |
| ssygvdx | 5844 | 4.8e-6 | 9.7e-7 |

n = 6222 was not run: at n = 3222 the partial solvers take 6.7x (dsygvdx) to 14.6x (dsygvx) the time of dsygvd and
14.7x (ssygvdx) to 36.8x (ssygvx) the time of ssygvd, and
one n = 6222 cell would take several minutes per repetition. At n = 512 (single run, discarded warm-up process) the
ordering is the same: dsygvd 68 ms, dsygvdx 104 ms, dsygvx 283 ms.

## Conclusion

With rocBLAS the emulation needs s = 8 (uniform, rowscale) to s = 9 (density-like matrices) for dgemm accuracy and is
then 1.4x to 1.9x slower than dgemm and 3.0x to 3.8x slower than `dsyrk`, because rocBLAS reaches only about 10 TOPS on
int8; with hipBLASLt int8 (126 TOPS, section hipBLASLt) the same scheme, bitwise the same results, is 3.8x to 5.0x faster
than dgemm at n = 3222 and 6222 and 1.7x to 2.1x faster than `dsyrk` for the density shape at n = 6222, while at
n = 3222 the density gain is only 1.1x to 1.3x. For matrices with entries far below their row and column maxima (decay
class) the emulation fails componentwise at any s <= 9, whatever the backend. The partial-spectrum solvers of
rocSOLVER 7.2.4 take 6.7x (dsygvdx) to 14.6x (dsygvx) the time of the full dsygvd and 14.7x to 36.8x that of ssygvd for
the lowest 31 % of the eigenpairs at n = 3222, at equal accuracy, so they save no time.

## Observation outside the plan

With fewer slices the emulation is faster than `rocblas_dgemm` at a lower accuracy (uniform matrices, n = 3222, one
timing series, `time.log`): s = 4 68 ms at a normwise error of 1.6e-8, s = 5 101 ms at 1.4e-10, s = 6 140 ms at 1.3e-12,
s = 7 185 ms at 1.1e-14, against 168 ms for dgemm. These are not FP64-equivalent (the bar of this document is s = 8, at
which the emulation is slower than dgemm), and the decaying matrix class fails componentwise at every s up to 9. Whether
a GEMM of 1e-8 to 1e-10 normwise accuracy is enough for any step of the SCF was not examined. The int8 path through
hipBLASLt is measured in the section hipBLASLt.

## hipBLASLt

hipBLASLt 1.2.2 (ROCm 7.2.4, gfx1200 Tensile kernels in `/opt/rocm/lib/hipblaslt/library`), measured after the parts
above on the same machine and with the same rules. `rocm_gemm_rates --lt` and `rocm_ozaki_int8 ... lt`, both built with
`-DUSE_HIPBLASLT -lhipblaslt` (without the define both programs build and run on rocBLAS only).
Algorithm choice: `hipblasLtMatmulAlgoGetHeuristic` asked for 32 algorithms with a 64 MiB workspace limit; it returned
32 for every supported case, all 32 ran, the fastest (median of 3) was timed (3 warm-up, median of 10). Every chosen
algorithm, and every returned one, needs workspace 0. Inputs are constant (int8 1, f16/bf16 0x3030, e4m3 1.0).

### Rates (TFLOPS, int8 and fp8 in TOPS), square n, output f32 (int8: int32, compute 32I)

| n | int8 TN | int8 NT | int8 TT | int8 NN | f16 TN | f16 NN | bf16 TN | bf16 NN | e4m3 TN | e4m3 NN |
|---|---|---|---|---|---|---|---|---|---|---|
| 1024 | 73.2 | 57.7 | 36.8 | 32.5 | 48.7 | 48.0 | 50.4 | 48.1 | 73.7 | 29.2 |
| 2048 | 128.2 | 111.4 | 58.2 | 41.5 | 80.3 | 76.2 | 80.3 | 76.1 | 141.0 | 42.5 |
| 3222 | 126.0 | 89.9 | 58.7 | 42.6 | 69.2 | 70.2 | 69.8 | 70.0 | 127.7 | 44.0 |
| 4096 | 138.1 | 135.2 | 48.1 | 44.7 | 56.2 | 75.7 | 55.9 | 76.3 | 139.6 | 45.1 |
| 6222 | 126.2 | 87.9 | 47.9 | 41.2 | 67.7 | 75.6 | 67.8 | 75.9 | 126.0 | 41.1 |

`HIP_R_8F_E4M3_FNUZ` is not served (heuristic returns 0 algorithms, status success) at every n; OCP `HIP_R_8F_E4M3`
is. int8 TN is 11x to 13x the rocBLAS int8 TN rate and 290x to 310x the dgemm rate at n = 3222 and 6222.

### Ozaki scheme with hipBLASLt int8 TN (ms, median of 10, uniform matrices)

Accuracy run (`acc lt`): all 42 emulation rows and the dgemm rows are identical to the rocBLAS run in every printed digit
(the int8 products are exact on both backends), so s* is unchanged: 8 (uniform; rowscale n = 3222), 9 (rowscale
n = 512, density), decay componentwise never.

| n, k | dgemm | dsyrk | s | total | split | int8 GEMMs | FP64 accumulation | vs dgemm | vs dsyrk |
|---|---|---|---|---|---|---|---|---|---|
| 3222, 3222 | 168.0 | | 8 | 36.6 | 5.3 | 26.0 | 5.1 | 4.6x faster | |
| 3222, 3222 | | | 9 | 44.3 | 5.7 | 32.6 | 5.8 | 3.8x faster | |
| 6222, 6222 | 1116.9 | | 8 | 222.2 | 17.2 | 185.6 | 19.2 | 5.0x faster | |
| 6222, 6222 | | | 9 | 271.2 | 18.8 | 230.4 | 21.7 | 4.1x faster | |
| 3222, 1074 | 57.6 | 28.0 | 8 | 21.2 | 1.7 | 13.9 | 5.4 | 2.7x faster | 1.3x faster |
| 3222, 1074 | | | 9 | 25.2 | 1.8 | 17.0 | 6.2 | 2.3x faster | 1.1x faster |
| 6222, 2074 | 379.7 | 188.3 | 8 | 89.1 | 5.9 | 63.8 | 19.2 | 4.3x faster | 2.1x faster |
| 6222, 2074 | | | 9 | 108.6 | 6.4 | 80.3 | 21.7 | 3.5x faster | 1.7x faster |

dsyrk times from Part 1 (same machine, same day). Extra memory as in Part 2 (s = 8: 198 MB at n = 3222, 738 MB at
n = 6222, 345 MB for the density shape at n = 6222). Inside the scheme the int8 GEMMs run at 90 to 93 TOPS (n = 3222
square, n = 6222 both shapes) and 58 TOPS (n = 3222, k = 1074), below the single-GEMM rates of the table above; split
and FP64 accumulation are 16 to 34 % of the total at s = 8.
