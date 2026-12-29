# GFN-FF on the CPU: build flags and load balance (Dec 24, 2026)

Status: 🤖 AI-generated, ⚙️ machine-tested on one Intel Core Ultra 5 225 (6 cores at 5.0 GHz, 4 at 4.5 GHz, AVX2 and FMA, no
AVX-512, 10 threads). No human production testing. Code: `ff_methods/ff_workspace.cpp` (`partition()`, `calculate()`,
`reduce()`), `ff_workspace_gfnff.cpp` (`calcD4DispersionCompactImpl`).

## Build flags

A plain `cmake -DCMAKE_BUILD_TYPE=Release` build has `USE_MARCH_NATIVE=OFF`, `USE_AVX2=OFF`, `USE_BLAS=OFF`: flags `-O3` only.
The EEQ product (`ppcgRowFused`, `std::fma`) and the SIMD Coulomb loop (`coulomb_pair_simd.h`) need AVX2 and FMA. Water lattice
of 6591 atoms (2197 molecules, 3.1 A spacing), MD without thermostat, `-threads 10`, step time from 20 and 60 steps:

| Build | default | `-gfnff.eeq_fp32 true` | `-gfnff.eeq_extrapolation aspc` |
|---|---|---|---|
| plain `-O3` | 175, 180 ms | 183 ms | 185 ms |
| `-DUSE_MARCH_NATIVE=ON` | 131, 126 ms | 114 ms | 129 ms |

Median per step (profile at verbosity 3, steps without a local-inverse rebuild): EEQ 92 ms (plain) against 49.5 ms (native),
of which the CG product 66 against 26 ms; the force-field terms 42 against 45 ms. With the native build the product reads the
matrix at 61 GB/s (FP64, 9 products of 168 MiB in 26 ms): bandwidth bound, derived from bytes and time, not a STREAM
measurement; the FP32 rate was not derived. Energies of both builds agree to the 10 printed decimals.

**Since Dec 29, 2026 the EEQ product no longer needs these flags** (next section); the SIMD Coulomb loop still does.

## EEQ product: vector instructions chosen at run time (Dec 29, 2026)

Without `-march` flags every `std::fma` of the row kernels was a call into the math library: the same loop takes 16.9 ms, with AVX2 1.0 ms (1 thread, 6 million
elements). `eeq_row_kernels.h` compiles the rows for AVX-512, AVX2 and the flags of the build and chooses at run time (`simd_level.h`). All sums are explicit
fused multiply-adds in a fixed order, so the results are bit-identical: test `eeq_row_kernels`, and the mean energies of 40 MD steps in full precision (1410 atoms, old and new program, AVX-512, AVX2, plain).

Ryzen 9 9950X3D, water, 7320 atoms, `-threads 8`, build without `-march` flags, MD step from runs of 10 and 50 steps, n = 3 (spread below 3 %):

| setting | before | now |
|---|---:|---:|
| default (FP64 matrix) | 173 ms | 104 ms |
| `-gfnff.eeq_matrix_free true` | 337 ms | 100 ms |
| `-gfnff.eeq_fp32 true` | 198 ms | 79 ms |

Not measured: Intel, processors without AVX-512 (AVX2 only forced for the comparison of bits), builds with `-march=native`, more than 8 threads.

## EEQ product in FP32 without a stored matrix (Dec 29, 2026)

`-gfnff.eeq_matrix_free true -gfnff.eeq_fp32 true` together (before: `eeq_matrix_free` won): the CG products form 1/r in FP32, one residual is formed in FP64
without a matrix and corrects the CG, as with `eeq_fp32` alone (class `EEQSolver::FreeProduct32`, kernel `farBlock`). Coordinates are rounded relative to the
first atom of a block of 64 rows; the pairs inside the exact far field (erf) are a short list, built once per geometry. The same product serves the plausibility
test, and the list build finds atoms on top of each other. Ryzen 9 9950X3D, water, MD step from two run lengths:

| atoms, threads | default (FP64 matrix) | both options |
|---|---:|---:|
| 1410, 8 | 5.8 ms | 5.5 ms |
| 7320, 8 | 104 ms | 56 ms |
| 14640, 8 | 288 ms | 169 ms |
| 7320, 1 | 436 ms | 335 ms |

- EEQ part at 7320 atoms: 60 to 12 ms per step (18 products 41 to 5.9 ms, plausibility test 5 to 0.7 ms, matrix 10 to 1.6 ms); 200 MB less memory.
- Gradient against the default: 7e-13 (1410 atoms), 1.6e-11 (7320), 2.2e-11 Eh/A (peo201 in water). One more CG iteration.
- MD without thermostat, 1410 atoms, 2 ps at 0.5 fs, `hb_update_force_every 1`: total energy equal to the default in all printed digits (1e-6 Eh) at 5 of 5 output times;
  both lose 15 mEh, so the new path neither adds nor removes drift.
- Without vector instructions, AVX2 and AVX-512 agree within the same limits, not bit by bit (estimate of the square root). Test: `gfnff_eeq_matrix_free`.
- Structure library, `-solve_method ppcg`, 164 cases (3 to 7320 atoms, metals, peptide, 52 with an artificial charge of +2 or -2): 159 within 1e-10 Eh/A, all
  converged, no fallback. The other 5 (up to 0.4 Eh/A) are clusters of equal molecules with such a charge: the older solvers differ from each other there too, because
  `frag_charge_model ensemble` evaluates 6 of many equivalent placements; with `reference` all agree within 1.3e-11.
- Optimisations of a macrocycle and PEO end within 1e-6 and 6e-6 Eh of the default. MD with thermostat, 2910 atoms, 1.5 ps: mean energy within 0.003 Eh, 36 to 30 s.
- Opt-in: results change within the tolerance of the solver. Not used with a cutoff, a periodic cell or solvation. Intel processors, more than 8 threads, MOR41 and GMTKN55: not tested.

## 16-bit numbers in the EEQ solver: no gain (Dec 29, 2026)

The bf16 products of gfn1/gfn2 on Intel GPUs multiply matrices ([SQM_SYCL.md](SQM_SYCL.md)); GFN-FF needs matrix times vector, which the matrix units do not
speed up. A matrix kept in FP16 and corrected with FP32 and FP64 residuals reaches the same charges (7e-12 e) in a prototype of the CG, but needs 22 products in
FP16 and 3 in FP32 instead of 17 in FP32 at 7320 atoms: it pays below 0.64 of the time of an FP32 product. Prototype products (1/r only, no erf), ms:

| product | Arc Pro B70, 7320 / 20736 atoms | 8 cores with AVX-512, 7320 / 12000 / 20736 atoms |
|---|---:|---:|
| FP64, stored | not measured | 2.05 / 7.99 / 27.0 |
| FP32, stored | 0.200 / 1.526 | 0.41 / 3.25 / 12.7 |
| FP16, stored | 0.107 / 0.806 | 0.24 / 0.94 / 5.6 |
| FP64, formed on the fly | not measured | 1.03 / 2.32 / 7.6 |
| FP32, formed on the fly | 0.051 / 0.369 | 0.48 / 1.31 / 3.7 |
| FP16, formed on the fly | 0.058 / 0.426 | not measured |

- GPU: the FP32 product without a stored matrix, used from 3200 atoms on, is faster than any 16-bit form.
- CPU: stored FP16 is faster per product up to about 12000 atoms, about even with FP32 on the fly after the extra products, and the matrix must be built for every geometry.
- FP32 formed on the fly for the CG on the CPU: built, section before. CUDA, ROCm not measured.

## Load balance of the force-field terms

The terms were cut into one partition per thread. Busy time per thread at 10 threads: 26 to 44 ms (largest 42.5, mean 31.9),
three or four threads slow, as expected on a CPU with two core speeds (not isolated by pinning). Since Dec 24, 2026 the terms are cut into `threads x k`
partitions that the threads take from a counter in ascending order; every partition has its own accumulator and `reduce()` adds
them in index order (the N x 3 sums in parallel over atom ranges, bitwise the serial sum). The result does not depend on the
schedule, only on threads x k. Default k = 4 from 4000 atoms on, else 1 (`-gfnff.dev_ws_parts_per_thread <k>` overrides).
Periodic Ewald runs keep one partition per thread.

| Atoms (ms per step, except the first row) | k = 1 | k = 4 |
|---|---|---|
| 309 (pep20), wall time of a 400-step run with start-up (+11 %) | 0.71 s | 0.79 s |
| 1029 | 8.9 ms | 9.6 ms |
| 3000 | 39.2 ms | 39.1 ms |
| 5184 (n = 1 to 2) | 92.0 ms | 87.4 ms |
| 6591 | 130.7 ms | 125.8 ms (mean of 3, -3.7 %; the runs of one configuration spread 126 to 131 ms) |

At 6591 atoms the largest thread time falls from 44 to 34 ms, the execute time from 45.3 to 37.7 ms. Below 4000 atoms k = 1
gives the same bits as before; from 4000 atoms on the gradient differs at 1e-15 Eh/A from k = 1 (energy 1e-11 Eh, the same size
as the difference between thread counts, 2.1e-11 Eh for k = 1 and 1.1e-11 Eh for k = 4 at 2, 5 and 10 threads).

## Other changes

- D4 compact loop: the table loads (`m_d4c_r0sq`, `m_d4c_r4r2`) follow the range test. Bitwise equal, no measurable effect
  (126 and 130 ms against 129 and 128 ms).
- `-gfnff.dev_cpu_recip 1` (off): one quotient for the three gradient components in the D4 loop instead of three divisions.
  D4 time 144.7 to 135.4 cpu-ms per step (-6 %), gradient difference 5e-17 Eh/A.
- Verbosity 3 prints `FFWS thread balance` (busy time per thread). The `ws_post` time of the verbosity-3 profile contains the
  printing of the gradient dumps and is not a step time.

## Not done

Per-pair arithmetic of D4 and Coulomb (one reciprocal for the Coulomb far field, about 4 divisions per pair; estimate from the
code, not measured), a PME or tree method for the far Coulomb pairs at large N, the plausibility check of the EEQ (7.3 ms,
about 2.5 products; not examined), the tolerance `eeq_ppcg_tol` (1e-12, 8 to 9 iterations per step; not tried), sphere and row
lists for the CPU list rebuilds (local inverse 4.8 ms and repulsion list 2.4 ms per step on average; the build algorithm was
not examined). `-gfnff.eeq_fp32 true` (-11 % with the native build, one run against the mean of two) stays opt-in because it changes the charges.

## Checks

`method_catalog_consistency`, `gfnff_param_fallbacks`, `cli_parser_golden` and the 40 CPU `structinv_*_gfnff` tests (including
`-threads 1` against `-threads 4`) passed with k = 1 and with k = 4 as default (44 of 44 each, native build; the four are `method_catalog_consistency`, `method_catalog_knob_table`, `gfnff_param_fallbacks`, `cli_parser_golden`, plus the 40 structure tests). The structure tests are molecules of up to about 12 atoms: they run k = 1 and reach neither k = 4 (4000 atoms) nor the parallel reduction (1024 atoms), so they do not test the new path. For it the evidence is the md5 comparisons above. `-sp` gradients
of 6591 atoms with the new code and k = 1 have the md5 of the code before the change. Not run: the FD gate on k = 4, long MD,
the CUDA and ROCm tests with this change, a second CPU.

## Limits

One machine, one CPU model, water lattices (and pep20, caffeine for the small sizes), n = 1 to 3 per figure, step-time noise
about 3 %. The k = 4 gain is probably the load balance of this CPU with two core speeds (not isolated); on a CPU with equal cores it was not measured. The gain at 6591 atoms (3.7 %) is close to the step-time noise; the threshold of 4000 atoms lies between the sizes measured (3000 and 5184). The plugin ABI went from 49 to 50 because `FFWorkspace` gained `m_num_parts`.
