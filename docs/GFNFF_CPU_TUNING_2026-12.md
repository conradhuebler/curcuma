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
