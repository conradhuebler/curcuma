# GFN-FF on the CPU: Coulomb pairs in FP64 SIMD and the matrix-free Phase-2 EEQ (Dec 15, 2026)

Claude Generated. 🤖 AI-generated, ⚙️ machine-tested on one Ryzen 9 9950X3D (16 cores, AVX-512, GCC 16.2,
`-march=native`); human review and production testing pending. Follows
[GFNFF_CPU_EEQ_FP32_2026-12-15.md](GFNFF_CPU_EEQ_FP32_2026-12-15.md) (E5: Coulomb is scalar; V4: matrix-free product).

## C2-1: implicit Coulomb pairs in FP64 SIMD (always on, class A = bitwise)

`FFWorkspace::calcCoulombImpl<false>` with the exact far-field shortcut (default) calls
`curcuma_coulomb_simd::implicitPairs` (`src/core/energy_calculators/ff_methods/coulomb_pair_simd.h`): per atom i the
partners j > i in blocks of 8 (AVX-512) or 4 (AVX2+FMA). Per block: positions deinterleaved from the row-major
geometry (two `permutex2var` per coordinate), r^2, far mask, r, E = q_i q_j / r and g = (q_i q_j (-1/r^2)) d / r per
lane; rows j get their gradient in one vector update. Energy and row i are summed lane by lane in j order (registers
instead of memory, the same additions in the same order). Near-field lanes (gamma r < 6.5) run the scalar statements
(libm erf/exp) with r^2 from the vector pass.

Why bitwise: every operation is correctly rounded per lane (sub, mul, div, sqrt). The one FMA of the scalar loop is
the one GCC contracts in r^2 = fma(dz, dz, dx^2 + dy^2) (disassembly of release/, Dec 2026); it is written explicitly
and contraction is off in the header (`#pragma GCC optimize("fp-contract=off")`, clang `fp contract(off)`). Rows j
receive one contribution per i; non-contributing lanes subtract +0.0 (leaves -0.0 unchanged).

Scalar loop kept for: the virial instantiation (cell), `-gfnff.farfield_shortcut false`, the stored-pair-list mode
(`eeq_distance_cutoff > 0`), the Ewald path, builds without AVX2+FMA or AVX-512, non-x86, non-GCC/clang, and
`CURCUMA_PORTABLE_MATH` (vendored erf with its own contraction). GPU kernels and ROCm code are untouched.

### Gate (against curcuma.ref5 = 5073898f)

- 10 SP cases (caffeine, ammonium +1, peo201-chain, peo201-water500, polystyrene20, hydronium-water2 +1 with ensemble
  and with `frag_charge_model reference`, pdmaema-cl2, caffeine simplified PBO, polystyrene react; `-threads 4`):
  md5 of the energy line and of the gradient file identical; 5-step MD of the same 10 (seed 42): trajectory and Epot
  column identical; peo_12k and polymer_2x SP (8 threads) identical; caffeine 3000 steps at 1500 K (list rebuilds):
  trajectory identical.
- Harness (scratch, not in the repository): the kernel against a copy of the scalar loop, n = 1..3001, NaN charge,
  alp <= 0, coincident atoms, -0.0, finite cutoff, energy-only: bitwise for the AVX-512 build and for an
  `-march=x86-64-v3` (AVX2+FMA, no zmm) build, both run on this AVX-512 machine.
- ctest -R "gfnff|structinv|gradient|method_catalog|param": see the changelog line.

### Speed (`-md -md.thermostat none`, verbosity 3, step = median of GFNFFPROF calls 2..6; reference n = 3, new n = 5 at 7k/12k; 3 steps at 25k/50k)

| atoms, threads | step ref5 (ms) | step new (ms) | change | Coulomb CPU sum ref5 -> new (ms) |
|---|---|---|---|---|
| 7320, 8 T | 164.4 [161.5-165.3] | 153.2 [151.8-157.3] | -6.8 % | 120.7 -> 53.9 |
| 12690, 8 T | 507.3 [498.1-510.5] | 480.4 [475.8-481.9] | -5.3 % | 365.3 -> 164.4 |
| 7320, 1 T | 452.1 [451.4-452.4] | 388.2 [387.4-389.7] | -14.1 % | 115.4 -> 51.5 |
| 12690, 1 T | 1441.9 [1439.3-1442.8] | 1247.0 [1244.7-1249.4] | -13.5 % | 348.8 -> 156.2 |
| 25380, 8 T (ref n = 3, new n = 1) | 1852.6 [1844.2-1858.8] | 1755.3 | -5.2 % | 1460 -> 653 |
| 50760, 8 T (ref n = 3, new n = 1) | 7632.3 [7624.5-7636.2] | 7224.7 | -5.3 % | 5868 -> 2643 |

Memory unchanged (VmRSS/VmHWM within 0.2 %). 100k atoms (estimate from N^2, not run): Coulomb CPU sum about
4 x 2643 = 10.6 s instead of 23.5 s, i.e. about -1.6 s wall per step at 8 threads.

The term is 2.2x faster, not the ~8x estimated in E5. Cause (microbenchmark, 12690 random atoms, 1 thread): the kernel
needs 1.97 ns/pair with gradient and 0.56 ns/pair energy-only (scalar loop 4.35); the four extra divisions of the
gradient (-1/r^2 and three (d x)/r) cost the difference, so the loop is bound by the divider. The E5 prototype
multiplied by 1/r, which is not bitwise; a class-A form has to keep the five divisions. AVX2 form: 2.58 ns/pair.

## C2-2: matrix-free FP64 Phase-2 EEQ, opt-in `-gfnff.eeq_matrix_free` (class B against the stored FP64 path)

On the projected-PCG path (`auto` from `eeq_ppcg_min_atoms` = 500, or `solve_method ppcg`) the Phase-2 matrix is not
stored at all, neither FP64 nor FP32 (`ensurePhase2Buffers(..., matrix_free)` releases `m_phase2_A` and the packed
storage). Every reader forms the elements from coordinates, alpha, gam, cutoff and far-field switch
(`m_fp32_free_in`, the statements of the matrix build):

- CG products and the true-residual check after a new local-inverse build: `matvec_free` (V4 of the FP32 work), same
  64-row block rows and column reduction as the stored matvec, thread-count independent. Elements per 8 lanes by
  `phase2Elements8`, whose far-field part is now the shared SIMD block `curcuma_coulomb_simd::eeqFarInvR8`
  (`coulomb_pair_simd.h`; AVX-512, or 2 x 4 lanes with AVX2+FMA, which phase2Elements8 did not have before; the
  former AVX-512 statements unchanged: `-gfnff.eeq_fp32` V2/V4 gradients md5-identical to 5073898f).
- Jacobi diagonal and local-inverse blocks: the same values as the stored FP64 matrix (diagonal expression, symmetric
  element function), so the preconditioner is bitwise that of the stored path.
- Plausibility test (H6 quadratic forms): `phase2FreeQuadForms`, another summation order (ratio test and dump only).
- Atoms-too-close test of the inline build: a sqrt-free r^2 < 4e-20 pass, the exact r < 1e-10 test only for a candidate
  row (same fallback charges as before, checked with a duplicated caffeine atom).
- Direct-solver fallback after a failed projected PCG: `expandPackedPhase2` forms the full augmented FP64 matrix
  (8 (N + nfrag)^2 bytes, at least 1.3 GB at 12690 atoms and 20.6 GB at 50760) for that step; the next matrix-free solve
  releases it.
- Not used (matrix stored as before, one info line at verbosity >= 1): direct solver resolved, solver override,
  reaction field (implicit solvent), matrix cache (`eeq_matrix_rebuild_eps_bohr`), verbosity 3 with <= 100 atoms;
  periodic cells take their own Ewald path. With `-gfnff.eeq_fp32` as well, matrix_free wins (no FP32 matrix).
- `CURCUMA_PPCG_ITERS=1` adds a `PPCG-FREE` line per solve.

Accuracy against the stored FP64 path (same binary, `-sp -threads 8`, n = 1 each; small systems with
`-gfnff.solve_method ppcg -gfnff.eeq_ppcg_min_atoms 1`): max |dq| (resolution of the charge dump 1e-10 e) / |dE| (Eh) /
max |dG| (Eh/Bohr) / Phase-2 CG iterations (same in both modes):

| system (atoms) | max \|dq\| | \|dE\| | max \|dG\| | iterations |
|---|---|---|---|---|
| caffeine (24) | 0 | 1.8e-15 | 2.1e-16 | 7 |
| ammonium +1 (5) | 0 | 0 | 6.8e-18 | 1 |
| hydronium-water2 +1, reference (10) | 0 | 0 | 1.0e-16 | 5 |
| polystyrene20 (325) | 0 | 2.1e-14 | 2.0e-16 | 10 |
| peo201-chain (1410) | 0 | 2.8e-14 | 1.2e-16 | 14 |
| peo201-water500 (2910) | 0 | 3.4e-13 | 6.6e-16 | 14 |
| polymer_2x (7320) | 0 | 1.6e-12 | 1.4e-15 | 16 |
| peo_12k (12690) | 1e-10 | 0 | 9.8e-16 | 19 |
| peo_25k (25380) | 0 | 4.5e-12 | 8.8e-16 | 20 |
| peo_50k (50760) | 1e-10 | 9.1e-13 | 2.2e-15 | 24 |

Guards and fallbacks on peo201-water500 (8 threads, n = 1), matrix_free against the stored path with the same
switch: `eeq_ppcg_max_iter 2` (every PPCG fails, Schur-Cholesky on the re-formed matrix) max |dG| 9.2e-16;
`CURCUMA_LOCALINV_TEST_REJECT=1`, `CURCUMA_LOCALINV_TEST_INDEFINITE=3` and `=4` (Jacobi after the guard) and
`eeq_ppcg_precond diag`: max |dG| 2.1e-14, |dE| 2.3e-13. 4-point FD (h = 5e-4 A and 2h, as for FP32): caffeine 8 atoms
8.38e-11 (FP64) / 8.37e-11 (free), peo201-water500 4 atoms 1.33e-8 / 1.34e-8 Eh/Bohr.

### Speed and memory (same protocol as C2-1; "off" = this binary with the switch off, i.e. C2-1 included)

| atoms, threads | ref5 (n = 3) | off (n = 3) | matrix_free (n = 5) | free vs off |
|---|---|---|---|---|
| 7320, 8 T | 163.9 [163.7-166.3] | 155.6 [155.2-156.1] | 109.3 [107.6-114.2] | -30 % |
| 12690, 8 T | 501.0 [499.8-508.1] | 477.9 [474.7-483.0] | 309.6 [305.6-313.5] | -35 % |
| 7320, 16 T | 147.6 [146.7-148.9] | 140.7 [140.2-141.2] | 82.7 [81.6-83.8] | -41 % |
| 12690, 16 T | 481.3 [472.4-484.0] | 464.3 [463.7-468.6] | 226.1 [224.6-232.1] | -51 % |
| 7320, 1 T | 450.3 [450.2-451.5] | 385.5 [385.4-386.6] | 507.7 [505.0-508.1] | +32 % |
| 12690, 1 T | 1439.7 [1438.9-1441.4] | 1242.2 [1242.1-1246.2] | 1662.3 [1660.5-1667.4] | +34 % |
| 25380, 8 T (off/free n = 1) | 1844.0 [1842.6-1850.8] | 1750.4 | 1015.3 | -42 % |
| 50760, 8 T (off/free n = 1) | 7622.1 [7615.3-7622.5] | 7213.7 | 3816.0 | -47 % |

Step in ms. PPCG per step 12690 atoms: 8 T 274.6 -> 141.9 ms, 16 T 280.6 -> 88.9, 1 T 352.6 -> 945.7 (the stored matvec
is bandwidth bound and does not scale beyond 8 threads; the matrix-free one is compute bound: about 45 ms per product at
1 thread against 17 ms stored). 50760 atoms: 5383 -> 2622 ms. The too-close scan costs 2 ms (12k) / 36 ms (50k) per
step, the matrix-free plausibility pass 8 / 116 ms (stored: 16 / 345 ms).

Memory (`GFNFFMEM process` line after set-up, 8 threads), VmRSS / VmHWM in MB, off -> matrix_free: 7320 atoms 643 / 1079
-> 435 / 873; 12690: 1995 / 2592 -> 1380 / 1972; 25380: 5906 / 10057 -> 3439 / 7592; 50760: 16148 / 39890 -> 6316 /
30046. Both fall by the packed Phase-2 matrix (50760: 9832 / 9844 MB against 9843 MB stored); the set-up peak that
remains is the Phase-1 dense matrix (E4 of the FP32 document).

100k atoms (estimate from N^2 scaling of the 50k numbers, not run): the 38.5 GB packed matrix disappears, steady-state
RSS about 51.5 -> 13 GB, set-up peak about 154 -> 116 GB; step at 8 threads about 4 x 3816 = 15 s against about
4 x 7214 = 29 s with the stored FP64 matrix.

NVE MD, peo_12k, 5000 steps of 1 fs, 300 K start, 8 threads, seeds 42 / 43 (n = 2 per mode, a conjecture), same
analysis as the FP32 document; FP64 = the runs recorded there (binary 1fc6b0fb, no source change up to 5073898f):

| mode | drift (Eh/ps) 42 / 43 | Epot mean, 2nd half (Eh) 42 / 43 | Epot std (Eh) 42 / 43 | CG iter. (median) |
|---|---|---|---|---|
| FP64 stored | -6.61e-4 / -5.83e-4 | -1852.5823 / -1852.5908 | 0.097 / 0.115 | 22 |
| matrix_free | -6.57e-4 / -5.55e-4 | -1852.5770 / -1852.5917 | 0.102 / 0.115 | 22 |

The differences lie within the seed-to-seed spread (Epot means 0.014 Eh apart between seeds); no non-converged solve.
The trajectories are not bitwise equal (class B: another summation order of the CG products) and diverge in time as
any two chaotic trajectories do.

## Tested, not tested, not implemented (both levers)

- Tested: one Ryzen 9 9950X3D, GCC 16.2 `-march=native` (AVX-512), 1, 8 and 16 threads; gas-phase systems without a
  cell; switch off / C2-1: bitwise gate against 5073898f (see C2-1), CUDA SP on one RTX 5080 (plugin ABI 39 against
  the gpu_ref3 results of e1041040, ABI 37: caffeine, peo201-water500, polystyrene20 md5 identical); `-gfnff.eeq_fp32`
  V2/V4 gradients md5-identical to 5073898f after the phase2Elements8 refactor (caffeine forced ppcg, peo201-water500);
  ctest -R "gfnff|structinv|gradient|method_catalog|param" (see the changelog).
- Not tested: AVX2-only hardware (the AVX2 forms ran only on this AVX-512 machine: the Coulomb kernel through the
  scratch harness, eeqFarInvR8 not at all in an AVX2 build), non-x86 and MinGW/Windows builds (scalar forms, compiled
  only in their usual CI), clang, ROCm and Vulkan (not built here; no ROCm/Vulkan source changed, the plugins import EEQSolver and
  FFWorkspace from the host binary, checked for the CUDA plugin with nm; the EEQSolver layout changed, so the ROCm
  plugin must be rebuilt for ABI 39), RTX 5090 and multi-GPU, periodic cells (Ewald path unchanged), implicit solvent and the matrix
  cache together with matrix_free (falls back to the stored matrix by design, not run), charge groups, thermostats,
  MD longer than 5 ps with matrix_free, the 100k system (estimates above).
- Not implemented: a vectorised near-field (erf/exp) part of the Coulomb loop; a matrix-free Phase-1 matrix; reuse of
  the far-field 1/r between the Coulomb loop and the EEQ product (different r^2 FMA orders by construction).
- 🤖 AI-generated, ⚙️ machine-tested only; human review and production testing pending.
