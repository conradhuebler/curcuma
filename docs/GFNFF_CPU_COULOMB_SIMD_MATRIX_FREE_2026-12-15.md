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
