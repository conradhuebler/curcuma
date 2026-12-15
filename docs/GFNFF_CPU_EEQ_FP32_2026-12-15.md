# GFN-FF on the CPU: Phase-2 EEQ matrix in FP32 storage (`-gfnff.eeq_fp32`, Dec 15, 2026)

Claude Generated. 🤖 AI-generated, ⚙️ machine-tested on one Ryzen 9 9950X3D (16 cores, AVX-512); human review and
production testing pending. Opt-in, default false; changes results when on (class C). Off: bitwise the former code
(gate below). CPU counterpart of [GFNFF_GPU_EEQ_FP32_2026-12-15.md](GFNFF_GPU_EEQ_FP32_2026-12-15.md).

## What it does

The CPU projected PCG (default EEQ from 500 atoms) multiplies with the dense Phase-2 Coulomb matrix, stored since H5 as
upper 64-row block rows (`PackedUpperBlocks`, about 4 N^2 bytes). The matvec is bandwidth bound at 8 threads (15 ms at
12690 atoms = 43 GB/s). With the switch on the same layout holds floats only (`fdata`, about 2 N^2 bytes, no FP64 copy):

- Build: every element is formed in FP64 by the unchanged statements and rounded once when stored. The switch also
  takes the packed path below 1024 atoms (small systems reach the projected PCG only with `-gfnff.solve_method ppcg`).
- Matvec: `ppcgRowFusedF32` (same tiles, lanes and order as `ppcgRowFused`; floats widened, FP64 products and sums,
  AVX-512 form bitwise equal to its scalar form; thread-count independent). It sits outside the FP64 matvec lambda and is
  `noinline`: inlined, it slowed the FP64 path at 1 thread by 1.7 % (matvec 345.7 -> 351.6 ms, peo_12k), measured.
- Matrix-free FP64 product (`phase2FreeRowFused`): the elements from coordinates, alpha, gamma, cutoff and far field by
  the build's statements (AVX-512: distance, sqrt and 1/r vectorised and correctly rounded, erf scalar inside the exact
  far-field radius), same block rows and reduction as the stored matvec. No storage.
- Jacobi diagonal, local-inverse blocks and the H6 plausibility pass (now an own FP32 pass, 8 lanes) read the FP32 matrix.
- Direct-solver fallback after a failed projected PCG: the exact FP64 matrix is formed again (`phase2OffdiagFree`).

Variants (`CURCUMA_EEQ_FP32_VARIANT`, `CURCUMA_EEQ_FP32_RHO` default 1e-3, `CURCUMA_EEQ_FP32_MAXFREE` default 1;
measurement switches, the round logic of the CUDA solver):

| variant | CG matvec | FP64 check | stop |
|---|---|---|---|
| V1 (`1`) | FP32 | none | recursive residual <= tol (charges of the FP32 matrix) |
| V2 (`2`, `MAXFREE=0`) | FP32 | rounds end at rho x start residual, true residual matrix-free, restart | true residual <= tol |
| V3 (`3`, `MAXFREE=0`) | FP32 | as V2 with rho = 0 | true residual <= tol |
| V2m1 (default of the switch) | FP32 | V2, after one matrix-free product the next round ending at tol is accepted | recursive residual |
| V4 (`4`, measurement only) | matrix-free FP64 for every CG product (the FP32 matrix only for the preconditioner) | - | recursive residual |

Guards: rz > 0 and pAp > 0 as before; the true-residual check after a new local-inverse build uses the matrix-free FP64
product in V2/V3 (with the FP32 product every build would fail: the FP32 matrix differs by |A - A32| |q| > tol), the
FP32 product in V1 (its own system). `CURCUMA_PPCG_ITERS=1` adds a `PPCG-FP32` line per solve.

## Accuracy against FP64 (switch off), single points

Same binary, `-sp -threads 8`, n = 1 per entry; charges from `-dump_atomic_charges` (10 decimals: 1e-10 is the
resolution). caffeine, polystyrene20, ammonium (+1) and hydronium-water2 (+1, `frag_charge_model reference`) with
`-gfnff.solve_method ppcg -gfnff.eeq_ppcg_min_atoms 1` in both runs, the others on the default (auto) path. Entries:
max |dq| (e) / |dE| (Eh) / max |dG| (Eh/Bohr) / CG iterations of the Phase-2 solve (the SP solves twice, same count).
CPU tolerance: |P r| <= 1e-12 (|b| + 1) (relative, tighter than the 1e-10 absolute of the GPU).

| system (atoms) | FP64 iter | V1 | V2 | V3 | V2m1 (default) |
|---|---|---|---|---|---|
| caffeine (24) | 7 | 4.0e-8 / 2e-15 / 3.3e-9 / 7 | 0 / 2e-15 / 2.9e-14 / 7 | 0 / 3e-15 / 1.2e-14 / 10 | 0 / 2e-15 / 2.8e-13 / 7 |
| polystyrene20 (325) | 10 | 1.0e-8 / 7e-15 / 1.6e-10 / 10 | 0 / 0 / 3.0e-14 / 12 | 0 / 1e-14 / 2.7e-14 / 14 | 0 / 0 / 2.1e-14 / 11 |
| ammonium (5) | 1 | 4.3e-7 / 1e-14 / 1.2e-8 / 1 | 0 / 0 / 5.0e-15 / 2 | 0 / 0 / 5.0e-15 / 2 | 0 / 0 / 5.0e-15 / 2 |
| hydronium-water2 (10) | 5 | 9.3e-8 / 2e-15 / 3.0e-8 / 5 | 0 / 1e-15 / 1.5e-14 / 5 | 0 / 1e-15 / 1.8e-13 / 7 | 0 / 0 / 1.1e-14 / 5 |
| peo201-chain (1410) | 14 | 6.4e-8 / 5e-13 / 2.6e-9 / 14 | 1e-10 / 2e-13 / 1.0e-13 / 17 | 1e-10 / 4e-13 / 1.2e-13 / 20 | 1e-10 / 3e-14 / 2.4e-13 / 16 |
| peo201-water500 (2910) | 14 | 1.5e-7 / 7e-13 / 2.3e-8 / 14 | 1e-10 / 1e-12 / 4.4e-13 / 17 | 1e-10 / 1e-12 / 5.7e-13 / 20 | 1e-10 / 7e-13 / 5.7e-13 / 16 |
| polymer_2x (7320) | 16 | 2.2e-7 / 3e-12 / 3.6e-8 / 16 | 1e-10 / 2e-12 / 2.3e-13 / 19 | 1e-10 / 6e-12 / 2.5e-13 / 23 | 1e-10 / 2e-12 / 6.7e-13 / 17 |
| peo_12k (12690) | 19 | 1.1e-7 / 4e-12 / 1.3e-8 / 19 | 1e-10 / 2e-11 / 1.0e-13 / 22 | 1e-10 / 3e-12 / 1.6e-13 / 26 | 1e-10 / 2e-12 / 2.5e-13 / 21 |
| peo_25k (25380) | 20 | 1.5e-7 / 3e-11 / 9.5e-9 / 20 | 1e-10 / 7e-12 / 2.2e-13 / 23 | 1e-10 / 2e-11 / 1.4e-13 / 28 | 1e-10 / 2e-12 / 2.0e-13 / 22 |
| peo_50k (50760) | 24 | 1.6e-7 / 1e-11 / 1.3e-8 / 24 | 1e-10 / 2e-11 / 1.0e-13 / 27 | 1e-10 / 2e-11 / 2.5e-13 / 33 | 1e-10 / 5e-11 / 2.6e-13 / 26 |

|dE| <= 5.2e-11 Eh (<= 1.1e-15 Eh/atom) in every case, V1 included (the energy is stationary in q). Matrix-free FP64
products per solve: V2 4-5, V3 2-3, V2m1 1 (plus 1 for the true-residual check after a new local-inverse build, all
variants 2/3). V1 gives the charges of the rounded matrix; its gradient error (up to 3.6e-8 Eh/Bohr) is first order in
that charge error. V4 (n = 1 each; caffeine, ammonium, hydronium-water2, peo201-water500, peo_12k): max |dq| <= 1e-10,
max |dG| <= 7.3e-16 Eh/Bohr, |dE| <= 1.1e-13 Eh, the FP64 iteration counts.

## Speed and memory

`-md -md.thermostat none`, verbosity 3, step = median of the GFNFFPROF totals from call 2 on (MD steps 2..6), 5 runs
at 7320 and 12690 atoms (range <= 9 %), 1 run of 3 steps at 25380 and 50760 atoms; same binary for all modes.
Memory: VmRSS/VmHWM of the `GFNFFMEM process` line (after set-up; at 25k/50k equal within 2 % to the last /proc sample).

| atoms, threads | FP64 | V1 | V2m1 | V4 (measurement) |
|---|---:|---:|---:|---:|
| 7320, 8 T: step / PPCG (ms) | 162.8 / 73.1 | 111.7 / 31.3 | 112.7 / 34.0 | 129.7 / 48.6 |
| 7320, 1 T | 451.7 / 102.5 | 410.5 / 71.2 | 434.6 / 91.6 | 623.5 / 283.7 |
| 12690, 8 T | 500.9 / 273.3 | 346.8 / 135.2 | 370.4 / 155.0 | 355.7 / 142.3 |
| 12690, 1 T | 1441.7 / 353.8 | 1287.1 / 230.4 | 1358.6 / 301.1 | 2019.1 / 960.0 |
| 25380, 8 T (n = 1) | 1845.3 / 1168.5 | 1245.3 / 614.8 | 1306.5 / 675.4 | 1185.1 / 551.7 |
| 50760, 8 T (n = 1) | 7633.8 / 5390.9 | 4779.6 / 2819.5 | 5021.6 / 3057.7 | 4571.9 / 2603.0 |

| atoms | VmRSS FP64 -> FP32 (MB) | VmHWM FP64 -> FP32 (MB) | Phase-2 matrix FP64 -> FP32 (MB) |
|---|---|---|---|
| 7320 | 639 -> 537 | 1078 -> 976 | 206 -> 103 |
| 12690 | 2000 -> 1694 | 2592 -> 2282 | 618 -> 309 |
| 25380 | 5912 -> 4677 | 10054 -> 8825 | 2472 -> 1236 (from N2eq 0.503) |
| 50760 | 16153 -> 11227 | 39890 -> 34968 | 9843 -> 4921 |

V2m1 at 8 threads: -31 % (7k), -26 % (12k), -29 % (25k), -34 % (50k) step time; at 1 thread -4 % / -6 %. The matrix-free
FP64 product costs about 7 ms at 12690 atoms and 110 ms at 50760 atoms (8 threads; the stored FP64 matvec 15 ms /
about 215 ms), at 1 thread about 45 ms at 12690 atoms. V4 shows that at 8 threads a CG on matrix-free FP64 products
is as fast as the FP32 matrix from 12k atoms on (bit-close to FP64 charges), but 40-50 % slower than FP64 at 1 thread.
The set-up peak (VmHWM) is the Phase-1 dense matrix (E4); the switch lowers it only by the Phase-2 half that coexists.

100k atoms (estimate from N^2 scaling, not run): the Phase-2 packed matrix is 0.503 x 8 N^2 B = 38450 MB in FP64 at
100110 atoms (N2eq 0.503 as measured at 12k and 50k), 19225 MB in FP32. Measured FP64 steady state 51.5 GB -> about
32 GB with the switch; at 50k VmRSS and VmHWM both fell by exactly the saving (4922 MB), so the whole Phase-2 matrix
coexists with the set-up peak there; the same at 100k would lower the 154 GB peak (Phase-1 dense matrix,
8 (N+nfrag)^2 B = 80 GB, plus everything else) to about 135 GB.

## Tested, not tested, not implemented

- Tested: one Ryzen 9 9950X3D, 1 and 8 threads, AVX-512 build (`-march=native`); single points of the 10 systems above,
  MD timing runs (NVE, no cell); default `localinv` preconditioner.
- Switch off, gate against the reference binary (a8a2bcc9): energy/gradient md5 of caffeine, ammonium (+1), peo201-chain,
  peo201-water500, polystyrene20, hydronium-water2 (+1), pdmaema-cl2, caffeine simplified PBO, polystyrene react, and
  5-step MD trajectories/Epot of the same 9: identical; peo_12k and polymer_2x SP gradient md5 identical; step time at
  1 thread equal (7320 atoms: 451.6-454.1 vs 451.6-452.5 ms, n = 2 x 2); CUDA (-gpu cuda -gpu_strict true, plugin ABI 38)
  SP/MD md5 of 5 structures identical to the reference; ctest -R "gfnff|structinv|gradient|method_catalog|param":
  386 of 386.
- Not tested: AVX2-only and non-x86 builds (scalar forms of the kernels, not run), periodic cells (the Ewald EEQ does not
  use this path), implicit solvent (reaction field: packed path off, the switch has no effect), the matrix cache
  (`eeq_matrix_rebuild_eps_bohr`, packed path off), Jacobi preconditioner alone, a failing projected PCG (fallback code
  path with the re-formed FP64 matrix not exercised), charge groups, thermostats, MD longer than the runs below.
- Not implemented: FP32 Phase-1 matrix (see E4), a matrix-free path without any stored matrix (V4 still builds the FP32
  matrix for the preconditioner and the plausibility pass).
- 🤖 AI-generated, ⚙️ machine-tested only; human production testing pending.
