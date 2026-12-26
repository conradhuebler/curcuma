# ROCm FP64 GEMM emulation (Ozaki, int8 through hipBLASLt) in the SCF, 2026-12-01

FP64 products of the vacuum resident GFN1/GFN2 path computed from int8 slices on hipBLASLt (P11 follow-up of
[ROCM_GEMM_EMULATION_2026-12-01.md](ROCM_GEMM_EMULATION_2026-12-01.md)). AI-generated, machine-tested on one GPU.

- RX 9060 XT (gfx1200, 16 GB), ROCm 7.2.4, hipBLASLt 1.2.2, branch `feature/rocm-potential` at `8b13d172` plus this change.
  `-gpu rocm -gpu_strict true -threads 10 -no_bmt -dump_gradient`, fresh directory per run, one process at a time, 2.5 s
  pause, one discarded warm-up process per series. Structures as in [ROCM_SPARSE_2026-11-30.md](ROCM_SPARSE_2026-11-30.md).
- Defaults of that commit: screened storage `auto` (chain and water500 run screened), FP64 pseudo step on.

## Implementation

- `rocm/xtb_hip_ozaki.hiph`: kernels (row/column exponents, 7-bit slices, FP64 accumulation, pattern gather) and
  `OzakiGemm` (hipBLASLt handle, TN int8 -> int32 plan per (m, n, k), the fastest of up to 8 heuristic algorithms timed
  once, buffers grown on demand). Scales 2^-e_i per row of op(A) and 2^-f_j per column of op(B) (frexp of the maxima);
  digits d_t = trunc(2^7 x), |d_t| <= 127; products t + u <= s + 1 summed in int32, exact for s k 127^2 < 2^31 (larger k
  runs rocBLAS); FP64 accumulation from the largest g down in fixed order, no atomics, so the result does not depend on
  the hipBLASLt algorithm. Symmetric form (P = Cw Cw^T, M = B^T B): pairs t < u once with weight 2 plus t = u, 25
  instead of 45 products at s = 9, result bitwise symmetric and equal to the general form (same gradient md5).
- `rocm/xtb_hip_ozaki_impl.hiph` (inside `Impl`), branched at the callers: resident density (`ozResDensity`; screened:
  dense P into the work buffer dS, then gathered onto the pattern), FP64 pseudo step (`pseudoRotateOrthonormaliseOz`,
  a copy with the four GEMMs and the syrk emulated; trmm, potrf, trsm unchanged), gradient W (the three G_oo products
  and W = Cw C^T). Not with a cell (`pot_pbc || pbc.gamma_pbc_resident`), not for the FP32 density opt-in.
- Switches (PARAMs since Dec 3, 2026, environment variables before): `-xtb.rocm_ozaki_slices <s>` (0: off, 4 to 9 allowed, other values warn and stay off),
  `-xtb.rocm_ozaki_min_n` (default 1500: emulated when m n k >= min_n^3), `-xtb.rocm_ozaki_reserve_mb` (default
  256, free memory that must remain after growing the buffers), `CURCUMA_ROCM_OZAKI_TRACE` (shape and time per product).
- Refusal (hipBLASLt error, no algorithm, k range, non-finite input, memory) runs the rocBLAS call of the same product
  on the GPU: one `CurcumaLogger::warn` per process, then up to 20 info lines (verbosity 2); no `reportGpuFallback`.
- Profile rows "(ozaki)" for the three phases. Build: `CURCUMA_ROCM_HIPBLASLT` (default ON since Dec 3, 2026) detects the header
  `hipblaslt/hipblaslt.h` and defines `HAVE_HIPBLASLT` for the xTB device object only. The library is not linked: `LtApi`
  (`rocm/xtb_hip_ozaki.hiph`) loads `libhipblaslt.so` by `dlopen` at the first read of the switch and resolves the 12 entry
  points by `dlsym`, so the plugin has no `DT_NEEDED` entry for it (`readelf -d`, 0 hits) and loads without the library.
  Missing library or symbol, or a plugin built without the header: the switch warns and is ignored.
  Checked: build exit 0; GFN2 `-sp` peo201-water500 with `-xtb.rocm_ozaki_slices 9` runs the emulation and gives the energy of the
  switch-off run (-4624.26913051 Eh, n = 1 each). Not run: the missing-library path (libhipblaslt could not be hidden on this machine).
- Plugin ABI unchanged (31): new members of the private `Impl` and file-local kernels only, no change to
  `xtb_hip_context.h`, `ComputationalMethod` or the C entry points.

## FP64 GEMM-type calls of the context and their share (peo201-water500 gfn2, Alt, profile sum 17.5 s)

Kernel times from `rocprofv3 --kernel-trace` of one Alt run, attributed by dispatch order; nao 6222, nocc 3813.

| call site | call (shape m x n x k) | Alt ms | share | emulated |
|---|---|---|---|---|
| resStep density (screened) | `k_density_sp_sym`, 12 x (6222 x 6222 x 3813); dense: `dsyrk` | 3044 | 17.4 % | yes |
| FP64 pseudo step | dgemm F C (6222^3) | 1214 | 6.9 % | yes |
| | dgemm G_ov (2409 x 3813 x 6222), 2 rotation dgemm | 285 + 559 | 4.8 % | yes |
| | dsyrk B^T B (6222^3) | 572 | 3.3 % | yes |
| | dtrmm L^T C; potrf + trsm | 579; 876 | 8.3 % | no |
| gradient W | 3 dgemm of G_oo; W product (`k_density_sp_sym`, dense: dgemm) | 1539; 251 | 10.2 % | yes |
| FP32 solves | ssygvd, sgemm of the FP32 pseudo step | 4025; 2701 | 38.5 % | no (FP32) |
| integrals | dpotrf of S | 519 | 3.0 % | no |
| other sites | host-loop `resDensity`, spin `spinChannel`/`spinW`, Broyden dgemm, periodic `dsyrk`/`dgemm` | 0 here | | no |

## 1. Former path bitwise

| system | md5 of gradient dump, baseline and new without switch | energy (Eh), both |
|---|---|---|
| caffeine gfn2 | 34d4b5ff... identical | -42.147230250850598 |
| PR24 gfn2 | 0feb3176... identical | -146.403860984113095 |
| peo201-chain gfn2 | 4c411596... identical | -2088.253403393392091 |
| peo201-chain gfn1 | 6ad6acce... identical | -2230.641602664154107 |
| peo201-water500 gfn2 | a6de6d5e... identical | -4624.269130505656904 |

ISA (`hipcc --cuda-device-only -S`, gfx1200, with `-DHAVE_HIPBLASLT`): all 157 kernels of the former file identical
(labels and comments normalised), 7 new kernels.

## 2. Effect: profile rows (ms, calls), one run per cell

| system | density P Alt / s9 / s8 | FP64 pseudo Alt / s9 / s8 | W Alt / s9 / s8 | sum Alt / s9 / s8 |
|---|---|---|---|---|
| chain gfn2 | 424 / 528 / 493 (12) | 639 / 377 / 353 (1) | 243 / 104 / 87 | 3662 / 3345 / 3280 |
| chain gfn1 | 780 / 602 / 541 (10) | 1194 / 682 / 645 (1) | 431 / 139 / 115 | 6141 / 5156 / 5067 |
| water500 gfn2 | 3115 / 1701 / 1460 (12) | 4085 / 2341 / 2211 (1) | 1795 / 634 / 530 | 17487 / 13073 / 12727 |
| caffeine, PR24 gfn2 | below MIN_N: Alt rows, values equal | | | |
| caffeine gfn2, MIN_N = 1 | 2.0 / 260 / 256 (13) | 1.4 / 3.8 / 3.5 | 0.1 / 2.2 / 2.0 | 272 / 517 / 511 |
| PR24 gfn2, MIN_N = 1 | 6.1 / 270 / 275 (25) | 59 / 86 / 82 (16) | 0.4 / 2.9 / 2.7 | 576 / 874 / 875 |

The s9 rows carry "(ozaki)". The first emulated product of a process costs about 0.29 s (hipBLASLt handle, plans,
algorithm timing, buffers; trace on chain gfn2: 288 ms first, 20 ms each later density call against 34.5 ms Alt).

## 3. Accuracy against the CPU (`-gpu none`, n = 1 per system), max |dE| Eh / max |dG| Eh/A, worst of 3 runs

| system | Alt | s = 9 | s = 8 |
|---|---|---|---|
| caffeine gfn2 (MIN_N = 1) | 2.7e-11 / 2.4e-6 | 2.7e-11 / 2.4e-6 | 2.7e-11 / 2.4e-6 |
| PR24 gfn2 (MIN_N = 1) | 5.8e-11 / 1.0e-6 | 5.8e-11 / 1.0e-6 | 5.9e-11 / 1.0e-6 |
| chain gfn2 | 1.2e-10 / 2.0e-6 | 1.2e-10 / 2.0e-6 | 9.7e-11 / 2.0e-6 |
| chain gfn1 | 1.5e-10 / 6.7e-6 | 1.2e-10 / 6.7e-6 | 1.6e-10 / 6.7e-6 |
| water500 gfn2 | 1.049e-9 / 8.0e-6 | 1.078e-9 / 8.0e-6 | 9.42e-10 / 7.9e-6 |

Emulation against Alt (GPU, same run set): s = 9 at most 2.9e-11 Eh / 1.6e-7 Eh/A, s = 8 at most 1.1e-10 / 1.6e-7.
Iteration counts equal to Alt in every run (12, 10, 12, 13, 25).
MOR41 (first 30 sorted, gfn2, n = 30): Alt and s9 (all below MIN_N, so the Alt path) 5.75e-11 Eh / 1.27e-5 Eh/A
against the CPU; s9 with MIN_N = 1 (emulation active) 5.75e-11 / 1.27e-5, against Alt at most 1.4e-14 / 6.9e-13;
0 failures, iteration counts equal to Alt in 30 of 30.

## 4. Time, `-sp` wall s, median (min..max), n = 3, alternating Alt / s9 / s8

| system | Alt | s = 9 | s = 8 |
|---|---|---|---|
| caffeine gfn2 | 0.351 (0.348..0.352) | 0.349 (0.347..0.355) | 0.352 (0.349..0.352) |
| PR24 gfn2 | 0.685 (0.681..0.685) | 0.693 (0.686..0.694) | 0.692 (0.692..0.693) |
| chain gfn2 | 3.850 (3.845..3.851) | 3.567 (3.566..3.567) | 3.500 (3.498..3.517) |
| chain gfn1 | 6.378 (6.372..6.381) | 5.362 (5.358..5.371) | 5.295 (5.286..5.305) |
| water500 gfn2 | 17.633 (17.617..17.649) | 13.274 (13.268..13.283) | 12.921 (12.915..12.925) |

caffeine and PR24 lie below MIN_N, so s9/s8 run the Alt path there. NVE MD PR24 gfn2, 100 steps (command of
ROCM_SCF_CONTROL_2026-11-30.md point 7, n = 1): Alt 29.77 s, s9 29.60 s, s9 with MIN_N = 1 30.92 s; Etot step 0 / 100
-146.235690 / -146.234282 (drift 1.408e-3 Eh) in all three, the 11 printed Etot values identical.

## 5. Reproducibility (gradient md5, 3 runs per cell)

1 distinct md5 in each of: chain gfn2 Alt / s9 / s8, PR24 gfn2 Alt / s9 / s8 (series of point 4), PR24 gfn2 s9 MIN_N = 1;
also caffeine, chain gfn1 and water500 in every cell.

## 6. FD gate (h = 0.005 A, atoms 1 to 5 x 3, Eh/A), max |FD - analytic|

| system | Alt | s = 9, MIN_N = 1 |
|---|---|---|
| caffeine gfn2 | 4.17e-5 | 4.17e-5 |
| PR24 gfn2 | 2.38e-5 | 2.38e-5 |

Alt and s = 9 agree to three digits; how much of the size is truncation of the central difference and how much SCF
noise was not separated (one h only).

## 7. ctest `-R "rocm|xtb|sqm|scf" -j1`

Without the switch and with `-xtb.rocm_ozaki_slices 9`: 307 of 309 pass in both (755 s and 754 s); the two failures are the
known ones (`gfnff_rocm_charge_groups`: numpy missing; `cli_sqm_16_scf_criterion_xtb`: CPU test). The `pbc_xtb_*_rocm`
tests pass in both runs. With MIN_N = 1500 the ctest systems lie below the size rule (and the cell tests outside the
vacuum path), so this run checks that the switch does no harm, not the emulated products.

## 8. Memory and refusal

Peak VRAM (sysfs, 0.2 s), water500 gfn2: Alt 5.76 GB, s9 6.91 GB (+1.15 GB). Refusal forced with
`-xtb.rocm_ozaki_reserve_mb 100000`: water500 gfn2 one warning, 20 info lines (verbosity 2), Alt profile rows, wall
17.79 s, exit 0 with `-gpu_strict true`, gradient md5 equal to Alt (a6de6d5e); chain gfn2 likewise (md5 4c411596).
A natural shortage on a larger system was not provoked.

## Conclusion

With s = 9 the emulation shortens the `-sp` wall time by 24.7 % on peo201-water500 gfn2 (17.63 to 13.27 s), 15.9 % on
peo201-chain gfn1 and 7.3 % on peo201-chain gfn2 (n = 3), with energies within 3e-11 Eh and gradients within 1.6e-7
Eh/A of the former path, equal iteration counts and one gradient md5 per cell; s = 8 is 1 to 3 % faster still at up to
1.1e-10 Eh from the former path. The bound dE <= 1e-9 Eh against the CPU is missed on water500 by the former path
(1.049e-9) and by s = 9 (1.078e-9) alike, while s = 8 gives 9.4e-10, and the screened density step is slower with the
emulation on peo201-chain (528 against 424 ms over 12 calls) because the first emulated product carries about 0.29 s
of hipBLASLt set-up. The emulation needs libhipblaslt at run time and 1.15 GB more VRAM on water500, has no effect
below MIN_N (caffeine, PR24), and stays off by default.
