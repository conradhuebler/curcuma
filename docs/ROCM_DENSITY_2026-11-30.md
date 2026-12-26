# ROCm SCF density in FP32 steps and by syrk, 2026-11-30

Steps S3 and S4 of work package P2 (`docs/ROCM_POTENTIAL_REVIEW_2026-11.md`, section 3.3; findings S3, S4, L4 of
`docs/ROCM_POTENTIAL_FINDINGS_2026-11.md`) on the resident GFN1/GFN2 loop of the ROCm plugin.
Status: AI-generated, machine-tested on one AMD Radeon RX 9060 XT (gfx1200); human production testing pending. Both switches stay off.

## Implementation

- Default (unchanged): `resStep` in `rocm/xtb_hip_context.hip` forms Cw = C diag(occ) and P = Cw C^T by `rocblas_dgemm`
  with inner dimension ncol, in every step. `-xtb.rocm_density_syrk true` (existing) forms Cw = C diag(sqrt(occ)) and
  P = Cw Cw^T by `rocblas_dsyrk` (lower triangle, mirrored).
- New, `-xtb.rocm_density_fp32 true` (per context, `densityFp32Enabled()`; an environment variable until Dec 3, 2026): in FP32 SCF steps
  (`resStep(fp32 = true)`) `densityFp32Step` converts the first ncol columns of C (dF) and Cw (dCw) to FP32, forms P by
  `rocblas_sgemm` (with the syrk switch: `rocblas_ssyrk`) and widens P to FP64 (dP). FP64 steps are unchanged.
- C source: in an FP32 step dF holds the FP64 copy (`k_f2d`) of the FP32 vectors of `eigensolveFp32` or of the FP32
  pseudo step (`pseudoDiagStep`, from dCprev32); converting dF back to FP32 returns these vectors exactly, so the FP32
  density uses the same C as the FP64 density for every FP32 eigensolver path. FP64 pseudo steps occur only in FP64 steps.
- Buffers: C32 and Cw32 in the FP32 scratch dF32 and dS32, the FP32 product in dCw (no new allocation).
  Screened storage (`sp_on`) keeps its own density. The host-driven loop (`resDensity`) is not changed.
- Evidence of the path: the profiler row `scf: density P (FP32) + populations` (only with the variable).
- Default path: no existing kernel or rocBLAS call changed; new code is one branch before them. Plugin ABI unchanged
  (29): new static and member functions of the plugin-internal `Impl` only; `release/curcuma` has the same md5 before
  and after (54d9790ac3a285267381e6389be4ac8b), `libcurcuma_rocm.so` changed.

## Method

`curcuma -sp s.xyz -method M -dump_gradient g.txt -gpu rocm -gpu_strict true -no_bmt -threads 10`, fresh directory per
run, one process at a time, wall time by `time.perf_counter()`. Systems: `bulk/peo201-water500.xyz` (2910 atoms, gfn2),
`bulk/peo201-chain.xyz` (1410, gfn2 and gfn1), `MOR41-testset/PR24/mol.xyz` (120, gfn2), `medium/caffeine.xyz` (24,
gfn2). Cells: std; syrk (`-xtb.rocm_density_syrk true`); fp32 (variable set); syrk32 (both). Default SCF settings
(switch point 2e-5, FP64 pseudo steps on). All 416 recorded processes (sections 1 to 7) exit 0, no "fallback" in any log.

## 1. Default path is bit-identical

Baseline binary and plugin (HEAD `ae5c070f`) against the new build without the variable, n = 1 each: gradient dump md5
equal on 5 of 5 (water500 gfn2, chain gfn2, chain gfn1, PR24 gfn2, caffeine gfn2), energies equal to all printed digits
(e.g. water500 -4624.26913050568, chain gfn2 -2088.2534033933225 Eh).

## 2. Time, s (n = 3, median (min..max), cells alternating per system and repetition, 3 warm-up runs)

| system | std | syrk | fp32 | syrk32 | iterations std / syrk / fp32 / syrk32 |
|---|---|---|---|---|---|
| water500 gfn2 | 28.97 (28.91..29.01) | 24.85 (24.80..24.90) | 21.58 (21.58..21.61) | 25.52 (25.50..25.56) | 12 / 12 / 12 / 13 |
| chain gfn2 | 6.40 (6.37..6.42) | 6.00 (5.99..6.02) | 5.57 (5.56..5.59) | 5.52 (5.52..5.53) | 12 / 12 / 12 / 12 |
| chain gfn1 | 9.26 (9.25..9.27) | 8.40 (8.40..8.41) | 7.85 (7.79..7.86) | 7.73 (7.72..7.73) | 10 / 10 / 10 / 10 |
| PR24 gfn2 | 1.67 (1.67..1.68) | 1.67 (1.67..1.67) | 1.66 (1.66..1.67) | 1.67 (1.66..1.67) | 25 / 25 / 25 / 25 |
| caffeine gfn2 | 1.33 (1.33..1.39) | 1.34 (1.34..1.34) | 1.34 (1.34..1.34) | 1.34 (1.34..1.35) | 13 / 13 / 13 / 13 |

Density phase (`CURCUMA_GPU_PROFILE=1 -verbosity 3`, one run per cell), calls / ms; fp32 cells: FP32 row + FP64 row:

| system | std | syrk | fp32 | syrk32 |
|---|---|---|---|---|
| water500 gfn2 | 12 / 8445 | 12 / 4438 | 11 / 380 + 1 / 693 | 11 / 291 + 2 / 710 |
| chain gfn2 | 12 / 1127 | 12 / 619 | 11 / 67 + 1 / 98 | 11 / 67 + 1 / 51 |
| chain gfn1 | 10 / 1471 | 10 / 746 | 9 / 78 + 1 / 141 | 9 / 75 + 1 / 74 |
| PR24 gfn2 | 25 / 5.0 | 25 / 6.1 | 4 / 0.8 + 21 / 4.2 | 4 / 1.1 + 21 / 5.1 |
| caffeine gfn2 | 13 / 1.9 | 13 / 2.0 | 12 / 1.0 + 1 / 0.1 | 12 / 1.2 + 1 / 0.1 |

Per call at nao of water500: dgemm 704 ms, dsyrk 370 ms, sgemm 35 ms, ssyrk 26 ms. The extra iteration of water500
syrk32 is a second FP64 step (FP64 pseudo step 2 calls / 8039 ms against 1 / 4107 ms in fp32), hence slower than fp32.

## 3. Accuracy against the CPU (`-gpu none`, n = 1 per system), max |dE| Eh / max |dG| Eh/Angstrom, worst of 3 runs

| system | std | syrk | fp32 | syrk32 |
|---|---|---|---|---|
| water500 gfn2 | 1.1e-09 / 7.9e-06 | 1.1e-09 / 8.0e-06 | 1.3e-08 / 7.9e-06 | 4.3e-09 / 7.9e-06 |
| chain gfn2 | 2.0e-11 / 1.9e-06 | 3.8e-11 / 1.9e-06 | 2.5e-09 / 2.1e-06 | 1.4e-09 / 2.0e-06 |
| chain gfn1 | 1.1e-10 / 6.7e-06 | 1.2e-10 / 6.6e-06 | 2.7e-09 / 6.7e-06 | 2.3e-09 / 6.7e-06 |
| PR24 gfn2 | 5.8e-11 / 1.0e-06 | 5.8e-11 / 1.0e-06 | 5.9e-11 / 1.0e-06 | 5.9e-11 / 1.0e-06 |
| caffeine gfn2 | 2.7e-11 / 2.4e-06 | 2.7e-11 / 2.4e-06 | 2.6e-11 / 2.5e-06 | 2.8e-11 / 2.7e-06 |

Max |dG| against std on the same GPU: syrk 1.5e-7, fp32 3.3e-6, syrk32 2.5e-6 (all water500). A second set of runs
(CPU, std, fp32; chain gfn2 and water500) gave the same energies and dE (2.47e-9, 1.28e-8 Eh).
The fp32 and syrk32 cells exceed 1e-9 Eh on three of five systems and are not acceptable by the rule of this series;
syrk is (dE at most 1.1e-9 Eh as std, dG at most 1.01 times std).

With `-scf_threshold 1e-7` (chain gfn2, n = 1) fp32 ends at dE 6.8e-12 Eh (std 4.5e-13), with 19 against 17
iterations (12 FP32 and 7 FP64 density calls). At the default threshold the SCF converges after one FP64 step on
water500 and the chains (table above), so the FP32 density error enters the final energy.

MOR41, first 30 of the sorted `test_cases/MOR41-testset/*/mol.xyz` (2 to 72 atoms, charge 0, singlet), gfn2:
max |dE| / max |dG| against CPU std 5.8e-11 / 1.3e-5, fp32 5.9e-11 / 1.3e-5, syrk 5.8e-11 / 1.3e-5 (all ED21);
iteration counts equal for syrk in 30 of 30, for fp32 different in 5 (ED02 +1, ED05 -1, ED11 -1, ED21 +1, ED22 -2).

## 4. Switch arrives

fp32: the FP32 row appears only with the variable, with as many calls as FP32 steps (water500: 2 FP32 solves + 9 FP32
pseudo steps = 11). syrk: no new row, the density phase halves (8445 to 4438 ms on water500) and the md5 changes.

## 5. Reproducibility

Gradient md5 of the 3 timed runs: 1 distinct of 3 in every cell and system, including chain gfn2 and PR24.
FP32 stall line ("FP32 phase stalled", verbosity 3): 0 in all cells of water500, chains and caffeine, 1 in all four
PR24 cells (as before this change).

## 6. Finite-difference gate (h = 0.005 Angstrom, atoms 0 to 4 x 3, max |g - FD|, Eh/Angstrom)

| system | std | fp32 | syrk |
|---|---|---|---|
| caffeine gfn2 | 4.168e-05 | 4.165e-05 | 4.168e-05 |
| PR24 gfn2 | 2.379e-05 | 2.379e-05 | 2.379e-05 |

The residual is the truncation error of the difference quotient (`ROCM_SCF_CONTROL_2026-11-30.md`, section 3).

## 7. NVE MD, PR24 gfn2, 100 steps (`-md ... -MaxTime 100 -dt 1 -thermostat none -seed 1 -T 300`, n = 1)

| cell | wall s | Etot step 0 / 100 (Eh) | drift | max - min of 11 values |
|---|---|---|---|---|
| std | 31.23 | -146.235690 / -146.234283 | 1.407e-3 | 3.160e-3 |
| fp32 | 30.78 | -146.235690 / -146.234282 | 1.408e-3 | 3.160e-3 |
| syrk | 30.96 | -146.235690 / -146.234282 | 1.408e-3 | 3.160e-3 |

## 8. ctest `-R "rocm|xtb|sqm|scf" -j1 --timeout 1800`

Without the switch and with `-xtb.rocm_density_fp32 true`: 309 run, 307 pass in both (skipped CUDA-only tests
counted as passed, disabled tests not run). The two failures are the same in both runs and do not depend on the
change: `gfnff_rocm_charge_groups` (Python module numpy missing) and `cli_sqm_16_scf_criterion_xtb` (CPU test).

## Conclusion

The FP32 density cuts the density phase by a factor of 20 per FP32 step (704 to 35 ms at water500) and the wall time by
25 % (water500 gfn2), 13 % (chain gfn2) and 15 % (chain gfn1), but at the default SCF threshold it moves the converged
energy by up to 1.3e-8 Eh from the CPU (about 12 times the default deviation, above the 1e-9 Eh limit on three of five
systems), because the SCF stops after a single FP64 step there. The dsyrk density halves the density phase in every
step and shortens the wall time by 14 % (water500), 6 % (chain gfn2) and 9 % (chain gfn1) at the accuracy of the default (dE
against CPU at most 1.1e-9 Eh as the default, dG at most 1.01 times, 1.5e-7 Eh/Angstrom from the default path), with equal
iterations, FD residuals, MD energies and MOR41 errors. Not examined: open shell, charged and periodic systems, the
host-driven loop, screened storage, systems above 2910 atoms, other GPUs, and an FP32 density limited to the early
iterations (for example while max|dq| > 1e-3).

## Decision and state of the defaults

- dsyrk is the default on ROCm since Nov 30, 2026 (operator-permitted last-bit change; `-xtb.rocm_density_syrk false`
  restores the GEMM and gives back the gradient of before bit for bit: peo201-chain gfn2, md5 identical to series cell 6).
  With the default the density phase of peo201-chain gfn2 is 621 ms in 12 calls against 1178 ms with `false` (one run each).
- The FP32 density stays off (`-xtb.rocm_density_fp32 true`): it fails the accuracy limit at the default SCF threshold.
- Open shell, charged and periodic systems were not examined by the measurement series; the ctest groups
  `rocm|xtb|sqm|scf` with the new default are listed in `AIChangelog.md`.
