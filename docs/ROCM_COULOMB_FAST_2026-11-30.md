# ROCm GFN-FF Coulomb far field with rsqrt, 2026-11-30

Opt-in faster far field of the ROCm GFN-FF Coulomb tile kernel (finding K1 of `docs/ROCM_POTENTIAL_FINDINGS_2026-11.md`).
Status: AI-generated, machine-tested on one AMD Radeon RX 9060 XT (gfx1200); human production testing pending. Default off.

## Implementation

- Pair term: E_ij = q_i q_j erf(gamma_ij r) / r with gamma_ij = 1 / sqrt(alp_i + alp_j). Far field: gamma_ij r >= 6
  (`GFNFF_COUL_FARFIELD_GAMMA_R`, tested as r^2 >= 36 (alp_i + alp_j)), where FP64 erf is 1.0 and E = q_i q_j / r.
- `k_coulomb_tiles_hip` (default) evaluates the far field as `sqrt(r2)`, `-1/(rij*rij)`, `qq*erf_v/rij`, `dEdr/rij`.
  `k_coulomb_tiles_fast_hip` (new, `rocm/gfnff_rocm.hip`) evaluates it as `ri = rsqrt(r2); e = qq*ri; fac = -e*ri*ri`
  when the cutoff is infinite (the default), the form of CUDA `k_coulomb_tiles`. Near field and finite cutoffs keep the
  statements of the default kernel. Both lock-step (128 x 128 tiles, N >= 2000) and shared-atomic walks (smaller tiles).
- On gfx1200 `rsqrt(double)` compiles to `v_rsq_f64` plus one FP64 refinement (`v_fma_f64` x3, `v_mul_f64` x2);
  `sqrt(double)` is 18 VALU instructions, `1.0/x` 12 (`v_div_scale`, `v_rcp`, `v_div_fmas`, `v_div_fixup`).
- Selection: the fast kernel is the default since Nov 30, 2026 (operator decision after this measurement);
  `-gfnff.rocm_coul_fast false` selects the former kernel. Per workspace since Dec 3, 2026
  (`FFWorkspaceHipImpl::coul_fast`; environment variable before); `launchCoulombTilesHip` and the multi-GPU row launch `launchCoulombTilesRowsHip` pick the kernel. The source of the
  former kernel is unchanged, so its output is bit-identical to the binary before this change (md5 on four systems).
  The measurements below were made with the switch as an opt-in (`=1` against the default of that time).
- Plugin ABI unchanged (29): new device kernel and static host function inside the plugin only; no change to
  `ComputationalMethod`, the C entry points or a shared class layout. `release/curcuma` has the same md5 before and after.

## 1. Default path is bit-identical

ISA: device assembly (`hipcc --cuda-device-only -S`, gfx1200) of the file before and after: all 145 kernels of the old
file have identical instruction streams (label numbers normalised), including the six `k_coulomb_tiles_hip<TI, TJ>`.

`-sp -dump_gradient`, `-method gfnff -gpu rocm -gpu_strict true -threads 10 -no_bmt`, fresh directory per run (no
`.topo.json`), baseline binary and plugin (HEAD `98668bb5`) against the new build without the variable, n = 1 each:

| system | atoms | tile | md5 of gradient dump, both binaries | energy, both binaries (Eh) |
|---|---|---|---|---|
| urea-water-cluster197 | 197 | 32x8 | 4c53632693357fcfa9753143685da63b | -28.604652508660553 |
| peo201-chain | 1410 | 32x16 | bc2cc87e82dc7cdee62af20aac4da224 | -203.517592119183377 |
| urea400-water1000 | 6200 | 128x128 | 3618ccdacb7a13703da5482b4c751724 | -857.078228271925923 |
| peo201x2-water1500.gfnff-min | 7320 | 128x128 | 915bb2cbc7fbf725f5e5845138eaf13f | -917.516169973840192 |

## 2. Accuracy against the CPU

Same command, `-gpu none` for the CPU reference, n = 1 per cell. max |dG| over all components in Eh/Angstrom.

| atoms | dE old vs CPU | dE fast vs CPU | dE fast vs old | max dG old vs CPU | max dG fast vs CPU | max dG fast vs old |
|---|---|---|---|---|---|---|
| 197 | 2.49e-13 | 2.45e-13 | 3.6e-15 | 3.00e-14 | 3.00e-14 | 4.3e-16 |
| 1410 | 1.39e-12 | 1.39e-12 | 0 | 3.91e-14 | 3.91e-14 | 4.3e-16 |
| 6200 | 7.73e-12 | 7.62e-12 | 1.1e-13 | 5.29e-14 | 5.29e-14 | 8.4e-16 |
| 7320 | 7.73e-12 | 7.73e-12 | 0 | 4.62e-14 | 4.62e-14 | 8.4e-16 |

The fast path is within the limits (not above twice the default deviation, below 1e-9 Eh and 1e-7 Eh/Angstrom) on all
four systems. That the fast kernel ran was checked with a rocprofv3 kernel trace (48 atoms: `k_coulomb_tiles_fast_hip<32, 8>`).

## 3. Finite-difference gate

urea3-water8 (48 atoms, `clusters/urea3-water8.gfn2-relaxed.xyz`), `-gpu rocm`, atoms 0, 9, 19, 29, 39 x 3 coordinates,
central differences of the `-sp` energies (16 digits from the gradient dump header), step 0.005 Angstrom.

| path | max abs(g - FD), Eh/Angstrom | analytic g fast vs old | FD fast vs old |
|---|---|---|---|
| default | 1.504e-04 | | |
| fast | 1.504e-04 | 0 (all 15) | <= 7.1e-13 |

The maximum is atom 29, y. Step series on GPU (default path) and CPU give the same values: 1.50e-4 (h = 0.01),
1.50e-4 (0.005), 8.0e-5 (0.0025), 1.4e-6 (0.00125) Angstrom; atom 0, x falls as h^2 (7.1e-5, 1.8e-5, 4.4e-6,
1.1e-6). The atom 29 surface is not smooth within 0.005 Angstrom on CPU and GPU alike; this is independent of the
Coulomb kernel and was not examined further.

## 4. ctest

`ctest -R "gfnff.*rocm|rocm.*gfnff" -j1`, 28 tests: before the change 27 passed, 1 failed; after the change without
the switch 27/1; after the change with `-gfnff.rocm_coul_fast true` 27/1. The failure is `gfnff_rocm_charge_groups`
in all three runs (`No module named 'numpy'`).

## 5. Time

MD step time, `-md S.xyz -method gfnff -gpu rocm -gpu_strict true -MaxTime N -dt 1 -no_bmt -threads 10`, ms per step
= (t120 - t20) / 100 of whole-process wall times, fresh directory per run. Per repetition the systems in turn, per
system default then fast; n = 5 per cell, all exits 0. One preceding run (7320 atoms, N = 20) was discarded: it took
2.79 s against 3.39 to 3.44 s for the same run in the series (first-run effect of the baseline document). The t20
values inside the series spread at most 0.06 s per cell.

| system | atoms | default median (min..max) | fast median (min..max) | change of the median |
|---|---|---|---|---|
| peo201x2-water1500.gfnff-min | 7320 | 38.13 (37.75..38.28) | 32.57 (32.24..32.68) | -14.6 % |
| urea400-water1000 | 6200 | 38.85 (38.59..39.33) | 35.76 (34.82..35.84) | -8.0 % |
| peo201-water500 | 2910 | 9.76 (9.72..10.06) | 9.46 (9.32..9.52) | -3.1 % |
| peo201-chain | 1410 | 5.08 (4.94..5.13) | 5.03 (4.97..5.12) | within the spread |

rocprofv3 `--kernel-trace --stats`, 7320 atoms, `-md ... -MaxTime 40` (41 force evaluations), default and fast
alternating, n = 3 each, ms per evaluation:

| quantity | default median (min..max) | fast median (min..max) |
|---|---|---|
| Coulomb tile kernel | 10.12 (10.01..10.20) | 4.63 (4.58..4.67) |
| all kernels | 37.26 (37.06..37.40) | 31.65 (31.35..31.77) |

## 6. Resources

`scripts/rocm_resource_report.py` on compiles with `-Rpass-analysis=kernel-resource-usage` (compiler estimate):

| tile | default VGPR | fast VGPR | spill (both) | occupancy waves/SIMD (both) | LDS B/block |
|---|---|---|---|---|---|
| 128x128 | 50 | 48 | 0 | 15 | 8704 |
| 64x64 | 50 | 48 | 0 | 14 | 4608 |
| 32x32 | 50 | 48 | 0 | 13 | 2560 |
| 32x16 | 56 | 52 | 0 | 16 | 1536 |
| 32x8 | 56 | 52 | 0 | 16 | 1024 |
| 32x4 | 57 | 57 | 0 | 16 | 768 |

The default kernels have the same values before and after the change.

## Conclusion

The fast far field halves the Coulomb tile kernel at 7320 atoms (10.12 to 4.63 ms per evaluation, n = 3) and shortens
the MD step by 14.6 % there, 8.0 % at 6200 and 3.1 % at 2910 atoms; at 1410 atoms the difference is within the spread
(n = 5 each). Energies and gradients move by at most 1.1e-13 Eh and 8.4e-16 Eh/Angstrom against the default path and
stay as close to the CPU as the default path on all four systems, and the finite-difference check gives the same result
on both paths. The default path is unchanged in ISA and bit-identical in output on the four systems.

Run-to-run reproducibility of the fast path (checked after the default change, gradient md5 of three runs each,
`-sp -dump_gradient`): peo201-chain 3 of 3 identical, peo201x2-water1500 3 of 3 identical.
