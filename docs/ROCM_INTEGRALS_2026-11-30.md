# ROCm S/H0 distance screen and ATM per-entry factors, 2026-11-30

Two opt-in kernels of the ROCm GFN1/GFN2 path (work package P10, findings S16 and S18 of
`docs/ROCM_POTENTIAL_FINDINGS_2026-11.md`). Status: AI-generated, machine-tested on one AMD Radeon RX 9060 XT
(gfx1200); human production testing pending. Both stages are the default since Nov 30, 2026 (operator decision after this measurement; `-xtb.rocm_int_screen 0` and `-xtb.rocm_atm_fast false` restore the former kernels, giving back the gradient of before bit for bit, peo201-chain gfn2 md5 925805345aa5).

## Implementation

- Stage 1, `-xtb.rocm_int_screen 1` (`k_overlap_h0_scr<true>` in `rocm/xtb_hip_context.hip`): S and H0 are zeroed
  (`hipMemsetAsync`), atom pairs farther apart than a kind-pair cutoff Rc are skipped, only shell pairs a <= b are
  computed and written to both triangles. `=2` (`k_overlap_h0_scr<false>`) screens but computes both triangles.
- Rc (`intScreenRadius`, derivation in the comment above the kernel): |S_mu nu| <= T_A T_B n_pA n_pB c_maxA c_maxB
  (pi/g)^1.5 E[(1+|t|)^L] (1+R)^L exp(-mu R^2), g = a_minA + a_minB, mu = a_minA a_minB / g, t ~ N(0, 1/(2g)),
  L = l_maxA + l_maxB, T = 1 (s, p) or 2 (d); Rc is the root of bound = 1e-14 beyond the maximum of the right side.
  Kinds are atoms with equal (a_min, c_max, n_p, l_max); table built once per basis (`intScreenBuild`).
- Stage 2, `-xtb.rocm_atm_fast true` (`k_d4_atm_fac`, `k_d4_atm_sqrt_abs`, `k_d4_atm_nl_bf`): per neighbour entry
  (a, x) v, r^2, 1/r, 1/r^2, r0_ax, sqrt|C6_ax|, dC6/dCN / C6, sqrt(r4r2_x); the C6 matrix becomes sqrt|C6| in place
  (rebuilt by `k_d4_atm_c6mat` before every ATM launch). Per triple one rsqrt, one cbrt ((r0/r)^(16/3) = q^5 cbrt(q))
  and one division remain, as in the periodic `k_d4_atm_pbc_u`. Gather per atom and the block tree are unchanged.
- Both per context since Dec 3, 2026 (environment variables read once per process before). Evidence: profiler rows `integrals: overlap + H0 (screened)` and
  `post-SCF: ATM kernel (fast)`; with `CURCUMA_GPU_PROFILE=1` stage 1 prints the kind count and largest Rc.
- Cell: neither stage runs. `xtb_native.cpp` reaches `beginComputed` (computeIntegrals) and `d4PostScfDevice` only with
  `!m_pbc`; the periodic path uses `k_overlap_h0_pbc*` and `k_d4_atm_pbc_*`. GFN1 has no D4, so stage 2 is GFN2 only.
- Plugin ABI unchanged (29): new kernels and members of the plugin-internal `Impl` only; `release/curcuma` md5
  c7bb77a437cd74859af25ef654697866 before and after.

## 1. Default path is bit-identical

Device assembly of `xtb_hip_context.hip` (`hipcc --cuda-device-only -S`, gfx1200, labels normalised): all 153 kernels
of the former file have identical instruction streams, including `k_overlap_h0`, `k_d4_atm_nl_b`, `k_d4_atm_nl`,
`k_overlap_h0_pbc`, `k_d4_atm_pbc_u`; 5 kernels are new. Resource table (`scripts/rocm_resource_report.py`): the 152
former rows are unchanged; new: `k_overlap_h0_scr<true>` 176 VGPR, `<false>` 174, `k_d4_atm_nl_bf` 94,
`k_d4_atm_fac` 64, `k_d4_atm_sqrt_abs` 10, all without spill (`k_overlap_h0` 174, `k_d4_atm_nl_b` 97).

`-sp -dump_gradient -gpu rocm -gpu_strict true -threads 10 -no_bmt`, baseline (HEAD `c404ae0c`) against the new build
without the variables, n = 1 each: gradient md5 equal on 5 of 5, energies equal to all printed digits:

| system | atoms | method | energy, both binaries (Eh) |
|---|---|---|---|
| peo201-chain | 1410 | gfn2 | -2088.253403393340704 |
| peo201-chain | 1410 | gfn1 | -2230.641602664179118 |
| peo201-water500 | 2910 | gfn2 | -4624.269130505660542 |
| PR24 (MOR41) | 120 | gfn2 | -146.403860984113066 |
| caffeine | 24 | gfn2 | -42.147230250850605 |

## 2. Accuracy

S and H0 of peo201-chain against the default kernel (device download, one run each): mode 1 max |dS| 1.3e-13 (gfn2)
and 1.6e-13 (gfn1), max |dH0| 5.9e-14 and 8.9e-14; mode 2 max |dS| 1.0e-16 and 4.4e-18. Zeroed AO elements 78.3 %
(gfn2) and 69.3 % (gfn1); the largest default value among them is 1.0e-16 and 4.4e-18 (mode 2). The mode 1 difference
is the asymmetry of the default S (its triangles differ by up to 7.4e-14 and 1.2e-13 by summation order).
Largest Rc: 20.7 Bohr (H, C, O, N), 25.2 Bohr (gfn1 chain), 48.8 Bohr (PR24).

Against `-gpu none`, n = 1 per cell; max |dE| Eh / max |dG| Eh/Angstrom:

| system | default | stage 1 | stage 1, mode 2 | stage 2 | both |
|---|---|---|---|---|---|
| chain gfn2 | 3.82e-11 / 1.92e-06 | 7.87e-11 / 2.01e-06 | 3.77e-11 / 1.93e-06 | 3.82e-11 / 1.92e-06 | 7.87e-11 / 2.01e-06 |
| chain gfn1 | 1.24e-10 / 6.64e-06 | 1.49e-10 / 6.65e-06 | 1.32e-10 / 6.66e-06 | 1.24e-10 / 6.64e-06 | 1.49e-10 / 6.65e-06 |
| water500 gfn2 | 1.08e-09 / 7.96e-06 | 1.10e-09 / 8.01e-06 | 1.09e-09 / 7.99e-06 | 1.08e-09 / 7.96e-06 | 1.10e-09 / 8.01e-06 |
| PR24 gfn2 | 5.85e-11 / 1.02e-06 | 5.85e-11 / 1.02e-06 | 5.84e-11 / 1.02e-06 | 5.85e-11 / 1.02e-06 | 5.85e-11 / 1.02e-06 |
| caffeine gfn2 | 2.69e-11 / 2.42e-06 | 2.69e-11 / 2.42e-06 | 2.69e-11 / 2.42e-06 | 2.69e-11 / 2.42e-06 | 2.69e-11 / 2.42e-06 |

Against the default GPU path: stage 1 at most 4.0e-11 Eh and 2.2e-7 Eh/Angstrom (chains, water500), PR24 and caffeine
below 3e-14 Eh; stage 2 energies equal to all printed digits, gradients within 1.4e-17. dG stays within 1.05 times
the default. water500 is above 1e-9 Eh in every cell, the default path included (1.08e-9); the stages add 2e-11.
MOR41, first 30 of the sorted `test_cases/MOR41-testset/*/mol.xyz`, gfn2, both stages: max |dE| 5.75e-11 / max |dG|
1.27e-5 against CPU (default the same, both at ED21); both against default 4.3e-14 Eh, 7.9e-13 Eh/Angstrom.

## 3. Time

`-sp` as in section 1, three warm-up runs (discarded), per repetition the systems in turn, per system the cells in
turn; n = 3 per cell, median (min..max). Wall: whole process, s. Profiler rows (`CURCUMA_GPU_PROFILE=1`, separate
runs, same order, n = 3): overlap + H0 and ATM kernel in ms, sum of all phases in s. 120 runs, all exit 0, no fallback.

| system | cell | wall | overlap + H0 | ATM kernel | phase sum |
|---|---|---|---|---|---|
| chain gfn2 | default | 6.01 (6.01..6.02) | 503.6 (503.6..503.7) | 377.6 (375.7..396.0) | 4.82 |
| chain gfn2 | stage 1 | 5.61 (5.59..5.61) | 86.9 (86.7..89.4) | 378.0 (375.0..380.4) | 4.40 |
| chain gfn2 | stage 2 | 5.77 (5.77..5.79) | 494.9 (494.8..495.1) | 126.6 (121.7..127.2) | 4.55 |
| chain gfn2 | both | 5.36 (5.36..5.37) | 87.2 (86.9..90.9) | 124.0 (123.7..124.7) | 4.15 |
| chain gfn1 | default | 8.61 (8.60..8.62) | 1657.2 (1656.7..1658.1) | - | 7.36 |
| chain gfn1 | stage 1 | 7.26 (7.26..7.29) | 348.8 (346.1..349.0) | - | 6.05 |
| chain gfn1 | stage 2 | 8.44 (8.42..8.44) | 1594.3 (1592.3..1603.5) | - | 7.20 |
| chain gfn1 | both | 7.25 (7.22..7.26) | 341.6 (341.0..342.2) | - | 5.99 |
| water500 gfn2 | default | 24.98 (24.98..24.98) | 2806.8 (2798.7..2808.6) | 505.6 (504.9..507.1) | 23.79 |
| water500 gfn2 | stage 1 | 22.37 (22.36..22.37) | 192.4 (191.3..193.5) | 507.1 (505.5..507.9) | 21.17 |
| water500 gfn2 | stage 2 | 24.55 (24.53..24.59) | 2763.8 (2761.9..2764.6) | 163.0 (162.2..165.8) | 23.40 |
| water500 gfn2 | both | 22.02 (21.99..22.05) | 193.6 (192.3..193.7) | 163.0 (160.8..163.2) | 20.85 |
| PR24 gfn2 | default / both | 1.69 / 1.73 (1.67..1.73) | 9.1 / 7.4 | 2.7 / 1.0 | 0.57 / 0.58 |
| caffeine gfn2 | default / both | 1.39 / 1.34 | 1.4 / 1.4 | 0.1 / 0.1 | 0.25 / 0.25 |

PR24 and caffeine: all four cells within 1.66 to 1.73 s and 1.33 to 1.39 s. The default kernel row of gfn1 chain
differs by 4 % between the default and stage 2 cells (1657 against 1594 ms, the same kernel; cause not examined), so
row differences of this size are within the run-to-run state. Start to `context ready` took 1.04 to 1.10 s in every
timed run (spread at most 0.06 s per cell), so the wall differences come from the computation.

NVE MD, PR24 gfn2, `-md in.xyz -method gfn2 -MaxTime 100 -dt 1 -thermostat none -seed 1 -T 300 -print_frequency 10`,
n = 1 per cell: wall 31.11 (default), 30.51 (stage 1), 30.71 (stage 2), 30.56 s (both); Etot -146.235690 /
-146.234282 Eh at step 0 / 100 in every cell, drift 1.408e-3, max - min of 11 values 3.160e-3, all 11 printed Etot
values equal to the default.

## 4. Switches and reproducibility

The `(screened)` and `(fast)` rows appear only with the variables (120 timing runs); stage 2 shows no ATM row change
on gfn1 (no ATM there). Gradient md5 of the 3 timed runs: 1 distinct of 3 in every cell of the five systems, including
peo201-chain gfn2 and PR24 with both stages.

## 5. Finite-difference gate (h = 0.005 Angstrom, atoms 0 to 4 x 3, max |g - FD|, Eh/Angstrom)

| system | default | both | analytic g both vs default | FD both vs default |
|---|---|---|---|---|
| caffeine gfn2 | 4.168e-05 (atom 4, y) | 4.168e-05 | 3.7e-15 | 2.1e-12 |
| PR24 gfn2 | 2.379e-05 (atom 0, z) | 2.379e-05 | 5.5e-15 | 8.5e-12 |

The residual is the truncation error of the difference quotient (`ROCM_SCF_CONTROL_2026-11-30.md`, section 3).

## 6. ctest `-R "rocm|xtb|sqm|scf" -j1 --timeout 1800`

Without the switches and with `-xtb.rocm_int_screen 1 -xtb.rocm_atm_fast true`: 309 run, 307 pass in both
(skipped CUDA-only tests counted as passed, disabled tests not run). The two failures are the same in both runs and
do not depend on the change: `gfnff_rocm_charge_groups` (Python module numpy missing) and
`cli_sqm_16_scf_criterion_xtb` (CPU test). The periodic tests `pbc_xtb_gpu_parity_rocm`, `pbc_xtb_gpu_fallback_rocm`
and `pbc_xtb_gpu_combinations_rocm` pass in both runs; with a cell the default kernels run (see Implementation).

## Conclusion

The distance screen cuts the S/H0 build by a factor of 5.8 on peo201-chain gfn2 (504 to 87 ms), 4.8 on gfn1 and 14.6
on peo201-water500 (2807 to 192 ms), shortening `-sp` by 7 %, 16 % and 10 %; the per-entry ATM factors cut the ATM
kernel by a factor of 3.0 to 3.1 and `-sp` by 4 % and 2 % (n = 3 each, both together 11 % and 12 % on the GFN2 systems).
Energies move by at most 4.0e-11 Eh and gradients by 2.2e-7 Eh/Angstrom from the default GPU path, the distance to the
CPU stays within 1.05 times that of the default, and the finite-difference check and the MD energies are unchanged. On
120 and 24 atoms neither stage changes the wall time.

## Decision and state of the defaults

- Default on: screening mode 1 and the fast ATM kernel, vacuum only (with a cell the former path runs). Reproducibility
  of the default: gradient md5 identical in 3 of 3 runs on peo201-chain gfn2.
- The ctest group `rocm` with the new defaults is listed in `AIChangelog.md`.
