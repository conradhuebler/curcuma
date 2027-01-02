# Native QM on ROCm (`-gpu rocm`)

AI-generated, machine-tested; human production testing pending. Every CUDA device path of the native QM engine
(HF, KS-DFT, RI, MP2, ECP; `qm_methods/cuda/qm_gpu_*`) has a HIP mirror under `qm_methods/rocm/qm_hip_*` that exports
the same plugin entries with the prefix `curcuma_rocm_`. All numbers below come from one AMD Radeon RX 9060 XT
(gfx1200, RDNA4, wave32, 16 GB), ROCm/hipcc 7.2, Nov 2026. Measurements per package: [QM_ROCM_STATUS.md](QM_ROCM_STATUS.md);
plan: [QM_ROCM_WP.md](QM_ROCM_WP.md); the CUDA side: [QM_GPU_ROADMAP.md](QM_GPU_ROADMAP.md).

## What runs

Deviation = largest difference between the ROCm run and the CPU run of the same binary (same density where a part is
compared alone). E_elec was compared at the 10 printed decimals in every listed case.

| Stage | Plugin entries (`curcuma_rocm_...`) | Tests (`CURCUMA_QM_GPU_BACKEND=rocm`) | Measured deviation from the CPU |
|---|---|---|---|
| Stored ERI tensor, J/K (Q-G1/Q-G2) | `create_qm_jk_spin`, `create_qm_eri_jk_spin` | `qm_gpu_jk_*`, `qm_gpu_eri_*` | ERI elements <= 1.7e-14 (H2O def2-QZVP); E_elec equal |
| Integral-direct J/K, FP32 phase, f/g shells | `create_qm_direct_jk_spin` | `qm_gpu_direct_*`, `qm_fg_*`, `qm_gpu_fg_*` | dJ <= 1.1e-14, dK <= 5.3e-15; E_elec equal (fp64 and mixed) |
| Device-resident RHF/RKS SCF loop | `create_qm_scf_ks` | `qm_gpu_scf_*` | total energy <= 6.8e-13 Eh (stored), <= 2.5e-12 Eh (direct mixed), benzene |
| 2e (RHF/UHF) and 1e gradients | `create_qm_grad2e_uhf`, `create_qm_grad1e` | `qm_gpu_grad_*`, label `qm_gpu_uhf` | 2e <= 6.2e-12, 1e <= 5.0e-13 Eh/Bohr (benzene) |
| Kohn-Sham XC (LDA/GGA/meta-GGA, spin, gradient, double-hybrid parts) | `create_qm_xc_spin` | label `qm_gpu_dft` (77) | V_xc rel <= 1.6e-14; total gradient <= 4.6e-11 Eh/Angstrom (benzene TPSS) |
| RI: packed 3-index, metric solve, low memory, RI gradient | `create_qm_ri_packed`, `create_qm_ri_ysolver`, `create_qm_ri_lowmem`, `qm_ri_grad`, `qm_ri_lower_solve` | `qm_ri_*`, `qm_gpu_ri_*` | dJ <= 8.5e-14, dK <= 1.8e-14; 3-index gradient <= 1.7e-13 Eh/Bohr |
| MP2, RI-MP2, MP2/PT2 2e gradient | `qm_mp2_energy`, `qm_rimp2_energy`, `create_qm_mp2_grad2e` | `qm_gpu_mp2_*`, `qm_gpu_rimp2_*` | E_corr equal at 12 decimals; 2e gradient <= 9.9e-14 Eh/Bohr (benzene) |
| ECP matrix and gradient | `create_qm_ecp_v1` | label `qm_gpu_ecp`, `qm_ecp_gpu_*` | matrix <= 7.96e-13 (CeF4, max\|V\| 528); ECP gradient <= 6.6e-17 Eh/Bohr |

The open-shell SCF loop stays on the host on both backends (counted `qm_uhf_scf`, by design), as do the PT2
intermediates of the double-hybrid gradient (counted `qm_dh_grad_pt2`).

## Build

```bash
cmake -DUSE_ROCM=ON -DCMAKE_PREFIX_PATH=/opt/rocm [-DROCM_GPU_ARCH=gfx1200] <source>
make -j8            # builds libcurcuma_rocm.so next to curcuma
nm -D --defined-only libcurcuma_rocm.so | grep -c 'curcuma_rocm_.*qm'   # 17: 16 QM entries + the probe
```

- `ROCM_GPU_ARCH` is read from `rocminfo` when not given; a list (`"gfx1100;gfx1200"`) builds one code object per entry.
- Only RDNA architectures (gfx10xx/gfx11xx/gfx12xx) are accepted: the kernels assume a 32-lane wavefront
  (`__syncwarp`, 32-thread warp reductions). gfx1200 is the only architecture that was run.
- Each `qm_hip_*.hip` is compiled by its own hipcc custom command (block `if(USE_ROCM)` of `CMakeLists.txt`, lists
  `QM_HIP_SOURCES`/`QM_HIP_HEADERS`) and linked into the plugin with rocBLAS and rocSOLVER.

## Tests

```bash
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -L qm_gpu --output-on-failure          # 192 tests (labels qm_gpu, _dft, _ecp, _uhf, _fg)
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm.*gpu|gpu.*qm|qm_ri|qm_uhf|qm_fg|qm_mp2|qm_ecp|qm_dh|qm_mgga|qm_lmp2"
```

The scripts take `--gpu cuda|rocm` (or `--gpu-backend`), default `cuda` or `$CURCUMA_QM_GPU_BACKEND`. Without the
plugin or a device they exit 77 (skip). Tolerances are the CUDA ones (energies 1e-9 Eh, tensors 1e-12, gradients
1e-9 Eh/Bohr; the scripts parse the total energy at 8 decimals).

Result on the RX 9060 XT (Nov 17, 2026): the 192 tests of the labels `qm_gpu*` pass with 0 skipped (679 s of test
time); the wider regex (670 tests) has one failure, `qm_dh_grad_threads_benzene_dsd-pbep86-d3bj`, a CPU-only bitwise
thread check (9.0e-15) that fails without the ROCm code as well.

## Timing on the RX 9060 XT

Wall time of the whole `-sp` process (s), HF and B3LYP/def2-SVP, `-qm.threads 4` on the CPU side, defaults, minimum
of 2 runs; energies equal at 10 decimals:

| Molecule (functions) | HF CPU | HF ROCm | B3LYP CPU | B3LYP ROCm | HF gradient CPU / ROCm | B3LYP gradient CPU / ROCm |
|---|---|---|---|---|---|---|
| H2O (24) | 0.02 | 0.12 | 0.09 | 0.19 | 0.03 / 0.14 | 0.10 / 0.22 |
| formaldehyde (38) | 0.03 | 0.14 | 0.18 | 0.25 | 0.06 / 0.19 | 0.22 / 0.32 |
| benzene (114) | 0.78 | 0.53 | 2.08 | 0.93 | 1.52 / 1.43 | 3.01 / 1.91 |
| caffeine (246) | 18.36 | 6.22 | 29.74 | 9.99 | 27.23 / 14.68 | 39.34 / 18.79 |

For H2O and formaldehyde the CPU is faster (the device runs cost about 0.1 s more); from benzene on ROCm is faster, except the HF gradient of benzene (about equal). Thresholds and the per-kernel
breakdown: [QM_ROCM_STATUS.md, WP9](QM_ROCM_STATUS.md#wp9-closing-checks-timing-docs).

## Fixed kernels for classes with one f shell (Dec 31, 2026, 🤖, ⚙️ one RX 9060 XT)

Two opt-in switches, default off: `CURCUMA_QM_GPU_DIRECT_MD_F=1` (J/K, 54 classes in `qm_hip_direct_md_f0..f8.hip`) and `CURCUMA_QM_GPU_GRAD_MD_F=1` (2e gradient). Port of the SYCL kernels for quartets with exactly one f shell; they also run in the UHF/UKS path. Diagnostics: `_BLOCKS` (capped grid with grid-stride loop) and `_CLASS=abcd,...`.

- Caffeine pbe/def2-TZVP, median of 3: wall 354.1 s (both off), 276.1 (J/K on), 325.7 (gradient on), 246.8 (both on, -30.3 %). J/K 206.5 to 128.1 s, 2e gradient 132.5 to 102.7 s.
- Accuracy: energies of 12 runs within 1.2e-11 Eh; gradient between settings at most 3.0e-10 Eh/A (two runs with both off differ by 3.5e-10). Difference to the CPU 3.2e-8 Eh/A with both off as well (origin not examined).
- Open shell (H2CO+ hf/pbe/b3lyp, 15-atom radical pbe/b3lyp, n = 1): energies equal to 10 digits, 2e gradient against the CPU on the same density at most 5.1e-13 Eh/Bohr.
- Trap: with a capped grid the gradient classes (32|01) and (32|10) gave a wrong result when `mdfBody` was inlined; `noinline` removes it (compiler cause not proven, no minimal example). Only 6 of 48 J/K classes were checked with a forced-inline grid-stride loop.
- Tests: `ctest -R qm_gpu_rocm_f` (switch on, capped, off, CPU; gradient limit 1e-11 Eh/A).
- Not tested: other spin states (triplets), FP32 phase with open shell, g shells, other cards, a second structure class (peptide). The build takes 22 minutes (nine translation units against spills).

## V_xc levers from CUDA (Jan 2, 2027, 🤖, ⚙️ one RX 9060 XT)

Four opt-in switches of `cuda/qm_gpu_xc.cu`, ported to `rocm/qm_hip_xc.hip` (the resident loop in `rocm/qm_hip_scf.hip`
hands its orbitals over); all off by default on ROCm, no ABI change:

- `CURCUMA_QM_GPU_XC_ORB=1`: V_xc over the occupied orbitals (on CUDA on unless `=0`; the setup has no field for a parameter).
- `-qm.gpu_xc_ao_cache 0.5`: AO values kept on the card between the SCF steps.
- `-qm.gpu_xc_fp32 on`: FP32 matrix products in the early SCF steps (`auto` stays off on ROCm).
- `-qm.gpu_xc_incremental 1e-3`: V_xc from the change of the density, FP32 products.

The last three act on the closed-shell AO screening path only; open shell (UKS) and the orbital products there are unchanged.

Caffeine (24 atoms) def2-SVP, `-sp -gradient`, resident loop, median of 3; V_xc = time of all V_xc builds, wall = whole process:

| Switch | pbe V_xc / wall (s) | b3lyp V_xc / wall (s) | benzene pbe V_xc / wall (s) |
|---|---|---|---|
| none | 3.32 / 18.13 | 3.02 / 17.54 | 0.405 / 2.93 |
| orbitals | 2.75 / 17.60 | 2.52 / 17.01 | 0.351 / 2.86 |
| AO cache | 3.12 / 17.97 | 2.83 / 17.33 | 0.362 / 2.88 |
| FP32 phase | 2.10 / 16.99 | 2.00 / 16.54 | 0.330 / 2.83 |
| incremental | 2.21 / 17.01 | 1.91 / 16.42 | 0.322 / 2.85 |
| orbitals + cache + FP32 | 1.64 / 16.61 | | |
| all four | 1.03 / 16.07 | | |

- Stage times (caffeine pbe, `CURCUMA_QM_GPU_XC_PROFILE=1`, n = 1): AO 354 / X = phi P 1314 / density and functional 258 /
  W = phi^T Y 1633 ms without a switch, 20 / 468 / 291 / 1007 ms with orbitals + cache + FP32.
- Energies within 4.3e-11 Eh of the runs without a switch (b3lyp incremental; all others within 1.1e-11), gradients within
  2.1e-9 Eh/A (benzene FP32 phase); two runs without a switch differ by up to 1.7e-10 Eh/A. Against the CPU the caffeine gradient
  differs by 3.3e-8 (pbe) and 6.2e-8 Eh/A (b3lyp) with or without the switches, also in the build before the port.
- Iterations: equal with and without a switch in the resident loop above (21, 19, 13). FP32 phase in the host loop
  (`qm_gpu_dft` benzene cases, `-qm.gpu_scf on -qm.gpu_direct off`, n = 1): pbe with RI-J 20 iterations against 14 without
  the switch (device and CPU), tpss with RI-J 18 and b3lyp (device loop, no RI) 17 against 14 on the CPU, same energy; the
  AO cache alone keeps 14. Cause not examined, so the FP32 cases of `qm_gpu_dft` stay skipped on ROCm.
- Caffeine def2-TZVP pbe (494 functions, energy, n = 1): V_xc is 12.2 of 355 s; J/K dominates there.
- Tests: `ctest -R qm_gpu_rocm_xc` (each switch on benzene pbe, orbitals on benzene tpss, each switch on the methyl radical UKS
  where it must change nothing; switch on against off and the CPU).
- Not tested: other cards, g shells, charged or metallic systems, `-opt`/`-md`, the host SCF loop with RI.

## Limits

- **FP64 rate**: gfx1200 runs FP64 at about 1/28 of FP32 (measured 0.40 TFLOP/s FP64, 11.3 TFLOP/s FP32). H2O and
  formaldehyde are slower than on the CPU. Slower than 4 CPU threads at every measured size: the device 2e gradient
  (benzene 884 against 609 ms, caffeine 8.4 against 7.7 s) and the canonical MP2 gradient of benzene (3.4 against 3.1 s
  wall). Slower than 8 threads: the Becke weight derivative at 1410 atoms (29.3 against 10.0 s). On CH3I (long iodine
  contractions) the ERI tensor takes 236 against 34 ms and the 2e gradient 529 against 95 ms per geometry, so `-opt`
  takes 11.0 s against 2.3 s on the CPU.
- **Memory** (16 GB): the canonical MP2 needs the n^4 tensor; benzene (n 114) runs, caffeine (n 246, 29.5 GB) falls back
  to the CPU (counted `qm_mp2`); the limit lies between (about n 200 by the n^4 estimate, not measured). The resident RI
  tensor takes about 20 n^3 bytes (n <= 900 resident is an estimate, measured up to caffeine); above it the tensor
  streams from host memory.
- **ECP**: the device ECP matrix differs from the CPU by up to 1.5e-15 of max|V| (CeF4 7.96e-13), about 10x the CUDA
  difference; within the test limit (5e-15 max|V|). FP contraction is not the cause (`-ffp-contract=off` changes CeF4 only to 7.39e-13); the device `pow`/`exp` (ocml) round differently from glibc in 25 % / 6 % of sampled arguments (1 ulp), the likely but unproven source.
- **Register pressure**: several large kernels spill (VGPR spills up to 8479 in the (dd|dd) md kernel, SGPR spills in the
  gradient kernels); all ran correctly, none was tuned.
- Not tested: CDNA (wave64; refused at configure time), other RDNA cards (gfx11, gfx1201), more than one card, multi-GPU.
  No human production run.
