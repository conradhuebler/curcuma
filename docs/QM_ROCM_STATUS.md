# Native QM on ROCm: status per package

AI-generated, machine-tested at most. Plan and acceptance rules: [QM_ROCM_WP.md](QM_ROCM_WP.md). Hardware of every
measurement: AMD Radeon RX 9060 XT (gfx1200), hipcc 7.2 (HIP 7.2.53211), rocBLAS 5.2, Manjaro, Nov 2026.
User-facing summary: [QM_ROCM.md](QM_ROCM.md).

## Summary (end of WP9, Nov 17, 2026)

| WP | Content | State |
|---|---|---|
| 0 | HIP common header, CMake rule, backend option of the test scripts | machine-tested |
| 1 | stored ERI tensor, J/K | machine-tested |
| 2 | integral-direct J/K, FP32 phase, f/g shells | machine-tested |
| 3 | device-resident RHF/RKS SCF loop | machine-tested |
| 4 | 2e (RHF/UHF) and 1e gradients | machine-tested |
| 5 | Kohn-Sham XC incl. spin, gradient, double-hybrid parts | machine-tested |
| 6 | RI fitting, low-memory paths, RI gradient | machine-tested |
| 7 | MP2, RI-MP2, MP2/PT2 2e gradient | machine-tested |
| 8 | ECP matrix and gradient | machine-tested |
| 9 | closing checks, timing, docs | machine-tested (section WP9) |

All 16 QM plugin entries of the CUDA plugin are exported by `libcurcuma_rocm.so`; the 192 tests of the labels
`qm_gpu*` pass on ROCm with 0 skipped. Nothing has been reviewed or production-tested by a human.

## WP0: foundations

**State: machine-tested** (Nov 16, 2026). No QM kernel is ported; every QM device path with `-gpu rocm` still falls
back to the CPU.

### What exists

- `src/core/energy_calculators/qm_methods/rocm/qm_hip_common.hiph`: error macros for `hipError_t` and `rocblas_status`
  (`QMHIP_CHECK_WHY`, `QMHIP_BLAS_WHY`, `QMHIP_CHECK_FAIL`, `QMHIP_BLAS_FAIL`, `QMHIP_OK`, `QMHIP_BLAS_OK`), device helpers
  (`deviceName` = `"rocm:<name>"`, `computeUnits`, `memInfo`, `createStream`, `EventTimer`), the cuBLAS/cuSOLVER enums
  mapped to rocBLAS (`OP_N`, `FILL_LOWER`, `SIDE_RIGHT`, `DIAG_NON_UNIT`, `EIG_VECTOR`, ...), and wrappers for every BLAS/solver
  call of `cuda/qm_gpu_*` (gemm D/S, gemv D, syrk D/S, syr2k D, trsm D, gemm strided batched D, syevd D plus its workspace
  query). The header comment lists the CUDA-to-HIP name map and the library differences (math mode, atomics, rocSOLVER
  workspace, `E` array of `dsyevd`, stride types).
- `qm_methods/rocm/qm_hip_smoke.hip`: compiles the header and exports `curcuma_rocm_qm_probe(device, buf, len)` (one kernel
  plus one `qmhip::gemv` on an identity, exact comparison). Nothing in the core calls it.
- `CMakeLists.txt`, block `if(USE_ROCM)`: list `QM_HIP_SOURCES` (now only the smoke file) and `QM_HIP_HEADERS` (DEPENDS of
  every QM HIP object), one hipcc custom command per source with the flags of the existing xTB/GFN-FF TUs, target
  `curcuma_hip_qm`, objects linked into `libcurcuma_rocm.so`. Each package appends its `.hip` and `.hiph` files there.
- Test scripts `test_cases/qm_gpu/check_qm_gpu{,_eri,_direct,_scf,_grad}.py`, `test_cases/qm_gpu_dft/check_qm_gpu_dft.py`,
  `test_cases/qm_ecp/check_qm_gpu_ecp.py`: option `--gpu cuda|rocm`, default `cuda` or `$CURCUMA_QM_GPU_BACKEND`. Device
  output markers are matched with the backend name (`J/K on rocm`, ...). For a backend other than cuda: exit 77 when the
  device path did not run and the plugin lacks the entry point of the stage (`no entry point` in the run output, or
  `nm -D` of the plugin; the ECP script checks `curcuma_rocm_create_qm_ecp_v1` before running). The cuda path is
  unchanged. No `CMakeLists.txt` of the tests was changed.

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8 curcuma_rocm
nm -D --defined-only libcurcuma_rocm.so | grep curcuma_rocm_qm_probe
# all QM GPU tests with the ROCm backend, without a second test list:
CURCUMA_QM_GPU_BACKEND=rocm ctest -L "^qm_gpu$|^qm_gpu_dft$|^qm_gpu_ecp$" -j4
# a single script:
python3 ../qm_rocm/test_cases/qm_gpu/check_qm_gpu.py --curcuma ./curcuma --xyz ../qm_rocm/test_cases/qm_grad/H2O_distorted.xyz --gpu rocm
```

The probe is not callable by `dlopen` of the plugin alone (its other objects bind core symbols of the `curcuma`
executable); it was run from a standalone program linking `qm_hip_smoke.hip.o` with libamdhip64 and rocBLAS.

### Measured

| Check | Result |
|---|---|
| hipcc of `qm_hip_smoke.hip` with `-Wall -Wextra` | 0 warnings |
| `make -j8 curcuma_rocm` | exit 0, 0 warnings in the log |
| `nm -D libcurcuma_rocm.so` | `curcuma_rocm_qm_probe` exported (T) |
| probe on device 0 | rc 0, `rocm:AMD Radeon RX 9060 XT, 16 multiprocessors, 16086/16304 MiB free` |
| `-sp caffeine.xyz -method gfnff -gpu rocm`, plugin with and without the smoke object | -4.67273706 Eh both, `-dump_gradient` files byte-identical, no fallback |
| same with `-method gfn2` | -42.14723025 Eh both, gradient files byte-identical, no fallback |
| scripts, `--gpu cuda`, no CUDA plugin built (H2O_distorted: jk, eri, direct, scf, grad, grad with `-qm.gpu_eri false`, dft modes xc/scf/grad/opt/fallback; ECP case hf_ch3i_def2-SVP) | 12/12 exit 77 |
| the same 12 calls with `--gpu rocm` (plugin without QM entries) | 12/12 exit 77 |
| `ctest` labels qm_gpu, qm_gpu_dft, qm_gpu_ecp (118 tests), default and `CURCUMA_QM_GPU_BACKEND=rocm` | each: 115 skipped, 0 failed, 3 not run |

The "without" plugin was relinked by hand from the same objects minus `qm_hip_smoke.hip.o` (the background base build
had already picked up the WP0 CMake rule). The 3 tests not run are `qm_gpu_dft_wgrad_*`: the executable
`test_qm_gpu_wgrad` is not built in this build directory; they do not depend on the scripts. `dump_qm_energy` is not
built there either, so the ECP script was only checked up to its skip (both backends skip before the first run).

`hipDeviceAttributeMultiprocessorCount` gives 16 on this card, rocminfo lists 32 compute units (WGP mode: one WGP
holds two CUs). Grid sizes ported from the CUDA files with `multiProcessorCount` therefore see half the CU count.

### Open

- No plugin entry file change was needed: the CUDA QM entries are exported from the `qm_gpu_*.cu` files themselves
  (`gpu_plugin_entry_cuda.cpp` holds no QM code), so the HIP mirrors export `curcuma_rocm_create_qm_*` from their own
  `.hip` files. The mirror of `cuda/qm_gpu_jk_cuda.h` belongs to WP1.
- The wrappers are compiled; only `createBlas`, `gemv`, `memInfo`, `deviceName`, `computeUnits` ran on the device.
  gemm, syrk, syr2k, trsm, gemm strided batched and syevd (with `syevdWorkspace` + `rocblas_set_workspace`) are first run
  by the package that uses them.
- `fp32ToFp64Ratio()` returns 0: HIP has no FP32:FP64 ratio for AMD devices. `qm_gpu_direct.cu` chooses its FP32 path from
  that ratio; WP2 needs a rule for gfx1200 (low FP64 rate).
- Tests registered only `if(USE_CUDA)` in `test_cases/qm_gpu_dft/CMakeLists.txt` (meta-GGA, double hybrids) do not exist
  in a ROCm-only build; WP5 has to register them for `USE_ROCM` too.
- Other QM scripts still pass `-gpu cuda` literally: `qm_dh/check_qm_dh.py`, `qm_fg/check_qm_fg.py`, `qm_mp2/check_mp2.py`,
  `qm_mp2/check_mp2_gradient.py`, `qm_ri/check_qm_ri.py`, `qm_mgga/check_qm_mgga.py`, `qm_uhf/check_qm_uhf.py`
  (WP5 to WP8). `test_qm_gpu_wgrad` (C++) has no backend option.
- The skip rule of `check_qm_gpu_dft.py --mode fallback` has no device marker: with `--gpu rocm` any missing entry point
  reported in that run skips it.

## WP1: ERI tensor and J/K (stored, uploaded)

**State: machine-tested** (Nov 16, 2026). AI-generated; no human review.

### What exists

- `qm_methods/rocm/qm_hip_jk.hip` + `qm_hip_jk.hiph`: mirror of `cuda/qm_gpu_jk.cu` + `qm_gpu_jk_cuda.h` (class
  `qmhip::QmGpuJkHip`: `build`, `buildDevice`, `buildSpin`, `downloadERI`, `deviceERI`), entry `curcuma_rocm_create_qm_jk_spin`.
- `qm_methods/rocm/qm_hip_eri.hip` + `qm_hip_eri_kernels.hiph`: mirror of `cuda/qm_gpu_eri.cu` + `qm_gpu_eri_kernels.cuh`
  (block and thread-per-quartet kernels, both DIRECT instances in the header), entry `curcuma_rocm_create_qm_eri_jk_spin`.
- Kernel bodies, launch shapes, reduction order, class/stream assignment and the memory check are the CUDA ones. Changed:
  hip* runtime names; `hipFuncGetAttributes` takes `reinterpret_cast<const void*>(&kernel)`; device name via
  `qmhip::deviceName`; `countQuartet` (Q-G3 only) uses the 64-bit `__activemask()` with `__lane_id()`, `__ffsll`,
  `__popcll`. `__launch_bounds__(64)`, `__syncthreads`, FP64 `atomicAdd` compile unchanged; no `__shfl_*`/`__syncwarp`
  in these files.
- Namespace `qmhip` instead of `qmgpu` (DevTables, QSrc, the J/K class): both plugins are opened `RTLD_GLOBAL`
  (`gpu_plugin.cpp`), so named-namespace symbols must not share mangled names with `libcurcuma_cuda.so`.
- No addition to `qm_hip_common.hiph` was needed.
- `CMakeLists.txt`: the two `.hip` appended to `QM_HIP_SOURCES`; the two `.hiph` and `../qm_gpu_backend.h` (included by
  both TUs) appended to `QM_HIP_HEADERS`. No test script needed a change (WP0 already takes `--gpu`).

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8 curcuma_rocm
nm -D --defined-only libcurcuma_rocm.so | grep curcuma_rocm_create_qm
CURCUMA_QM_GPU_BACKEND=rocm ctest -R "qm_gpu_(jk|eri)" --output-on-failure -V
# E_elec at 10 decimals (the scripts parse the total energy at 8 decimals only), fallback lines, wall time:
# for g in none rocm: ./curcuma -sp <xyz> -method hf -qm.basis def2-SVP -gpu $g -qm.threads 2 -verbosity 2 -no_bmt
#   then compare the "E_elec:" line and grep -ci fallback
```

### Measured

`ctest` time is the whole script (CPU run + ROCm run + for `eri_*` the CPU tensor check), `-j1`, warm GPU.

| Test | Result | n | max abs ERI deviation | E deviation | ctest ms |
|---|---|---|---|---|---|
| qm_gpu_jk_H2O | passed | 24 | | < 1e-10 (E_elec) | 540 |
| qm_gpu_eri_H2O | passed | 24 | 8.9e-16 | 0 (8 dec.) | 180 |
| qm_gpu_jk_formaldehyde | passed | 38 | | < 1e-10 (E_elec) | 210 |
| qm_gpu_eri_formaldehyde | passed | 38 | 6.2e-15 | 0 (8 dec.) | 240 |
| qm_gpu_jk_benzene | passed | 114 | | < 1e-10 (E_elec) | 1960 |
| qm_gpu_eri_benzene | passed | 114 | 6.2e-15 | 0 (8 dec.) | 2940 |
| qm_gpu_jk_upload_H2O | passed | 24 | | < 1e-10 (E_elec) | 140 |
| qm_gpu_eri_H2O_cartesian | passed | 25 | 8.9e-16 | < 1e-10 (E_elec) | 180 |
| qm_gpu_eri_formaldehyde_noscreen | passed | 38 | 6.2e-15 | < 1e-10 (E_elec) | 230 |
| qm_gpu_eri_H2O_hf3c | passed | 7 | 8.9e-15 | 0 (8 dec.) | 160 |

- 10/10 passed, 0 skipped. No ERI element above 1e-12 in any case (largest |ERI| 4.8).
- Direct runs (HF/def2-SVP, `-qm.threads 2`): E_elec identical at the printed 10 decimals for H2O, formaldehyde, benzene,
  H2O with `-qm.gpu_eri false` (Q-G1 upload), cartesian H2O, unscreened formaldehyde, and H2O+ UHF (`-charge 1 -spin 1`,
  `buildSpin`) both on the Q-G2 and the Q-G1 path. No fallback line in the closed-shell runs; the UHF runs report one
  `qm_uhf_scf` fallback (host UHF loop by design, `-qm.gpu_scf off`), J/K ran on rocm.
- Wall time per `-sp` run, CPU / ROCm (ms): H2O 22 / 84-489 (489 is the first run after the build: code object load),
  formaldehyde 36 / 144, benzene 1157 / 758.
- Benzene (n = 114, 1.35 GB tensor) is the largest test molecule; it fits the 16 GB card, no size limit was hit.
- `-Wall -Wextra` on the two TUs: `qm_hip_eri.hip` 0 warnings; `qm_hip_jk.hip` 4 `-Wsign-compare` (`threadIdx.x < o`,
  the CUDA expression kept unchanged).
- Full labels `qm_gpu|qm_gpu_dft|qm_gpu_ecp` with `CURCUMA_QM_GPU_BACKEND=rocm`: 118 tests, 10 passed, 105 skipped, 0 failed,
  3 not run (`test_qm_gpu_wgrad` not built, as in WP0).

### Open

- f/g shells: done in WP2 (the L > 2 refusal of this package was removed there).
- The scripts compare the total energy at 8 printed decimals, so `ctest` alone resolves 1e-8, not the 1e-9 tolerance;
  the 1e-10 statement above comes from the E_elec lines of the direct runs (same on CUDA, script unchanged).
- The Q-G3 (`DIRECT = true`) instances of the header and `buildDevice` are compiled but not run (WP2, WP3).

## WP2: integral-direct J/K, FP32 variant, f/g shells

**State: machine-tested** (Nov 17, 2026). AI-generated; no human review.

### What exists

- `qm_methods/rocm/qm_hip_direct.hip`: mirror of `cuda/qm_gpu_direct.cu` (class `QmGpuDirectJkHip`: `build`, `buildSpin`,
  `buildDevice`, `setFP32`, `setScreening`), entry `curcuma_rocm_create_qm_direct_jk_spin` (signature of the CUDA entry).
- `qm_hip_direct_md.hip` + `.hiph` + `qm_hip_direct_md_impl.hiph` (thread-per-quartet md kernels, FP64 instances),
  `qm_hip_direct_fp32.hip` (FP32 instances, Q-G5), `qm_hip_eri_generic.hip` + `.hiph` (generic f/g kernel, stage 6b).
- Kernel code, launch shapes, class/stream assignment and screening are the CUDA ones; changed are the hip* names,
  namespace `qmhip`, `qmhip::deviceName`, and the FP32:FP64 rate (below). `__syncwarp()` (generic kernel, groups of 32)
  is the HIP wavefront barrier; a 32-thread group is one wavefront only on wave32 (the plugin accepts RDNA only).
  `__ldg`, `__expf`, `__double_as_longlong`, FP64 `atomicAdd`/`atomicMax` compile unchanged; no `__shfl_*` or
  `__activemask` in these files (`countQuartet` of the WP1 header is used). Shared memory: at most 42.5 KB dynamic
  (Hermite kernel, (dd|dd)), generic kernel at most ~16 KB dynamic plus 3.9 KB static, under the 64 KB LDS.
- WP1 files changed for f/g: `qm_hip_eri.hip` no longer refuses L > 2; it uploads the tables with `maxL = 4` and runs
  the f/g classes through `qmhip::genInit`/`genLaunch` on stream 0, as `cuda/qm_gpu_eri.cu`.
- `qmhip::fp32ToFp64Ratio` (`qm_hip_common.hiph`): 28 for gfx1200 (measured, main session restricted it from gfx11/gfx12), else 0.
  With 28 >= 16, `-qm.gpu_eri_precision auto` takes the FP32 phase on gfx1200 for at least 150 basis functions, as on
  a GeForce card.
- `test_cases/qm_fg/check_qm_fg.py`: option `--gpu-backend cuda|rocm` (default cuda or `$CURCUMA_QM_GPU_BACKEND`;
  `--gpu` was already a switch of the script); plugin/device check per backend; for a backend other than cuda a counted
  fallback whose entry point the plugin does not export exits 77. `qm_fg/CMakeLists.txt` unchanged.
- `CMakeLists.txt`: four `.hip` and three `.hiph` appended to `QM_HIP_SOURCES`/`QM_HIP_HEADERS`.

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8 curcuma_rocm && make -j4 dump_qm_energy   # dump_qm_energy: the CPU qm_fg tests need it
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_gpu_direct|qm_fg" --output-on-failure
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_gpu_(jk|eri)" --output-on-failure
# f/g by hand: tensor vs CPU and direct J/K vs CPU DirectJK
python3 ../qm_rocm/test_cases/qm_gpu/check_qm_gpu_eri.py --curcuma ./curcuma --xyz ../qm_rocm/test_cases/qm_1e/H2O.xyz --basis def2-QZVP --gpu rocm
python3 ../qm_rocm/test_cases/qm_gpu/check_qm_gpu_direct.py --curcuma ./curcuma --xyz ../qm_rocm/test_cases/qm_1e/H2O.xyz --basis def2-QZVP --gpu rocm "--extra=-qm.gpu_direct on"
# E_elec: ./curcuma -sp <xyz> -method hf -qm.basis <basis> -qm.threads 2 -verbosity 2 -no_bmt -gpu none
#         and -gpu rocm -qm.gpu_direct on -qm.gpu_eri_precision fp64|mixed
```

### Measured

| Check | Result |
|---|---|
| `make -j8 curcuma_rocm` | exit 0; no warning from a QM HIP file (the 109 warnings of the log come from host TUs) |
| `ctest -R "qm_gpu_direct\|qm_fg"`, rocm, `-j1` | 51/51 passed, 0 skipped (7 direct, 44 qm_fg), 44.6 s |
| `ctest -R "qm_gpu_(jk\|eri)"`, rocm | 10/10 passed, max ERI deviation 6.2e-15 |
| direct tests: device J/K vs CPU DirectJK, first build | max 1.1e-14 (dJ), 3.6e-15 (dK); quartet counts equal in 7/7 |
| f/g stored tensor vs CPU (H2O def2-TZVP n = 43, def2-QZVP n = 117) | 6.2e-15, 1.7e-14; 0 elements above 1e-12 |
| f/g direct J/K vs CPU DirectJK (same two) | dJ 5.3e-15 / 1.1e-14, dK 1.8e-15 / 5.3e-15, quartet counts equal |
| `qm_fg_gpu_*` (curcuma `-sp`, 8 decimals) | diff 0 for both; b3lyp reports one `qm_xc` fallback (XC is WP5), hf none |

E_elec at 10 decimals, HF, `-qm.threads 2`, wall time of the whole `-sp` run (ms), warm GPU; "fp64" and "mixed" are
`-gpu rocm -qm.gpu_direct on -qm.gpu_eri_precision fp64|mixed`. The deviation from the CPU run is 0 at the printed 10
decimals in all 12 device runs.

| Case (basis, n) | E_elec | CPU | fp64 | mixed | notes |
|---|---|---|---|---|---|
| H2O distorted (SVP, 24) | -85.5898010135 | 26 | 543 | 152 | 543: first run after the build (code object load); mixed: 7 FP32 builds |
| formaldehyde (SVP, 38) | -144.3315758981 | 40 | 212 | 197 | mixed: 8 FP32 builds |
| benzene (SVP, 114) | -434.5559678466 | 914 | 491 | 425 | J/K kernels 296 ms fp64, 222 ms mixed |
| H2O+ UHF (SVP, 24) | -85.1863718133 | 25 | 161 | 156 | `buildSpin` on rocm; `qm_uhf_scf` fallback (host UHF loop by design, as WP1); no FP32 phase in UHF |
| H2O (TZVP, f, 43) | -85.7002471951 | 66 | 402 | 417 | generic f/g kernel (13 MB) |
| H2O (QZVP, f+g, 117) | -85.7083840925 | 1251 | 2822 | 2982 | generic kernel (43 MB); J/K kernels 2348 / 2497 ms |

With f/g shells the mixed mode is not faster: the f/g classes run in FP64 in both modes (no FP32 generic instance, as on
CUDA).

FP32:FP64 throughput (scratch micro-benchmark, not in the repository): FMA loop `x = fma(x, a, b)` on 8 and 16
independent chains per thread, 4096 blocks x 256 threads, 4096 (FP32) / 512 (FP64) iterations, best of 5 launches,
5 process runs. Warm (runs 3-5): FP32 11.3 TFLOP/s, FP64 0.397 TFLOP/s, ratio 28.6; runs 1-2: 19.6 and 25.2 (FP32
lower while the clock ramps, FP64 0.33-0.40). The FP32 code had no dual-issue (VOPD) instruction (24 `v_fma(c)_f32`,
0 `v_dual_*` in the ISA), so kernels that dual-issue can reach up to twice the FP32 rate. Constant set to 28.

Register use (`-Rpass-analysis=kernel-resource-usage`, gfx1200, -O2), kernels with VGPR spills / largest spill (VGPRs)
/ largest scratch (bytes per lane):

| TU | kernels | with VGPR spill | max spill | max scratch |
|---|---|---|---|---|
| `qm_hip_direct.hip` (incl. the DIRECT instances of the WP1 header) | 69 | 16 | 120 (`eriThreadKernel<2,1,0,0>`) | 476 |
| `qm_hip_direct_md.hip` (FP64 md) | 46 | 17 | 8479 (`eriMdKernel<double,2,2,2,2>`) | 1360 |
| `qm_hip_direct_fp32.hip` (FP32 md) | 46 | 4 | 275 (`eriMdKernel<float,2,2,2,2>`) | 204 |
| `qm_hip_eri_generic.hip` | 5 | 0 (SGPR spills 9-30 in 4 instances) | 0 | 0 |
| `qm_hip_eri.hip` (WP1, for comparison) | 63 | 17 | 110 | 436 |

Every kernel ran correctly; nothing was tuned. The (dd|dd) md kernel spills most; its time share is not measured.

### Open

- FP32 ratio for gfx11 is an assumption (no RDNA3 card here).
- The FP32 phase is not used by UHF (`buildSpin` refuses FP32, as on CUDA).
- `qm_gpu_fg_*` (label `qm_gpu_fg`, dump_qm_energy on the device incl. gradients, MP2, RI) was not run: those need
  WP4/WP6/WP7 entry points; with `--gpu-backend rocm` they skip on a missing entry, which is untested.
- `CURCUMA_QM_GPU_FP32_CHECK=1` and `CURCUMA_QM_GPU_DIRECT_PROFILE=1` diagnostics are compiled, not run.
- The `-gpu cuda` literal in the comment of `test_cases/qm_fg/CMakeLists.txt` is unchanged (file not in this package).

## WP3: device-resident SCF loop (RHF, Kohn-Sham seam)

**State: machine-tested** (Nov 17, 2026). AI-generated; no human review.

### What exists

- `qm_methods/rocm/qm_hip_scf.hip`: mirror of `cuda/qm_gpu_scf.cu` (class `QmGpuScfHip`, anonymous namespace), entry
  `curcuma_rocm_create_qm_scf_ks` (signature of the CUDA entry). Kernels, launch shapes, two-stage reductions and the
  order of the library calls are the CUDA ones. The J/K builder arrives through `qmint::QMGpuJK::buildDevice` (the WP1/WP2
  objects, chosen by `QMEngine::gpuScfJK`), so no WP1/WP2 file was changed.
- Changed against CUDA: one `rocblas_handle` for BLAS and rocSOLVER; `rocsolver_dsyevd` with the extra device array `E`
  (n doubles) and its `rocblas_int` info word (read with the reduction results, as on CUDA); workspace: one size query
  over every gemm/syrk/syevd call of the class, one user-owned buffer handed to the handle (a user workspace serves all
  calls of the handle, so measuring syevd alone would not be enough); the handle is destroyed before the buffers.
- FMA: clang's `__dadd_rn`/`__dsub_rn`/`__dmul_rn` are plain `+ - *` (`__clang_hip_math.h` without
  `OCML_BASIC_ROUNDED_OPERATIONS`) and hipcc contracts by default: the verbatim copy had 5 `v_fma_f64` in the gfx1200 ISA
  (Fock, combine, damping kernels). A pragma or macro in the file does not reach the header (implicitly included before
  line 1). The file defines `dadd_rn`/`dsub_rn`/`dmul_rn` under `#pragma clang fp contract(off)` and calls those: 0 `v_fma_f64`.
- `qm_hip_common.hiph`: `startWorkspaceQuery`, `stopWorkspaceQuery`, `queryOk`, `setWorkspace` (documented there). The WP0
  wrappers `gemm` (N/T), `syrk` (lower, N) and `syevd` (vectors, lower) ran here for the first time on the device.
- `test_cases/qm_uhf/check_qm_uhf.py`: `--gpu-backend cuda|rocm` (default cuda or `$CURCUMA_QM_GPU_BACKEND`), plugin and
  device check per backend, skip (77) for a counted fallback whose entry point the plugin lacks (as `check_qm_fg.py`).
- `CMakeLists.txt`: `qm_hip_scf.hip`, `../qm_gpu_scf_backend.h`, `../qm_gpu_xc_backend.h` appended.
- Open shell: CUDA has no resident UHF loop either (`QMGpuSCF` is closed-shell; `qm_uscf.cpp` counts `qm_uhf_scf`).
  Kohn-Sham: the device loop needs a device XC object (`ensureGpuXC`, WP5); until then KS runs in the host loop with
  device J/K (`qm_xc`, `qm_xc_spin` counted). `fockKSKernel` and `setKohnSham` are compiled, not run.

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8 curcuma_rocm
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_gpu_scf|qm_uhf" --output-on-failure
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -L qm_gpu_uhf --output-on-failure
# E_elec: ./curcuma -sp <xyz> -method hf -qm.basis def2-SVP -qm.threads 2 -verbosity 2 -no_bmt -gpu none
#         and -gpu rocm -qm.gpu_scf on [-qm.gpu_direct on -qm.gpu_eri_precision fp64|mixed]
# all bits: CURCUMA_PLUGIN_DIR=. test_cases/qm_basis_embed/dump_qm_energy <xyz> hf --qm basis def2-SVP --threads 2
#           --gpu rocm --qm gpu_scf on [--qm gpu_direct on --qm gpu_eri_precision fp64|mixed]   ("energy %.17g")
```

### Measured

| Check | Result |
|---|---|
| `make -j8 curcuma_rocm` | exit 0, no warning from a QM HIP file; `-Wall -Wextra` on `qm_hip_scf.hip`: 3 `-Wsign-compare` (`threadIdx.x < o`, CUDA expression kept) |
| `ctest -R "qm_gpu_scf\|qm_uhf"`, rocm, `-j1` | 47/47 passed, 0 skipped (9 `qm_gpu_scf_*`, 38 `qm_uhf_*` CPU tests) |
| `qm_gpu_scf_*`: E_elec device loop vs host loop and CPU (10 dec.) | diff 0 in 9/9; iterations device = host in 9/9 (`benzene_fp32` 10/10, CPU 9) |
| `ctest -L qm_gpu_uhf`, rocm | 21: 2 passed (`uhf_o2_svp`, `ref_uhf_k_svp`), 19 skipped (no grad1e/grad2e_uhf/xc_spin/ri entry: WP4-WP6) |
| `ctest -R "qm_gpu_(jk\|eri\|direct)\|qm_fg"`, rocm | 61/61 passed |
| Register use (`-Rpass-analysis=kernel-resource-usage`) | 13 kernels, 0 VGPR/SGPR spills, scratch 0 |

E_elec at 10 decimals, `-qm.threads 2`; ROCm runs with `-qm.gpu_scf on`; "stored", "fp64", "mixed" = stored device tensor,
`-qm.gpu_direct on -qm.gpu_eri_precision fp64|mixed`. Deviation from the CPU run: 0 at the printed 10 decimals in every
device run below. Wall time of the whole `-sp` run (ms), warm GPU.

| Case (n) | E_elec | CPU | stored | fp64 | mixed | loop |
|---|---|---|---|---|---|---|
| H2O distorted (24) | -85.5898010135 | 25 | 242 (617 first run) | 281 | 261 | device, 9 it. (mixed 10) |
| formaldehyde (38) | -144.3315758981 | 39 | 254 | 302 | 296 | device, 11 it. (mixed 12) |
| benzene (114) | -434.5559678466 | 912 | 635 | 604 | 546 | device, 9 it. (mixed 10) |
| H2O+ UHF (24) | -85.1863718133 | 24 | 113 | 157 | 154 | host (`qm_uhf_scf`), J/K on rocm |
| H2O b3lyp (24) | -85.9459279700 | 100 | 194 | 226 | 215 | host (`qm_xc`, `qm_xc_spin`) |
| benzene b3lyp (114) | -435.9493629108 | 2817 | 2440 | 2427 | 2794 | host (`qm_xc`, `qm_xc_spin`) |

- Device loop of benzene (8 resident iterations): Fock 39 ms (stored) / 292 ms (fp64) / 183 ms (mixed, 10 it.), eigensolve
  (X^T F X + syevd) 23-30 ms, DIIS 2.3 ms; state setup 100-136 ms per run (rocBLAS/rocSOLVER warm-up). CPU loop of
  benzene: 424 ms, eigensolve 25.6 ms (9 it.).
- Total energy at 17 digits (`dump_qm_energy`, 3 runs each), largest |E_rocm - E_cpu|: stored 6.8e-13 Eh, fp64 2.2e-12,
  mixed 2.5e-12 (benzene). Repeatability: stored bit-identical 3/3 on all three molecules; fp64 bit-identical on H2O and
  benzene, formaldehyde spread 6e-14; mixed spread up to 5.7e-13 (benzene), all from the FP64 atomics of the direct J/K
  builder (WP2), not from this loop.

### Open

- Kohn-Sham in the device loop (`fockKSKernel`, `setKohnSham`, Tr(P V_xc) term) runs only after WP5.
- The workspace size the query returned is not logged; `rocblas_set_workspace` with too small a buffer would make the
  first gemm/syevd fail (counted fallback `qm_scf`), which did not happen in any run.
- `-qm.gpu_scf auto` keeps the host loop below 200 basis functions (`gpu_scf_min_nbf`, set for CUDA); not re-measured
  for the RX 9060 XT (tuning is out of scope).

## WP4: gradients (two-electron RHF/UHF, one-electron)

**State: machine-tested** (Nov 17, 2026). AI-generated; no human review.

### What exists

- `qm_methods/rocm/qm_hip_grad.hip`: mirror of `cuda/qm_gpu_grad.cu` (class `QmGpuGrad2eHip`: `compute`, `computeUHF`; warp
  and block kernels, both SFB instances), entry `curcuma_rocm_create_qm_grad2e_uhf` (signature of the CUDA entry).
- `qm_methods/rocm/qm_hip_grad1e.hip`: mirror of `cuda/qm_gpu_grad1e.cu` (class `QmGpuGrad1eHip`, MAXL 5 and 9),
  entry `curcuma_rocm_create_qm_grad1e`.
- Kernels, launch shapes, class order, streams, screening and the 46 KB shared budget are the CUDA ones. Changed: hip*
  names, `qmhip::pairClassBase`, `qmhip::deviceName`/`computeUnits`/`memInfo`; the warp reduction uses
  `__shfl_down(v, off)` instead of `__shfl_down_sync(0xffffffff, v, off)` (HIP's `_sync` forms take a 64-bit mask; all
  32 lanes are active there, the quartet test is uniform per warp/block). `__syncwarp` and the 32-thread "warp" are one
  wavefront on wave32 only (RDNA, as WP2).
- FMA: neither CUDA file uses `__d*_rn`/`__fma_rn`, so the WP3 rule does not apply; default contraction as on nvcc.
- No change to WP1-WP3 files or `qm_hip_common.hiph`. `CMakeLists.txt`: the two `.hip` and `../qm_gpu_grad_backend.h`,
  `../qm_gpu_grad1e_backend.h` appended. Test scripts: `check_qm_gpu_grad.py` takes `--gpu` since WP0; `qm_grad/`,
  `qm_dft_grad/`, `qm_dh_grad/`, `qm_hessian/` contain no `-gpu cuda` literal (only `-gpu none`), nothing changed.

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8 curcuma_rocm
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_gpu_grad" --output-on-failure -V
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -L "qm_gpu_uhf|^qm_gpu_fg$" --output-on-failure
# total gradient by hand, CPU vs ROCm (stored; direct adds -qm.gpu_direct on; UHF adds -charge 1 -spin 1):
# ./curcuma -sp <xyz> -method hf -qm.basis def2-SVP -qm.scf_threshold 1e-10 -qm.threads 4 -verbosity 2 -no_bmt
#   -gpu none|rocm -dump_gradient g.txt
```

### Measured

| Check | Result |
|---|---|
| `make -j8 curcuma_rocm` | exit 0; `-Wall -Wextra` on both TUs: only `unused function threadKernelUsable` (WP1 header) |
| `ctest -R qm_gpu_grad`, rocm, `-j1` | 15/15 passed, 0 skipped, no fallback, 29.3 s |
| 2e device vs CPU 2e (same P), 9 tests | max 6.2e-12 Eh/Bohr (benzene), H2O/formaldehyde <= 1.4e-14 |
| 1e device vs CPU 1e (same P, W), 15 tests | max 5.0e-13 Eh/Bohr (benzene) |
| translational invariance, device sums | max 1.0e-13 (2e), 1.8e-14 (1e) |
| FD of the device run (H2O, h = 1e-4 Angstrom) | 2.0e-8 Eh/Angstrom (tolerance of the script unchanged) |
| `ctest -L qm_gpu_uhf`, rocm | 21: 10 passed (UHF gradients incl. direct, FD, f shells), 11 skipped (xc_spin WP5, RI WP6) |
| `ctest -L ^qm_gpu_fg$`, rocm | 19: 8 passed (HF gradients TZVP/QZVPP/TZVPD, direct, cartesian, FD), 11 skipped (XC, RI, MP2, ECP) |
| regression `-R "qm_gpu_(jk\|eri\|direct\|scf)\|qm_fg\|qm_uhf"` | 108/108 passed, 61 s |
| register use (`-Rpass-analysis=kernel-resource-usage`) | 8 kernels, 0 VGPR spills; warp kernel 174 VGPR, SGPR spill 89, scratch 656 B/lane (thread-local R^0 of the primitive mode); block kernel 121 VGPR, SGPR spill 171, scratch 656; grad1e 138-139 VGPR, SGPR spill 36-40, scratch 896 (MAXL 5) / 2496 (MAXL 9); static LDS 288 B (block kernel), dynamic at most 46 KB |

Total gradient (`-dump_gradient`, def2-SVP HF, `-qm.threads 4`), largest |g_rocm - g_cpu| per component in Eh/Bohr,
E_elec equal at the printed 10 decimals in all 8 device runs, no fallback except `qm_uhf_scf` (host UHF loop by design):

| Case | stored | direct | 2e grad ms rocm (kernels) / CPU | 1e ms rocm / CPU | `-sp` wall ms CPU / stored / direct |
|---|---|---|---|---|---|
| H2O | 4.1e-14 | 2.5e-13 | 31 (25) / 2.8 | 3.8 / 2.1 | 33 / 528 (first run) / 240 |
| formaldehyde | 3.0e-13 | 5.3e-12 | 55 (48) / 12.4 | 4.4 / 7.1 | 60 / 246 / 350 |
| benzene | 6.2e-12 | 6.6e-12 | 889 (882) / 611 | 4.2 / 133 | 1595 / 1475 / 1755 |
| H2O+ UHF | 4.0e-14 | 4.0e-14 | 23 (16) / 2.8 | 3.7 / 2.2 | 29 / 144 / 220 |

- `-opt` H2O distorted (`-opt.convergence_preset tight`): 9 steps on CPU and ROCm, final geometry identical in the written
  digits, E_elec -85.2739571874 for both; 13/13 gradients of the ROCm run on the device; 140 ms CPU, 1256 ms ROCm.
- Repeatability (3 identical ROCm runs): no case bit-identical in the gradient. Stored path: energy bit-identical, gradient
  spread 2.2e-15 (H2O+), 5.3e-15 (formaldehyde), 7.1e-15 (benzene) Eh/Bohr, from the FP64 atomics of both gradient
  kernels (as on CUDA). Direct path: energy spread 8.6e-14 (formaldehyde), 5.1e-13 Eh (benzene) (direct J/K atomics, WP2), gradient 8.9e-15 (H2O+),
  8.3e-14 (benzene), 2.5e-12 (formaldehyde).
- The 2e gradient of benzene is slower on this card than the CPU with 4 threads (882 ms kernels vs 611 ms); not tuned.

### Open

- `CURCUMA_QM_GPU_GRAD_PROFILE=1` (per-class times) is compiled, its output was not seen at `-verbosity 2`.
- Kohn-Sham gradients (XC part, WP5), RI gradients (WP6), MP2 gradient (WP7), ECP gradient (WP8) skip on ROCm.

## WP5: Kohn-Sham XC (LDA/GGA/meta-GGA, open shell, gradient, double-hybrid parts)

**State: machine-tested** (Nov 17, 2026). AI-generated; no human review.

### What exists

- `qm_methods/rocm/qm_hip_xc.hip`: mirror of `cuda/qm_gpu_xc.cu` (class `QmGpuXCHip`, anonymous namespace as the CUDA file:
  `vxc`, `vxcDevice`, `gradient`, `weightGradient`, `fxc`, `responseGradient`, `vxcSpin`, `gradientSpin`; AO screening
  groups), entry `curcuma_rocm_create_qm_xc_spin` (signature of the CUDA entry). Kernels, launch shapes, block sizes,
  reduction order and library call order are the CUDA ones. Changed: hip* names, cuBLAS Dgemm / DgemmStridedBatched ->
  `qmhip::gemm` / `qmhip::gemmStridedBatched` (one rocBLAS handle on the null stream, atomics off by `createBlas`),
  `qmhip::deviceName`, `qmhip::computeUnits` (16 here: the weight derivative launches 64 virtual blocks), `(void)` on
  ignored `hipError_t` returns (HIP declares them nodiscard).
- No `__shfl_*`, `__ballot`, `__activemask`, `__syncwarp`, FP atomics, cub/thrust or `__d*_rn` in the CUDA file: no
  wave-size dependence, default FMA contraction as on nvcc (WP3 rule not needed). Shared memory at most 8 KB static.
- `../qm_xc_kernels.h`, `../qm_xc_spin_kernels.h`, `../qm_xc_fxc_kernels.h` compile unchanged with hipcc (0 warnings and
  0 errors from them with `-Wall -Wextra`); not edited. No addition to `qm_hip_common.hiph`, no change to `qm_hip_scf.hip`:
  the resident KS branch (`setKohnSham`, `fockKSKernel`, Tr(P V_xc) term) ran unchanged (`device-resident loop`,
  `Fock incl. N device V_xc builds (rocm:...)` in every closed-shell KS run below).
- `CMakeLists.txt`: `qm_hip_xc.hip` appended to `QM_HIP_SOURCES`, the three `../qm_xc*_kernels.h` to `QM_HIP_HEADERS`.
- `test_cases/qm_gpu_dft/CMakeLists.txt`: meta-GGA and double-hybrid blocks `if(USE_CUDA OR USE_ROCM)` (lists and
  tolerances unchanged; 77 tests in the label now). `qm_mgga/check_qm_mgga.py`, `qm_dh/check_qm_dh.py`: `--gpu cuda|rocm`
  (default cuda or `$CURCUMA_QM_GPU_BACKEND`), for a backend other than cuda a run reporting `no entry point` exits 77;
  their CMakeLists had no USE_CUDA condition (only the comments changed).
- Plugin exports no `qmxc`/`qmgrid` symbol (`nm -D`), so the inline host/device functions cannot shadow the core's.

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
cmake . && make -j8 curcuma_rocm curcuma
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -L qm_gpu_dft --output-on-failure        # 307 s
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_mgga_gpu|qm_dh_gpu" --output-on-failure
# E_elec: ./curcuma -sp <xyz> -method lda|pbe|b3lyp|tpss|b2plyp -qm.basis def2-SVP -qm.threads 4 -verbosity 2 -no_bmt
#         -qm.scf_threshold 1e-10 -gpu none, and -gpu rocm -qm.gpu_scf on [-dump_gradient g.txt] [-charge 1 -spin 1]
```

### Measured

| Check | Result |
|---|---|
| `make -j8 curcuma_rocm` | exit 0; hipcc `-Wall -Wextra` on `qm_hip_xc.hip`: only `-Wsign-compare` (`threadIdx.x < o`, CUDA expression kept) |
| `ctest -L qm_gpu_dft`, rocm, `-j1` | 77: 56 passed, 16 failed, 5 skipped (all 21 from WP6/WP7 entries, below) |
| 56 passed, worst (same density) | V_xc rel 1.6e-14, E_xc rel 3.4e-15; XC gradient basis 1.7e-14, points 7.3e-14, weights 2.7e-15, 2e 1.4e-11 Eh/Bohr; total gradient run vs run 1.5e-11 Eh/Bohr; SCF E_elec diff 0 (8 dec. of the script), `-opt` 4/4 diff 0; fallback mode 2/2 counted `qm_xc` with CPU energy |
| 16 failed | counted fallbacks `qm_ri` (2, RI-J/RI-JK), `qm_ri_mp2` (8), `qm_ri_grad` + `qm_ri_mp2` (5), `qm_mp2` + `qm_mp2_grad` (1): entries of WP6/WP7 |
| same 16 by hand with these fallbacks allowed (and without `-gpu_strict`) | 11 pass: RI-J/RI-JK E_elec diff 0; DH V_xc rel <= 1.9e-15; DH devloop E_elec diff 0, totals <= 1.0e-12 Eh; DH `-opt` diff 0. 5 DH gradients still fail: the script requires the device RI 3-index part (4 cases, WP6) or the canonical PT2 2e part (`qm_mp2_grad`, 1 case, WP7) |
| DH gradient parts of WP5 by hand (H2O dsd-pbep86-d3bj, benzene dsd-pbeb95-d3bj) | F_xc rel <= 8.6e-16; XC response gradient <= 3.3e-17; KS XC gradient <= 1.5e-14; 2e (KS + PT2 passes) <= 8.1e-12 Eh/Bohr |
| 5 skipped | `wgrad_*` (3, executable hardcodes `cuda`), `scf_benzene_tpss_rijk` (no `create_qm_ri_packed`), `fallback_dh_h2o_b2plyp_grad_strict` (no `qm_rimp2_energy`) |
| `test_qm_gpu_wgrad` with "rocm" (scratch copy of the .cpp, not in the repo) | caffeine sg0 rel 5.2e-15 (CPU 72 ms, rocm 147 ms); peo201 (1410 atoms) becke 5.3e-15 (CPU 10.0 s 8 thr, rocm 29.3 s), stratmann 7.3e-16 (9.6 s / 32.2 s); 1 wave, 2.0 GB scratch |
| `qm_mgga_gpu_H2O_{tpss,scan}`, `qm_dh_gpu_H2O` | 2 passed (diff 0, strict exit 0); dh skipped (no `qm_rimp2_energy`) |
| regression `-R "qm_gpu_(jk\|eri\|direct\|scf\|grad)\|qm_fg\|qm_uhf"` | 123/123 passed, 90 s |
| register use (`-Rpass-analysis=kernel-resource-usage`) | 21 kernels; VGPR spills in 3: `densitySpinKernel` 152 (scratch 516 B/lane), `densityXCMetaKernel` 68 (296), `densityPairKernel` 24 (100); `aoKernel` 0 spills, scratch 1984 B/lane (private e/ae/aae/cart arrays); LDS at most 8 KB |

E_elec at 10 decimals, def2-SVP, sg1, `-qm.threads 4`, `-qm.scf_threshold 1e-10`; ROCm `-qm.gpu_scf on`. CPU and ROCm
equal at the 10 printed decimals in all 16 cases; wall time of the whole `-sp` process (ms) CPU / ROCm, warm GPU (the first
run after the build loads the code object: H2O lda 743 ms):

| Case | lda | pbe | b3lyp | tpss | b2plyp |
|---|---|---|---|---|---|
| H2O distorted (24) | -85.4191358424, 72 / 743 | -85.8955615878, 95 / 365 | -85.9459279700, 101 / 312 | -85.9836807302, 148 / 466 | -85.8514696711, 103 / 319 |
| formaldehyde (38) | -144.0590603807, 165 / 388 | -144.8408094074, 206 / 392 | -144.9128319013, 225 / 399 | -144.9896769321, 354 / 611 | -144.7555103915, 229 / 408 |
| benzene (114) | -433.9491471969, 2096 / 1125 | -435.7911773185, 2610 / 1149 | -435.9493629108, 2514 / 1148 | -436.1494572452, 5157 / 2118 | -435.5789739292, 2600 / 1245 |

- Loop: device-resident in all 15 closed-shell ROCm runs; b2plyp counts `qm_ri_mp2` (WP7), total E(b2plyp) equal at 12
  decimals except benzene 1e-12. UKS H2O+ b3lyp (`-charge 1 -spin 1`): E_elec -85.4886429986 both, V_xc via `vxcSpin` on
  rocm, only `qm_uhf_scf` counted (host UHF loop by design); 165 / 280 ms. No `qm_xc` fallback in any run.
- V_xc per build, benzene (15 builds): CPU 4 threads 86 ms (lda) to 290 ms (tpss), ROCm 27 ms (lda), 30 ms (b3lyp),
  94 ms (tpss).
- Total gradient (`-dump_gradient`, Eh/Angstrom), max |g_rocm - g_cpu| / spread of 3 ROCm runs: formaldehyde b3lyp
  5.3e-13 / 2.0e-14; benzene b3lyp 1.7e-11 / 5.0e-14; benzene tpss 4.6e-11 / 5.4e-14; H2O+ UKS b3lyp 2.1e-13 / 2.5e-15.
  Energies bit-identical in the 3 runs of each case (stored tensor); the gradient spread comes from the FP64 atomics of
  the WP4 gradient kernels. Wall ms CPU / ROCm (3 runs): formaldehyde 256 / 978, 556, 459; benzene b3lyp 3436 / 2162,
  2139, 2137; benzene tpss 6180 / 3800, 3053, 2977; H2O+ 178 / 312, 314, 311.

### Open

- RI-J/RI-JK with KS (WP6), the RI-MP2 sum and the double-hybrid PT2 gradient (WP6/WP7) fall back on ROCm; the
  qm_gpu_dft cases that need them fail (counted fallback) or skip. `check_qm_gpu_dft.py` fails on a counted fallback even
  when its entry is missing (only a missing device marker skips); the `qm_uhf`/`qm_fg` scripts skip there instead.
- `test_qm_gpu_wgrad.cpp` has `"cuda"` literal; the ROCm numbers above come from a scratch copy.
- The weight derivative at 1410 atoms is 3x slower on this card than the CPU with 8 threads (FP64 rate); not tuned.
- `qm_uscf.cpp` (CURCUMA_QM_SCF_TRACE diagnostic) classifies the 2e gradient as device by the substring "cuda"; not edited.

## WP6: RI fitting (packed 3-index tensor, metric solve, low-memory, RI gradient)

**State: machine-tested** (Nov 17, 2026). AI-generated; no human review.

### What exists

- `qm_methods/rocm/qm_hip_ri.hip` (entry `curcuma_rocm_create_qm_ri_packed`), `qm_hip_ri_fit.hip` (`curcuma_rocm_qm_ri_lower_solve`),
  `qm_hip_ri_lowmem.hip` (`curcuma_rocm_create_qm_ri_lowmem`, `curcuma_rocm_create_qm_ri_ysolver`), `qm_hip_ri_grad.hip`
  (`curcuma_rocm_qm_ri_grad`): mirrors of `cuda/qm_gpu_ri*.cu`, signatures of the CUDA entries, namespace `qmhip`
  (classes in an anonymous namespace inside it). Kernels, launch shapes, chunk sizes, streams/events and library call
  order are the CUDA ones. Changed: hip* names (`cudaMallocHost` -> `hipHostMalloc`, `cudaHostRegister` -> `hipHostRegister`),
  cuBLAS -> `qmhip::gemv/gemm/syrk/trsm` (D and S), handles from `qmhip::createBlas` (default math mode, atomics off), device
  names `rocm:<device> (rocBLAS ...)`, `hipFuncGetAttributes` with `reinterpret_cast<const void*>`, the two warp reductions
  of the gradient kernel `__shfl_down(v, off)` (as WP4). `__syncwarp` and the 32-thread warp need wave32 (RDNA, as WP2/WP4).
- No cuSOLVER call in these files (the Cholesky factor comes from the host), so no rocSOLVER wrapper was added;
  `qm_hip_common.hiph` unchanged. No `__d*_rn`: default contraction as on nvcc. rocBLAS workspace: the handle's default
  (on demand), no user workspace.
- `qm_hip_ri_fit.hip` keeps the `#pragma omp parallel for` of the host pack/unpack loops; the hipcc rule passes no
  `-fopenmp`, so they run serially in this TU (result unchanged).
- `test_cases/qm_ri/check_qm_ri.py`: `--gpu-backend cuda|rocm` (default cuda or `$CURCUMA_QM_GPU_BACKEND`; `--gpu` was taken),
  the `-gpu cuda` literals of `gpu`, `gpu_grad`, `storage --gpu` use it; exit 77 without plugin/device (also `hipSetDevice
  failed`) and, for a backend other than cuda, when the run reports `no entry point`. `qm_ri/CMakeLists.txt` has no
  `USE_CUDA` condition; one comment line added. `CMakeLists.txt`: four `.hip` and the three `../qm_gpu_ri*_backend.h` appended.

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8 curcuma_rocm curcuma
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_ri" --output-on-failure
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_gpu_ri" --output-on-failure -V      # device RI checks with numbers
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -L qm_gpu_dft -R "ri" --output-on-failure
# by hand: ./curcuma -sp <xyz> -no_bmt -method hf|b3lyp -qm.ri jk -qm.basis def2-SVP -qm.scf_threshold 1e-10 -qm.threads 4
#   -verbosity 2 -gpu none|rocm [-gradient -dump_gradient g.txt]; low memory: -qm.gpu_max_memory_mb 150 (caffeine, streams),
#   -qm.ri_mixed_precision true, -qm.ri_storage batched (y-solver), -qm.gpu_ri_fit on (metric solve)
```

### Measured

| Check | Result |
|---|---|
| `make -j8 curcuma_rocm` | exit 0; hipcc `-Wall -Wextra` on the four TUs: 0 warnings |
| `ctest -R qm_ri`, rocm, `-j1` | 62/62 passed, 0 skipped, 33 s |
| device checks (`qm_gpu_ri_*`, 8 of the 62) | dJ <= 8.5e-14, dK <= 1.8e-14 (first build vs CPU); 3-index gradient dev vs CPU <= 1.7e-13 Eh/Bohr, full gradient vs PySCF <= 2.6e-11; streamed, FP32 mixed, mixed+streamed, batched: dE = 0 vs the stored CPU run; no fallback |
| `ctest -L qm_gpu_dft -R ri`, rocm | 4 passed (`pbe_rij`, `b3lyp_rijk`, `tpss_rijk` incl. `-gpu_strict true`, `fallback_h2o_strict`), 1 skipped (`fallback_dh_h2o_b2plyp_grad_strict`: `qm_rimp2_energy`, WP7) |
| `ctest -L qm_gpu_dft`, rocm | 77: 59 passed, 14 failed, 4 skipped, 315 s. 14 failed: 11 counted `qm_ri_mp2` or `qm_mp2`+`qm_mp2_grad`, 3 DH devloop runs stop at `-gpu_strict` on the missing `curcuma_rocm_qm_rimp2_energy` (no total DH line); skipped: 3 `wgrad_*` (executable hardcodes cuda), 1 `qm_rimp2_energy`. All WP7. After WP5: 16 failed, 5 skipped |
| regression `-R "qm_gpu_(jk\|eri\|direct\|scf\|grad)\|qm_fg\|qm_uhf"` | 123/123 passed, 90 s |
| register use (`-Rpass-analysis=kernel-resource-usage`) | 10 kernels, 0 VGPR spills; `riGrad3cKernel<9,56,4>` 151 VGPR, SGPR spill 51, scratch 28 B/lane, LDS 44880 B; `<13,220,1>` 205 VGPR, SGPR spill 50, scratch 28, LDS 44448 B; the 8 RI/low-memory kernels <= 21 VGPR, no scratch, LDS <= 2 KB |

E_elec at 10 decimals, RI-JK, def2-SVP (def2-universal-JKFIT), `-qm.threads 4`; CPU and ROCm equal at the printed 10
decimals in all 6 cases; RI contractions on `rocm:0`, no fallback. Wall ms of the whole `-sp` run, CPU / ROCm, warm GPU:

| Case (n, naux) | HF | ms | B3LYP | ms |
|---|---|---|---|---|
| H2O distorted (24) | -85.5897475826 | 23 / 232 | -85.9459399502 | 97 / 298 |
| formaldehyde (38) | -144.3314739849 | 33 / 251 | -144.9128391423 | 223 / 369 |
| benzene (114, 558) | -434.5558514382 | 739 / 942 | -435.9494124089 | 2364 / 1422 |

- Gradient (`-gradient -dump_gradient`, RI-JK, 3 ROCm runs), max |g_rocm - g_cpu| / spread of the 3 runs, Eh/Bohr:
  formaldehyde HF 3.2e-13 / 2.8e-14, B3LYP 2.4e-13 / 1.1e-14; benzene HF 4.4e-13 / 2.1e-14, B3LYP 7.2e-13 / 1.2e-13. Total
  energy (17 digits): bit-identical in the 3 runs except benzene B3LYP (spread 4.0e-13 Eh); |E_rocm - E_cpu| <= 4e-13 Eh.
  Gradients never bit-identical (FP64 atomics of this kernel and of the WP4 kernels). Wall ms CPU / ROCm (3 runs):
  formaldehyde HF 50 / 682 (first after a build), 283, 289; benzene HF 1040 / 1155, 1155, 1152; benzene B3LYP 2868 / 1742, 1325, 1309.
- RI 3-index gradient, benzene HF: device 156 ms (kernel 128 ms, host prep 22 ms) vs CPU 146 ms with 4 threads; not tuned.
- Low-memory paths (benzene HF unless noted; E_elec equal to the CPU run at 10 decimals, no fallback): FP32 mixed tensor
  (resident, then exact FP64 builds with batched device exchange); batched storage (y-solver on rocm, 2541 ms); metric
  solve on the device (`solve device`, 558 ms); caffeine (n 246, naux 1242, tensor 301.9 MB) with
  `-qm.gpu_max_memory_mb 150`: streamed from pinned host memory, 29 passes, 8.75 GB streamed, 83 rows per chunk, E_elec
  -1607.8335306125 as CPU and resident ROCm; wall CPU 5856 / streamed 4639 / resident 4208 ms.
- Device memory limit: not measured. The resident packed tensor takes about 20 n^3 bytes (naux ~ 5 n for def2-SVP with
  universal-JKFIT, measured on benzene and caffeine) plus 64 MB slack, so on the 16 GB card about n <= 900 resident
  (estimate); above that `-qm.gpu_ri_stream auto` streams from host memory (path checked with the cap above), so the limit
  is then host memory and time, not the device.

### Open

- The DH/RI-MP2 cases of `qm_gpu_dft` and `qm_gpu_rimp2_*` need `qm_rimp2_energy`, `qm_mp2_energy`, `create_qm_mp2_grad2e` (WP7).
- No molecule near the estimated resident limit was run; the n ~ 900 figure is arithmetic, not a measurement.
- `qm_hip_ri_fit.hip` host loops serial (no `-fopenmp` in the hipcc rule); whether nvcc builds the CUDA copy with OpenMP was not checked.

## WP7: MP2, RI-MP2 and the MP2 gradient (incl. the double-hybrid PT2 2e part)

**State: machine-tested** (Nov 17, 2026). AI-generated; no human review.

### What exists

- `qm_methods/rocm/qm_hip_mp2.hip` (entry `curcuma_rocm_qm_mp2_energy`), `qm_hip_rimp2.hip` (`curcuma_rocm_qm_rimp2_energy`),
  `qm_hip_mp2_grad.hip` (`curcuma_rocm_create_qm_mp2_grad2e`): mirrors of `cuda/qm_gpu_mp2.cu`, `_rimp2.cu`, `_mp2_grad.cu`,
  signatures of the CUDA entries. Kernels, launch shapes, memory estimates, batching and library call order are the CUDA
  ones. MP2/RI-MP2: namespace `qmhip` (anonymous inside), cuBLAS Dgemm / DgemmStridedBatched -> `qmhip::gemm` /
  `qmhip::gemmStridedBatched` (handle from `createBlas`, atomics off, default workspace). The canonical MP2 uses the
  resident tensor of the SCF (`stored device tensor of the SCF (rocm:...)` in the output) or rebuilds/uploads it as on
  CUDA; RI-MP2 uploads the host factors B (as on CUDA; B comes from the RI fitting of WP6 on the host).
- `qm_hip_mp2_grad.hip`: the same edits as `qm_hip_grad.hip` (WP4): hip* names, WP1/WP2 HIP headers, `qmhip::deviceName`/
  `computeUnits`/`memInfo`, the two warp reductions `__shfl_down(v, off)`. `__syncwarp` and 32-lane groups need wave32 (RDNA).
- No `__d*_rn`/`__fma_rn` in the three CUDA files: default contraction as on nvcc. `qm_hip_common.hiph` unchanged (the
  WP0 wrappers sufficed). No WP1-WP6 file changed.
- `CMakeLists.txt`: the three `.hip` and `../qm_gpu_mp2_backend.h`, `../qm_gpu_rimp2_backend.h`, `../qm_gpu_mp2_grad_backend.h` appended.
- `test_cases/qm_mp2/check_mp2.py`, `check_mp2_gradient.py`: `--gpu-backend cuda|rocm` (default cuda or
  `$CURCUMA_QM_GPU_BACKEND`), device markers with the backend name, exit 77 without plugin/device (also `hipSetDevice
  failed`) and, for a backend other than cuda, on `no entry point`. `check_mp2_opt.py`, `qm_dh_grad/*`, `qm_lmp2/*` contain no
  `-gpu cuda` (CPU or `-gpu none` only): unchanged. No `USE_CUDA` condition in these CMakeLists (comments of
  `qm_mp2/CMakeLists.txt` updated).
- WP9 items from WP5, done here: `check_qm_gpu_dft.py` also skips when the device marker is present but the run names a
  missing `curcuma_<backend>_*` entry that `nm -D` confirms (a fallback whose entry exists stays a failure);
  `test_qm_gpu_wgrad.cpp` takes the backend from `$CURCUMA_QM_GPU_BACKEND` (default cuda); `qm_uscf.cpp`, trace line of
  `CURCUMA_QM_SCF_TRACE`: the UHF 2e part counts as device unless its info says `CPU`/`(CPU)` (no backend name).

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_gpu_(mp2|rimp2)" -V          # the device MP2 tests (not matched by -R qm_mp2)
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_mp2|qm_dh|qm_lmp2" --output-on-failure
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -L qm_gpu_dft --output-on-failure
# by hand: ./curcuma -sp <xyz> -method mp2|ri-mp2|b2plyp -qm.basis def2-SVP -qm.scf_threshold 1e-10 -qm.threads 4
#   -verbosity 2 -no_bmt -gpu none, and -gpu rocm -qm.gpu_scf on [-gradient -dump_gradient g.txt]
```

### Measured

| Check | Result |
|---|---|
| `make -j8` (all targets) | exit 0; hipcc `-Wall -Wextra`: `-Wsign-compare` (`threadIdx.x < s`, CUDA expression kept) in mp2/rimp2, unused `threadKernelUsable` (WP1 header) in mp2_grad |
| `ctest -R "qm_gpu_(mp2\|rimp2)"`, rocm | 15/15 passed, 0 skipped, no fallback: E_corr device vs CPU 0 (12 dec.) in the 7 `--cpu-check` cases; MP2 2e gradient device vs CPU <= 9.9e-14 Eh/Bohr (benzene), formaldehyde <= 1.6e-14 |
| `ctest -R "qm_mp2\|qm_dh\|qm_lmp2"`, rocm | 224: 223 passed, 0 skipped, 1 failed: `qm_dh_grad_threads_benzene_dsd-pbep86-d3bj` (CPU only: 1/4/8 threads max\|dg\| 9.0e-15, not bitwise; fails identically with the HEAD `qm_uscf.cpp`, so not from this package) |
| `ctest -L qm_gpu_dft`, rocm | 77/77 passed, 0 skipped, 416 s (after WP6: 14 failed, 4 skipped); the 3 `wgrad_*` run on rocm now |
| regression `-R "qm_gpu_(jk\|eri\|direct\|scf\|grad)\|qm_fg\|qm_uhf\|qm_ri"`, rocm | 185/185 passed, 0 skipped, 116 s |
| register use (`-Rpass-analysis=kernel-resource-usage`) | 0 VGPR spills in all 7 kernels; pair-energy kernels 29 VGPR, LDS 4 KB, no scratch; MP2 2e warp kernels 170 VGPR, SGPR spill 79, scratch 656 B/lane; block kernels 115 VGPR, SGPR spill 168, scratch 656, LDS 288 B |

Energies at the printed decimals (E_elec 10, total 12), def2-SVP, `-qm.scf_threshold 1e-10`, `-qm.threads 4`; ROCm
`-qm.gpu_scf on`; no counted fallback in any energy run. Wall ms of the whole `-sp` process, CPU / ROCm (3 runs, the first
H2O run includes the code object load):

| Case | mp2 E_total | ms | ri-mp2 E_total | ms | b2plyp E_total | ms |
|---|---|---|---|---|---|---|
| H2O | -76.157498082477 | 23 / 623, 253, 257 | -76.157527055025 | 25 / 255, 248, 249 | -76.282020842710 | 93 / 311, 317, 319 |
| formaldehyde | -114.099904677339 | 39 / 272, 271, 273 | -114.099894604080 | 45 / 276, 279, 279 | -114.305695003731 | 203 / 384, 382, 381 |
| benzene | -231.333007412561 | 1074 / 766, 746, 741 | -231.332879877256 | 972 / 802, 807, 810 | -231.817583290394 | 2605 / 1251, 1240, 1248 |

- CPU vs ROCm: E_elec equal at 10 decimals in all 9 cases; totals equal at 12 decimals except benzene (1e-12 in all three
  methods). The 3 ROCm runs of every case print identical energies.
- Gradient (`-gradient -dump_gradient`), max |g_rocm - g_cpu| / spread of 3 ROCm runs, Eh/Bohr: formaldehyde mp2
  1.2e-12 / 8.9e-15, b2plyp 1.2e-12 / 8.0e-15; benzene mp2 3.9e-13 / 2.0e-14, b2plyp 7.8e-12 / 3.0e-14. Wall ms CPU / ROCm:
  formaldehyde mp2 72 / 340-357, b2plyp 456 / 699-709; benzene mp2 3062 / 3369-3407, b2plyp 6486 / 5021-5783. The b2plyp
  gradient counts `qm_dh_grad_pt2` (host PT2 intermediates, by design as on CUDA, QM_GPU_ROADMAP.md 4.3); the mp2 gradient
  counts nothing.
- Device memory: the canonical MP2 needs the n^4 tensor (resident or rebuilt) plus one batch. Benzene (n 114, 1.35 GB) runs;
  caffeine (n 246, 29.3 GB) reports `device MP2 failed: device memory too small (16611 MB free, need 29510 MB)` and counts
  `qm_mp2` (CPU result, -677.932818288 Eh, wall 44.4 s CPU / 32.0 s ROCm run). The limit lies between n 114 and 246
  (about n 200 by the n^4 estimate, not measured). RI-MP2 of caffeine (naux 1242) runs on the device: E equal to the CPU
  run within 5e-11 Eh (SCF at 1e-8), wall 20.7 s CPU / 8.5 s ROCm, pair energies 1358 / 670 ms.

### Open

- The MP2 gradient of caffeine-sized systems (ncart^4 2PDM on the device) was not tried.
- `qm_dh_grad_threads_benzene_dsd-pbep86-d3bj` (CPU, bitwise thread invariance) fails before and after this package; not investigated.
- `-R "qm_mp2"` does not select the device MP2 tests (`qm_gpu_mp2_*`, `qm_gpu_rimp2_*`); use the label `qm_gpu` or the regex above.

## WP8: ECP matrix and ECP gradient

**State: machine-tested** (Nov 17, 2026). AI-generated; no human review.

### What exists

- `qm_methods/rocm/qm_hip_ecp.hip`: mirror of `cuda/qm_gpu_ecp.cu` (class `QmGpuEcpHip`, namespace `qmhip` with an
  anonymous namespace inside), entry `curcuma_rocm_create_qm_ecp_v1` (signature of the CUDA entry, layout check of
  `QMGpuEcpSetup`/`QMGpuEcpCentre` unchanged). Kernels, launch shapes, the fixed chunk budget (2^26 doubles), the
  two-stage gradient sums and the library call order are the CUDA ones. Changed: hip* names, `cublasDgemm` ->
  `qmhip::gemm` (one rocBLAS handle per device from `createBlas`, cached for the process as on CUDA, atomics off),
  `qmhip::deviceName`, `(void)` on ignored `hipError_t` returns.
- The `__constant__` binomial table compiles unchanged (initialised in the TU, no `hipMemcpyToSymbol`). No `__shfl_*`,
  `__syncwarp`, atomics, textures, dynamic parallelism or `__d*_rn` in the CUDA file: no wave-size dependence, default
  contraction as on nvcc. `../qm_ecp_kernels.h` and `../qm_gpu_ecp_backend.h` compile unchanged with hipcc (not edited).
- `CMakeLists.txt`: `qm_hip_ecp.hip` appended to `QM_HIP_SOURCES`, `../qm_ecp_kernels.h` and `../qm_gpu_ecp_backend.h`
  to `QM_HIP_HEADERS`. `test_cases/qm_ecp/CMakeLists.txt` has no `USE_CUDA` condition (comment added);
  `check_qm_gpu_ecp.py` takes `--gpu` since WP0, `check_qm_fg.py` (the `qm_ecp_gpu_*` and FD tests) `--gpu-backend` since WP2:
  no script changed.

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8 curcuma_rocm curcuma dump_qm_energy
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm_ecp|qm_gpu_ecp" --output-on-failure -V
# by hand (17 digits, gradient Eh/Bohr): CURCUMA_PLUGIN_DIR=. CURCUMA_QM_BASIS_EMBEDDED_ONLY=1 [CURCUMA_QM_GPU_ECP_CHECK=1]
#   test_cases/qm_basis_embed/dump_qm_energy <xyz> hf|b3lyp --threads 4 --gradient --qm basis def2-SVP
#   --qm scf_threshold 1e-10 [--qm grid sg1] [--gpu rocm]; ECP alone on the device: add --qm gpu_grad off
#   --qm gpu_grad1e off --qm gpu_eri off --qm gpu_scf off --qm gpu_xc off --qm gpu_direct off
```

### Measured

| Check | Result |
|---|---|
| `make -j8 curcuma_rocm` | exit 0; hipcc `-Wall -Wextra` on `qm_hip_ecp.hip`: 0 warnings; `nm -D`: `curcuma_rocm_create_qm_ecp_v1` exported |
| `ctest -R "qm_ecp\|qm_gpu_ecp"`, rocm, `-j1` | 36/36 passed, 0 skipped, 100 s (22 `qm_ecp` CPU incl. 2 `qm_ecp_gpu_*`, 14 `qm_gpu_ecp`); no counted `qm_ecp` |
| ECP matrix device vs CPU (same density; limit max(1e-13, 5e-15 max\|V\|)) | worst 7.96e-13 (CeF4 SVP, max\|V\| 528, limit 2.6e-12), HI-tilted TZVP 2.56e-13 (199), XeF2 1.99e-13 (206), others <= 3.2e-14; radial orders equal in 9/9 (HgCl2 TZVP: 1 centre CPU-ordered, safety band) |
| ECP gradient device vs CPU (limit 1e-11 Eh/Bohr) | worst 6.6e-17 Eh/Bohr (CeF4) |
| whole run device vs CPU (limits 1e-10 Eh, 1e-10 Eh/Bohr) | dE worst 4.3e-12 Eh (CeF4); total gradient worst 3.9e-11 Eh/Bohr (HgCl2 TZVP, includes the WP4 2e gradient) |
| regression `-R "qm_gpu_(jk\|eri\|direct\|scf\|grad\|mp2\|rimp2)\|qm_fg\|qm_uhf\|qm_ri"`, rocm | 200/200 passed, 0 skipped, 133 s (the WP7 set of 185 plus the 15 `qm_gpu_(mp2\|rimp2)` tests) |
| `ctest -L qm_gpu_dft`, rocm | 77/77 passed, 0 skipped, 415 s |
| FD gate of the device gradient (`qm_gpu_ecp_fd_*`, limit 1e-8) | worst 2.7e-10 Eh/Bohr (HgCl2 TZVP HF); CPU `qm_ecp_fd_*` <= 1.2e-10 |
| register use (`-Rpass-analysis=kernel-resource-usage`) | 9 kernels, 0 VGPR spills; `ecpProjKernel` 71 VGPR, scratch 464 B/lane (25 accumulators + power arrays); `ecpLocalKernel`/`ecpLocalGradKernel` 110/111 VGPR, SGPR spill 3/1, LDS 65536 B/block although the source has no shared memory (the AMDGPU alloca-to-LDS promotion of the private primitive structs; 6 ds_* instructions); `ecpGradDotKernel` LDS 2 KB |

The device-vs-CPU ECP matrix differences are about 10x the CUDA ones of QM_GPU_ROADMAP.md 4.6 (CeF4 8.5e-14, HI TZVP
3.2e-14 on the RTX 5090) and reach 1.5e-15 of max|V| (limit 5e-15). Not investigated (device `exp`/`pow` of ROCm's
ocml against libdevice, FMA contraction are candidates).

By hand (`dump_qm_energy`, 4 threads, scf 1e-10, energy at 12 printed decimals, gradient Eh/Bohr; 3 ROCm runs). "all":
default device paths; "ECP only": every other device path off.

| Case (ECP centres) | E CPU | dE rocm | max\|dg\| all / ECP only | spread of 3: E, g (all / ECP only) | wall ms CPU / rocm all / ECP only |
|---|---|---|---|---|---|
| CH3I HF SVP (1) | -336.232987427737 | -1.1e-13 | 3.5e-12 / 3.6e-14 | 0, 3.6e-15 / 0 | 272 / 1589 (first), 1006, 1006 / 1043 (first), 639, 565 |
| CH3I B3LYP SVP sg1 (1) | -337.546705666771 | -1.7e-13 | 7.6e-13 / 2.4e-14 | 0, 5.3e-15 / 0 | 587 / 1169-1190 / 887-898 |
| CsI HF SVP (2) | -316.604162615122 | -1.1e-13 | 2.5e-12 / 7.1e-15 | 0, 3.6e-15 / 0 | 252 / 863-873 / 550-560 |
| CsI B3LYP SVP sg1 (2) | -317.916007896714 | -2.3e-13 | 1.7e-12 / 1.9e-14 | 0, 4.4e-15 / 0 | 384 / 933-935 / 669-684 |
| HgCl2 HF TZVP (1) | -1071.620105583477 | 2.3e-13 | 3.9e-11 / 1.4e-14 | 0, 1.8e-14 / 0 | 1989 / 3053-3189 / 1819-1854 |

- Repeatability: with only the ECP on the device, energy and gradient are bit-identical in 3/3 runs of all 5 cases
  (fixed chunking, no atomics, as on CUDA); with all device paths the gradient spread (<= 1.8e-14) comes from the FP64
  atomics of the WP4 gradient kernels. No counted fallback in any run (`fallback` lines: none).
- ECP times per call (`CURCUMA_QM_GPU_ECP_CHECK=1` lines of the ctest runs): matrix device 51-76 ms (531 ms CeF4, 4095
  points) vs CPU 8-48 ms (476 ms CeF4), the device time of the first matrix includes the first rocBLAS use; gradient
  device 12-40 ms (83 ms CeF4) vs CPU 15-55 ms (776 ms CeF4). Warm, inside `-opt` (CH3I SVP): matrix 11.2-11.7 ms,
  gradient 21-22 ms per geometry.
- `-opt` CH3I HF/def2-SVP (`-qm.threads 4`): 4 LBFGS iterations, 10 energy evaluations, final -336.23304059 Eh on CPU and
  ROCm, final geometry equal in the written digits (signs of zeros differ), E_elec -397.5620848608 / -397.5620848609 Eh;
  all 10 ECP matrices and the gradients on rocm (`CURCUMA_QM_SCF_TRACE=1`). Wall 2.4 s CPU, 11.1 s ROCm, 11.2 s ROCm with
  `-qm.gpu_ecp off`: the extra time is not the ECP (about 0.9 s per geometry elsewhere in the device setup, not analysed).

### Open

- The 10x larger device-vs-CPU ECP matrix difference than on CUDA is not root-caused (within the script limits, margin 3.3x).
- The 64 KB LDS of the local kernels (alloca promotion) caps their occupancy; not tuned (out of scope).
- No hand-built multi-centre timing case (SnI4, C6I6 of QM_GPU_ROADMAP.md 4.6) was run on this card; CsI is the only
  multi-centre case.
- The per-geometry overhead of the ROCm `-opt` on small molecules (11 s against 2.4 s CPU) is not from this package.

## WP9: closing checks, timing, docs

**State: machine-tested** (Nov 17, 2026). AI-generated; no human review. No HIP source and no threshold was changed.

### Commands

```bash
cd /home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build
make -j8
nm -D --defined-only libcurcuma_rocm.so | grep 'curcuma_rocm_.*qm'
CURCUMA_QM_GPU_BACKEND=rocm ctest -j1 -R "qm.*gpu|gpu.*qm|qm_ri|qm_uhf|qm_fg|qm_mp2|qm_ecp|qm_dh|qm_mgga|qm_lmp2" --output-on-failure
ctest -j4                         # whole suite, no backend variable (QM GPU scripts skip on the missing CUDA plugin)
# timing: ./curcuma -sp <xyz> -method hf|b3lyp -qm.basis def2-SVP -qm.threads 4 -qm.scf_threshold 1e-8 -verbosity 2
#   -no_bmt -gpu none|rocm [-qm.gpu_scf on|off] [-qm.gpu_eri_precision fp64] [-gradient [-qm.gpu_grad off -qm.gpu_grad1e off]]
```

### Build and exports

| Check | Result |
|---|---|
| `make -j8` (all targets, incremental after the WP8 commit) | exit 0; a second `make -j8` builds nothing; no warning from a QM HIP file (the build passes no `-Wall`) |
| hipcc `-Wall -Wextra` per file (scratch objects, host and device pass counted once) | 0: smoke, eri, direct, ecp, ri, ri_fit, ri_lowmem, ri_grad; `-Wsign-compare` (`threadIdx.x < o`, CUDA expression kept): jk 2, scf 3, xc 5, mp2 1, rimp2 1; unused functions of the WP1 header `qm_hip_eri_kernels.hiph` (`setWhy`, `uploadCommonTables`, `threadKernelUsable`; `boysDev` unneeded): eri_generic 3, direct_md 3, direct_fp32 4, grad 1, grad1e 1, mp2_grad 1. No warning of another kind |

`nm -D --defined-only libcurcuma_rocm.so` against the `extern "C"` entries of `cuda/qm_gpu_*.cu` (the brief expected 14;
the CUDA files define 16, all resolved by `gpu_plugin.cpp`):

| CUDA entry (`curcuma_cuda_...`) | ROCm entry (`curcuma_rocm_...`) | ROCm file |
|---|---|---|
| `create_qm_jk_spin` | exported | `qm_hip_jk.hip` |
| `create_qm_eri_jk_spin` | exported | `qm_hip_eri.hip` |
| `create_qm_direct_jk_spin` | exported | `qm_hip_direct.hip` |
| `create_qm_scf_ks` | exported | `qm_hip_scf.hip` |
| `create_qm_grad2e_uhf` | exported | `qm_hip_grad.hip` |
| `create_qm_grad1e` | exported | `qm_hip_grad1e.hip` |
| `create_qm_xc_spin` | exported | `qm_hip_xc.hip` |
| `create_qm_ri_packed` | exported | `qm_hip_ri.hip` |
| `qm_ri_lower_solve` | exported | `qm_hip_ri_fit.hip` |
| `create_qm_ri_lowmem`, `create_qm_ri_ysolver` | exported | `qm_hip_ri_lowmem.hip` |
| `qm_ri_grad` | exported | `qm_hip_ri_grad.hip` |
| `qm_mp2_energy` | exported | `qm_hip_mp2.hip` |
| `qm_rimp2_energy` | exported | `qm_hip_rimp2.hip` |
| `create_qm_mp2_grad2e` | exported | `qm_hip_mp2_grad.hip` |
| `create_qm_ecp_v1` | exported | `qm_hip_ecp.hip` |
| (none) | `qm_probe` (WP0 smoke test, not called by the core) | `qm_hip_smoke.hip` |

### Tests

| Run | Result |
|---|---|
| ROCm, `-j1`, regex above (670 tests: labels `qm_gpu`, `qm_gpu_dft`, `qm_gpu_ecp`, `qm_gpu_uhf`, `qm_gpu_fg` plus every QM test that takes the backend) | 669 passed, 0 skipped, 1 failed, 2004 s. The 192 tests of the labels `qm_gpu*`: 192/192 passed, 0 skipped, 679 s of test time (the 199 tests with `qm...gpu` in the name: 199/199) |
| the one failure | `qm_dh_grad_threads_benzene_dsd-pbep86-d3bj`: CPU only, 1/4/8 threads max\|dg\| 9.0e-15, bitwise gate; same value as in WP7, where it failed with and without the WP7 changes |
| whole suite, `ctest -j4`, no backend variable (1847 tests, 3 disabled) | 1844 run: 1748 passed (199 of them skipped), 96 failed, 2155 s |
| the 96 failures again, `-j1`, with `CURCUMA=<build>/curcuma` | 81 pass: 79 CLI tests whose `test_utils.sh` looks for `curcuma` only in `<source>/release` etc. (not in this out-of-tree build), and 2 of the 3 timeouts at 900 s under `-j4` (`qm_lmp2_exact_threads1_acetic_acid_dimer_fc`, `qm_mgga_grad_threads_benzene_tpss`; they ran in parallel with `qm_dh_grad_threads_benzene_dsd-pbep86-d3bj` at the start, which fails as above) |
| 15 left after `-j1` | none from this branch (it changes only `qm_methods/rocm/`, the QM HIP block of `CMakeLists.txt`, a trace line of `qm_uscf.cpp` and QM test scripts): `parameter_io_tests`, `cli_errors_01`..`_06` hardcode `release/curcuma` (TODO.md, "Voller ctest 2026-10-11"); `gfnff_charge_groups`, `gfnff_cn_zero_guard`, `opt_lbfgs_atom_step_cap` need numpy (not installed); `xtb_cpscf` (docs/BROKEN_TESTS_2026-10-14.md); `qm_dh_grad_threads_benzene_dsd-pbep86-d3bj` (above); not explained, code not touched by this branch: `hbond_energies_rocm` (GFN-FF HB energies on the device, docs/HBOND_ENERGIES.md says it never ran on a GPU before; fails here on gfx1200), `cli_confsearch_05_seed_cold_bias` (seed count, ranking), `cli_deltaml_04_label_consistency` (labels: expected 0, got 2 mismatches) |

### Thresholds on this card (B(c))

Wall time of the whole `-sp` process in s, minimum of 2 runs, def2-SVP, `-qm.threads 4`, `-qm.scf_threshold 1e-8`, default
grid. E_elec equal at the 10 printed decimals in all 58 runs, no counted fallback. Benzene n 114 (stored tensor), caffeine
n 246 (tensor 29 GB: integral-direct J/K on the device). "auto" = defaults (`gpu_scf_min_nbf` 200, `-qm.gpu_grad auto`,
`-qm.gpu_eri_precision auto`).

| Case | CPU | ROCm auto | `gpu_scf on` | `gpu_scf off` | `eri_precision fp64` | grad CPU | grad ROCm auto | grad ROCm, `gpu_grad`/`gpu_grad1e` off |
|---|---|---|---|---|---|---|---|---|
| H2O HF | 0.02 | 0.12 | 0.25 | 0.11 | | 0.03 | 0.14 | 0.12 |
| H2O B3LYP | 0.09 | 0.19 | 0.30 | 0.19 | | 0.10 | 0.22 | 0.20 |
| formaldehyde HF | 0.03 | 0.14 | 0.26 | 0.14 | | 0.06 | 0.19 | 0.14 |
| formaldehyde B3LYP | 0.18 | 0.25 | 0.36 | 0.25 | | 0.22 | 0.32 | 0.28 |
| benzene HF | 0.78 | 0.53 | 0.67 | 0.53 | | 1.52 | 1.43 | 1.27 |
| benzene B3LYP | 2.08 | 0.93 | 1.02 | 0.91 | | 3.01 | 1.91 | 1.77 |
| caffeine HF | 18.36 | 6.22 (device loop, FP32 phase) | 6.21 | 6.78 | 6.94 | 27.23 | 14.68 | 15.14 |
| caffeine B3LYP | 29.74 | 9.99 (device loop, FP32 phase) | 9.98 | 10.60 | 10.55 | 39.34 | 18.79 | 19.30 |

- `gpu_scf_min_nbf` 200: benzene (114) inside the SCF loop is faster on the device loop (HF 100.9 against 108.4 ms host
  loop with device J/K), but the device state setup (134 ms) makes the run slower (0.67 against 0.53 s); at caffeine
  (246) the device loop saves 0.57 s (HF) and 0.62 s (B3LYP). The crossover lies between 114 and 246 functions; 200 is
  consistent with this card, nothing between was measured. Recommendation: keep 200.
- `-qm.gpu_eri_precision auto` (FP32 phase for >= 150 functions with ratio 28): caffeine HF 6.22 against 6.94 s fp64
  (-10 %), B3LYP 9.99 against 10.55 s (-5 %, 24 iterations against 22). Recommendation: keep.
- `-qm.gpu_grad auto` (device 2e gradient whenever `-gpu` is set): the device 2e gradient is slower than the CPU with 4
  threads at every measured size: benzene HF 884 against 609 ms, caffeine HF 8352 against 7678 ms. The device 1e gradient
  is faster (benzene 4.6 against 135 ms, caffeine 14 against 1187 ms). The ROCm auto runs win at caffeine only through the
  1e part. Recommendation for this card: 2e on the CPU, 1e on the device; as a default change that would need a backend-
  or FP64-rate-dependent rule, which is the operator's decision (not changed). Split `-qm.gpu_grad off -qm.gpu_grad1e on`
  (wall s, minimum of 2, same energies, no fallback): benzene HF 1.18, B3LYP 1.66; caffeine HF 14.14, B3LYP 18.25,
  each the fastest of the three gradient variants in the table.

### Extra time of `-opt` on CH3I (B(d))

`-opt` CH3I HF/def2-SVP, `-qm.threads 4`, 10 energy+gradient evaluations each, final energy -336.233041 Eh in all runs, no
fallback (one run each; the first attempt passed the switches as one quoted argument, which the plugin lookup took as
the backend name and fell back; repeated with separate arguments):

| Run | wall s |
|---|---|
| CPU | 2.31 |
| ROCm, defaults | 10.97 |
| ROCm, `-qm.gpu_grad off -qm.gpu_grad1e off` | 5.54 |
| ROCm, `-qm.gpu_eri false` | 7.14 |
| ROCm, gradients off and `-qm.gpu_eri false` | 2.39 |

The 0.87 s per geometry are kernel time, not setup: per geometry (single point with gradient, `-verbosity 3`) the device
ERI tensor kernels take 236 ms (CPU tensor 34 ms, 52813 quartets, 55 functions) and the device 2e gradient kernels
529 ms (CPU 95 ms); context and module load 4.4 ms, tables and allocation 0.9 ms, gradient setup 5.8 ms, ECP matrix
45 ms device against 11 ms CPU. The iodine def2-SVP shells are long contractions, and the FP64-bound kernels run at
1/28 of the FP32 rate on this card. No handle or buffer is recreated in a way that costs measurable time, so no code
was changed.

### ECP matrix deviation (B(e))

- ISA of `qm_hip_ecp.hip` (gfx1200, `--offload-device-only -S`): 814 `v_fma_f64` with the default contraction, 773 with
  `-ffp-contract=off`; almost all come from the inlined ocml `exp`/`pow`/`log`, not from contraction of the source.
- Scratch plugin with the ECP object built with `-ffp-contract=off` (not in the repository): CeF4 matrix deviation
  7.96e-13 -> 7.39e-13, HI-tilted TZVP 2.56e-13 -> 2.56e-13. Contraction is not the cause.
- Device math library against glibc (scratch program, 2^20 random arguments, exp on [-700, 0], pow(y, x/100) with y in
  [1e-3, 50], log): exp differs in 6.2 %, pow in 25.0 %, log in 0.6 % of the samples, each by at most 1 ulp. That the
  ocml `exp`/`pow` rounding is the cause is likely but not proven (libdevice on CUDA also differs from glibc; not
  compared here). Nothing was changed; the deviation is within the script limit (margin 3.3x).

### `-fopenmp` for `qm_hip_ri_fit.hip` (B(a))

Not built in. hipcc `-fopenmp` compiles the pack/unpack loops against the LLVM runtime (`__kmpc_fork_call`,
`__kmpc_for_static_init_4`, ... undefined in the object); `-fopenmp=libgomp` emits no OpenMP calls at all (loops serial
as now). The executable and the plugin link only libgomp, which has no `__kmpc_*` symbols, and the plugin is opened with
`RTLD_NOW`, so the plugin would fail to load unless libomp is linked in as a second OpenMP runtime next to libgomp (the
conflict the comment in the `USE_ROCM` block and the libiomp5 note describe). The CUDA side is serial as well: the nvcc
flags (`CMAKE_CUDA_FLAGS`) carry no `-Xcompiler -fopenmp` (code reading, not built). Not measured.

### Open

- Device 2e gradient slower than the CPU at every measured size (above); MP2 gradient of benzene and the Becke weight
  derivative at 1410 atoms slower than the CPU (WP5, WP7).
- Memory limits of the resident MP2 (n between 114 and 246) and RI tensors (estimate n <= 900) not measured finely.
- Not run: CDNA/wave64 (refused at configure time), other RDNA cards (gfx11, gfx1201), more than one card.
