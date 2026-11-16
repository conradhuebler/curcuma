# Native QM on ROCm: status per package

AI-generated, machine-tested at most. Plan and acceptance rules: [QM_ROCM_WP.md](QM_ROCM_WP.md). Hardware of every
measurement: AMD Radeon RX 9060 XT (gfx1200), hipcc 7.2 (HIP 7.2.53211), rocBLAS 5.2, Manjaro, Nov 2026.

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

- f/g shells: the generic kernel (`cuda/qm_gpu_eri_generic.cu`, belongs to WP2) is not ported. A basis with L > 2 is
  refused by `curcuma_rocm_create_qm_eri_jk_spin` with a reason; the SCF reports a `qm_eri` fallback and uses the Q-G1
  upload (`qm_hip_jk.hip` has no L limit). Not run on an f/g basis.
- The scripts compare the total energy at 8 printed decimals, so `ctest` alone resolves 1e-8, not the 1e-9 tolerance;
  the 1e-10 statement above comes from the E_elec lines of the direct runs (same on CUDA, script unchanged).
- The Q-G3 (`DIRECT = true`) instances of the header and `buildDevice` are compiled but not run (WP2, WP3).
