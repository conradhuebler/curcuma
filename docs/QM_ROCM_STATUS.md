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
