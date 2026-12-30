# Native QM on ROCm: work packages (Nov 2026)

AI-generated plan. Goal: every CUDA device path of the native QM engine (`src/core/energy_calculators/qm_methods/cuda/qm_gpu_*`,
10135 lines, branch `feature/qm`) also runs with `-gpu rocm`. All packages are built and machine-tested on one RX 9060 XT (gfx1200, Nov 2026); each package states what it was
checked against in [QM_ROCM_STATUS.md](QM_ROCM_STATUS.md). User-facing summary: [QM_ROCM.md](QM_ROCM.md). Roadmap of the CUDA side: [QM_GPU_ROADMAP.md](QM_GPU_ROADMAP.md).

## Decisions

- **Mirror copies**, as for xTB/GFN-FF: HIP sources under `qm_methods/rocm/` (`qm_hip_*.hip`, `.hiph` for headers),
  the CUDA files stay untouched. Names: `qm_gpu_jk.cu` -> `rocm/qm_hip_jk.hip`, `qm_gpu_eri_kernels.cuh` -> `rocm/qm_hip_eri_kernels.hiph`.
- **Plugin seam is backend-named**: `gpu_plugin.cpp` resolves `curcuma_<backend>_create_qm_*`; the ROCm plugin
  exports the same names with `curcuma_rocm_` and the core needs no change. The `qmint::*` interfaces
  (`qm_gpu_*_backend.h`) are shared and not modified.
- **Build**: hipcc custom commands into relocatable objects, linked into `libcurcuma_rocm.so` (as the xTB/GFN-FF TUs, `CMakeLists.txt` block `if(USE_ROCM)`), rocBLAS/rocSOLVER instead of cuBLAS/cuSOLVER. No `enable_language(HIP)`.
- **Hardware**: one Radeon RX 9060 XT (gfx1200, wave32, RDNA, low FP64 rate). RDNA only; the kernels may assume wave32 (the existing ROCm plugin refuses other families). One package at a time on the GPU.
- **Acceptance** per package: the CUDA tests of the same stage with `-gpu rocm` (tolerances unchanged: energies 1e-9 Eh, tensors 1e-12, gradients 1e-9 Eh/Bohr), no device fallback reported, plus a CPU run on the same input.
- Labels: AI-generated, machine-tested at most. Never TESTED/APPROVED.

## Agent rules (every package)

- Opus agent, one package, work only in `/home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm`, build only in `/home/conrad/src/curcuma_worktrees/tech_debt/qm_rocm_build`.
- Edit only the files the package names, plus `docs/QM_ROCM_STATUS.md` (the package's section). No `git commit`, no `git add -A`, no push, no change to `../curcuma` or other worktrees.
- Logs to files (`> $SCRATCH/<name>.log`), read with `tail -n`/`grep -c`; never paste logs into the report.
- Do not delete or weaken a test; a loosened tolerance needs a reason in the status file.
- Report to the main session: at most 25 lines: files created/changed, tests run with pass/fail counts and the worst deviation, what was not done.
- Status file: `docs/QM_ROCM_STATUS.md`, one section per package: state (open, in progress, machine-tested), commands to rerun, measured values, open items.

## Packages (in dependency order)

| WP | Content | CUDA sources (lines) | Plugin entries | Tests (CUDA name, run with `-gpu rocm`) | Depends on |
|----|---------|----------------------|----------------|------------------------------------------|------------|
| 0 | Foundations: common HIP header (error macros, event/stream helpers, rocBLAS/rocSOLVER wrappers, `hipMemGetInfo`), CMake rule for QM HIP TUs, plugin entry file, test scripts take the backend (`--gpu`, default `cuda`), skip when `libcurcuma_rocm.so` lacks the entry | `qm_gpu_jk_cuda.h` (55), plugin entry | none yet | existing tests skip cleanly with `rocm` | none |
| 1 | ERI tensor and J/K (stored, uploaded) | `qm_gpu_jk.cu` (209), `qm_gpu_eri.cu` (196), `qm_gpu_eri_kernels.cuh` (936) | `create_qm_jk_spin`, `create_qm_eri_jk_spin` | `qm_gpu_jk_*`, `qm_gpu_eri_*`, `qm_gpu_jk_upload_H2O` | 0 |
| 2 | Integral-direct J/K, FP32 variant, f/g shells | `qm_gpu_direct.cu` (856), `_direct_md.cu(h)`, `_direct_md_impl.cuh` (653), `_direct_fp32.cu` (102), `_eri_generic.cu(h)` (428) | `create_qm_direct_jk_spin` | `qm_gpu_direct_*`, f/g cases | 1 |
| 3 | Device-resident SCF loop (HF/KS) | `qm_gpu_scf.cu` (612) | `create_qm_scf_ks` | `qm_gpu_scf_*` | 1, 2, rocSOLVER `dsyevd` |
| 4 | Gradients: two-electron (RHF/UHF) and one-electron | `qm_gpu_grad.cu` (785), `qm_gpu_grad1e.cu` (447) | `create_qm_grad2e_uhf`, `create_qm_grad1e` | `qm_gpu_grad_*`, `qm_gpu_grad1e_*` | 2, 3 |
| 5 | Kohn-Sham XC (LDA/GGA/meta-GGA, spin, gradient) | `qm_gpu_xc.cu` (1727) plus the host-shared `qm_xc*_kernels.h` (read-only) | `create_qm_xc_spin` | `qm_gpu_dft_*` | 3, 4 |
| 6 | RI fitting: packed 3-index, y-solver, low-memory, RI gradient | `qm_gpu_ri.cu` (202), `_ri_fit.cu` (143), `_ri_lowmem.cu` (539), `_ri_grad.cu` (425) | `create_qm_ri_packed`, `create_qm_ri_ysolver`, `create_qm_ri_lowmem`, `qm_ri_grad`, `qm_ri_lower_solve` | RI tests under `qm_gpu*` | 3 |
| 7 | MP2, RI-MP2 and the MP2 gradient | `qm_gpu_mp2.cu` (226), `_rimp2.cu` (188), `_mp2_grad.cu` (757) | `qm_mp2_energy`, `qm_rimp2_energy`, `create_qm_mp2_grad2e` | MP2 tests under `qm_gpu*`, `qm_dh_grad` | 1, 6 |
| 8 | ECP matrix and gradient | `qm_gpu_ecp.cu` (649) | `create_qm_ecp_v1` | `check_qm_gpu_ecp.py` | 3, 4 |
| 9 | Closing: full `ctest -L qm_gpu` on ROCm and CPU, docs (`QM_GPU_ROADMAP.md` ROCm statements, `GPU_PARITY_CUDA_ROCM.md`, CLAUDE.md of the directory), timing table for the RX 9060 XT | docs only | none | all of the above | 1-8 |

Status: WP0 machine-tested (Nov 16, 2026); WP1 machine-tested (Nov 16, 2026, f/g shells on the device since WP2); WP2 machine-tested (Nov 17, 2026); WP3 machine-tested (Nov 17, 2026, RHF device loop; KS in it waits for WP5); WP4 machine-tested (Nov 17, 2026, RHF/UHF 2e and 1e gradients); WP5 machine-tested (Nov 17, 2026, XC incl. resident KS loop; RI/MP2 parts of the DH tests wait for WP6/WP7); WP6 machine-tested (Nov 17, 2026, RI-J/RI-JK packed, metric solve, streamed/FP32/batched, RI 3-index gradient; RI-MP2 waits for WP7); WP7 machine-tested (Nov 17, 2026, canonical MP2, RI-MP2, MP2/DH PT2 2e gradient; `qm_gpu_dft` 77/77 on ROCm); WP8 machine-tested (Nov 17, 2026, ECP matrix and gradient, 36/36 ECP tests on ROCm); WP9 machine-tested (Nov 17, 2026, 192/192 `qm_gpu*` tests on ROCm, 0 skipped; timing table, thresholds left unchanged, docs). Details: [QM_ROCM_STATUS.md](QM_ROCM_STATUS.md).

WP3/WP4 may reuse the kernels of WP1/WP2 by `#include` of the HIP headers; a header shared by several packages is changed only by the package that created it, others report the need.

## Decisions after WP0 (main session)

- No separate plugin entry file: each HIP copy exports its `curcuma_rocm_create_qm_*` entries itself, as the CUDA files do.
- `qm_gpu_jk_cuda.h` gets its HIP copy in WP1.
- FP32:FP64 ratio: HIP reports none, the helper returns 0 (unknown). WP2 decides how `-qm.gpu_eri_precision auto` treats 0 on gfx1200 and records the measured ratio.
- HIP reports 16 multiprocessors for 32 compute units on this card: grids sized by the multiprocessor count are left as ported, a package that sees a throughput problem reports it (no tuning, see Out of scope).
- Test scripts: each package makes the `-gpu cuda` literals of the scripts of its own stage take `--gpu`/`CURCUMA_QM_GPU_BACKEND` (WP5: `qm_mgga`, WP6: `qm_ri`, WP7: `qm_mp2`, `qm_dh`, WP2: `qm_fg`, WP3/WP4: `qm_uhf`), and registers CUDA-only tests for ROCm builds too (WP5: meta-GGA and double-hybrid in `test_cases/qm_gpu_dft/CMakeLists.txt`).
- Namespace of the HIP copies is `qmhip` (not `qmgpu`): both plugins are opened with `RTLD_GLOBAL`, equal symbol names could shadow each other. All later packages use it.
- `qm_gpu_backend.h` stays in `QM_HIP_HEADERS` (dependency of the HIP files); every package lists the headers its files include.
- The test scripts compare the total energy to 8 decimals only, so ctest checks 1e-8 although the acceptance says 1e-9: each package also compares `E_elec` (10 decimals) of the CPU and the ROCm run by hand and records it in the status file. Changing the scripts (CUDA side too) is a TODO for the CUDA machine.
- Rule from WP3: `__dadd_rn`/`__dsub_rn`/`__dmul_rn`/`__fma_rn` are plain operators in clang and hipcc fuses `a*b+c` by default (`-ffp-contract=fast-honor-pragmas`). A port that uses them keeps the rounding by local helpers under `#pragma clang fp contract(off)` and checks the ISA for `v_fma_f64` (as `qm_hip_scf.hip`). Only `cuda/qm_gpu_scf.cu` uses them in the QM files.
- `-qm.gpu_scf auto` threshold (`gpu_scf_min_nbf` 200, set for CUDA): benzene (114 functions) is already faster on the ROCm device loop; the threshold stays until WP9 measures it on this card. WP9: measured (device loop wins at 246, loses at 114 functions by its setup), 200 kept.
- WP5 left for WP9 (not closed by earlier packages): `check_qm_gpu_dft.py` fails a test on a counted fallback even when the plugin lacks that entry (the other scripts skip), `test_qm_gpu_wgrad.cpp` hardcodes `"cuda"` (needs a backend option; with `"rocm"` in a scratch copy it passes), `qm_uscf.cpp` finds the device for its trace line by the substring `cuda`. At the end of WP7 `ctest -L qm_gpu_dft` must have 0 failed and 0 skipped; the 16 failures after WP5 are missing RI/RI-MP2/MP2-gradient entries (WP6, WP7). Closed in WP7 (status WP7, last bullet of What exists).
- WP6 left for WP9: the host pack/unpack loops of `qm_hip_ri_fit.hip` run serially because the hipcc rule passes no `-fopenmp`; the device memory limit of the resident RI tensor (about 20 n^3 bytes, n <= 900 on 16 GB) is an estimate, measured only up to caffeine (n 246). WP9: `-fopenmp` not built in (hipcc emits libomp calls, the process has only libgomp, plugin opened `RTLD_NOW`); the limit stays an estimate.
- WP7 note: `qm_dh_grad_threads_benzene_dsd-pbep86-d3bj` (CPU only, 1/4/8 threads differ by 9.0e-15, bitwise check) fails with and without the WP7 changes; not a ROCm issue, belongs on the CPU side (see the bitwise-flake item in TODO.md). The MP2 gradient on caffeine size and the resident MP2 limit (n between 114 and 246, `qm_mp2` counts a fallback at 29.5 GB) are not measured further.

## Out of scope

Multi-GPU QM, Vulkan QM, wave64 (CDNA) hardware, tuning for the RX 9060 XT beyond correctness (a measurement of time per step is recorded in WP9, no optimisation work).
