# gfn1/gfn2 (and one GFN-FF kernel): tasks for the other machines (Dec 27, 2026)

The rounds of December were made on one machine: Ryzen 9 9950X3D, two Arc Pro B70. This list says what the other machines have to run or port.
Background and measurements: [SQM_SYCL.md](SQM_SYCL.md), [SQM_THREADING.md](SQM_THREADING.md). Work from top to bottom within a platform.

> C2 (pair kernels) was measured the same day: `auto` is on on CUDA ([SQM_SYCL.md](SQM_SYCL.md#pair-kernels-on-cuda)).
> C3 (GFN-FF, (H, B) list on the device) was run on 4x RTX A4500 on Dec 27, 2026: default stays on ([GFNFF_CUDA_MULTIGPU_TILES_2026-12.md](GFNFF_CUDA_MULTIGPU_TILES_2026-12.md)).

## Rules for every task

- Record commit, `git status`, card, driver, compiler, number of runs. Results go into the document of the topic, one line into `AIChangelog.md`; strike the item in `TODO.md`.
- Accuracy: gradient against the CPU at `-scf_threshold 1e-9` within 1e-8 Eh/A; new code also against central differences of the assembled energy.
- Time per MD step, not the number of iterations. Use steps 14 to 44 or more: the start of the program varies by some 100 ms and hides the step below 20 steps.
- `CURCUMA_CHECK_BACKEND=cuda|rocm python3 test_cases/scripts/check_xtb_sycl.py release/curcuma test_cases/structures <mode>` runs the checks made for Intel
  (modes `sp`, `open`, `options`, `periodic`, `md`, `fd`; `check_gfnff_sycl.py` alike). Mode `spin` fails there until the rotation steps are ported. Tried with `sycl` only.
- Full build: plugin ABI 61. A plugin of another ABI is refused.

## NVIDIA (CUDA)

`xtb_gpu_context.cu` is compiled with nvcc 13.5 (sm_86), nothing of these rounds was linked or run before Dec 27, 2026.

| | Task | Decision |
|---|---|---|
| C1 | Modes `sp`, `open`, `options`, `periodic`, `md`, `fd` with the defaults; then ctest `xtb_gpu` | no regression by the shared changes |
| C4 | (`pseudoDiagStepOcc64` with W from `fockTimesC`: done Dec 28, 2026, on by default.) Port the rest behind `USE_SYCL`, each behind a switch that is off: `fractionalStep` (open shell) and `spinChannelSolve`; `densitySplit`/`densityDelta`; `carryOrbitals`; `deviceHostTerms()` in `xtb_gpu_method.cpp` | keep what shortens the MD step |

C4 needs replacements for the helpers of the SYCL runtime: `syclrtDgemmtUpper`, `syclrtDgemmtLowerNT`, `syclrtSgemmtLowerNT`, `syclrtSgemmtUpperTN` (GEMM of one triangle),
`syclrtSsyr2kLower` (`cublasSsyr2k`), `syclrtDotF`, `SyclrtParts`/`productParts` (16-bit products; one part of plain FP32 will do). `deviceHostTerms()` needs none, only the `#ifdef` removed.
The gain differs from Intel: FP64 is slow on both consumer lines, but the 16-bit products are 4.2 times as fast as FP32 on the B70 and unmeasured on NVIDIA.

## AMD (ROCm)

Separate source (`rocm/xtb_hip_context.hip`); no function named like those of the December rounds exists there. Not compiled with the changes of this branch (ABI 54 to 61).

| | Task | Decision |
|---|---|---|
| R1 | Build, then the modes of C1 with `CURCUMA_CHECK_BACKEND=rocm` and the ROCm ctests | no regression |
| R2 | With a cell: gradient of `-xtb.rocm_pbc_pseudo_fp64` against the CPU and differences. The CUDA code had a wrong gradient after FP64 rotation steps (`405e6ab1`); not checked on ROCm | defect or not |
| R3 | Port by expected gain: integrals and H0 gradient by shell pairs (`k_overlap_h0_shellpair`, `k_grad_h0_shellpair`), D4 three-body term in FP32 (`k_atm32_triples`), the `_short` atom-pair kernels, FP64 steps of the occupied orbitals | best after C2 and C4, only what paid there |
| R4 | bf16 in `rocblas_gemm_ex` against FP32 on RDNA4 | whether 16-bit products are worth a port |

## Other processors (CPU)

The eigensolve in parts, the rotation steps, the atom pair blocks and the fast spin polarisation need `avx512::available<double>()`: **AMD with AVX-512**. Everything else keeps the former path.

| | Task | Decision |
|---|---|---|
| P1 | Intel with AVX-512: `avx512_product` against MKL (FP64, FP32); then lift the vendor test in `avx512_product.h` or call MKL from the split solver | widen `splitSolverUsable()` |
| P2 | AVX2 only (Zen 2/3, Intel desktop): split solver on top of MKL or OpenBLAS products; the pair blocks have run-time variants already | same |
| P3 | Zen 4: `sqm_bench.sh`, MD step at 173, 325, 1410 atoms, 4 to 16 threads | thread rules of `splitThreads` |
| P4 | `GOMP_SPINCOUNT=1000` (`src/openmp_wait.cpp`) with a GPU (native HF/DFT on the CPU: done Dec 29, 2026, 1000 is right) | keep the default |

## Intel (this machine), left

F C of the rotation step (174 of 819 / 249 of 1010 ms of a geometry at 2820 atoms, gfn2 / gfn1), COSMO/CPCM solver on the host. Two cards for one molecule: not built, see [SQM_SYCL.md](SQM_SYCL.md#two-cards).
