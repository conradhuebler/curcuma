# gfn1/gfn2 (and one GFN-FF kernel): tasks for the other machines (Dec 27, 2026)

The rounds of December were made on one machine: Ryzen 9 9950X3D, two Arc Pro B70. This list says what the other machines have to run or port.
Background and measurements: [SQM_SYCL.md](SQM_SYCL.md), [SQM_THREADING.md](SQM_THREADING.md). Work from top to bottom within a platform.

> **Open on CUDA, to be done first (C3): GFN-FF.** `devel/methods` contains the (H, B) list of the hydrogen-bond coordination number on the device. It is **on by default** without a cell,
> compiled with nvcc 13.5, and has **never run on an NVIDIA card**. Until the tests have passed there: `-gfnff.dev_hb_alpha_device 0` uses the former path on the host.

## Rules for every task

- Record commit, `git status`, card, driver, compiler, number of runs. Results go into the document of the topic, one line into `AIChangelog.md`; strike the item in `TODO.md`.
- Accuracy: gradient against the CPU at `-scf_threshold 1e-9` within 1e-8 Eh/A; new code also against central differences of the assembled energy.
- Time per MD step, not the number of iterations. Use steps 14 to 44 or more: the start of the program varies by some 100 ms and hides the step below 20 steps.
- `CURCUMA_CHECK_BACKEND=cuda|rocm python3 test_cases/scripts/check_xtb_sycl.py release/curcuma test_cases/structures <mode>` runs the checks made for Intel
  (modes `sp`, `open`, `options`, `periodic`, `md`, `fd`; `check_gfnff_sycl.py` alike). Mode `spin` fails there until the rotation steps are ported. Tried with `sycl` only.
- Full build: plugin ABI 61. A plugin of another ABI is refused.

## NVIDIA (CUDA)

`xtb_gpu_context.cu` is compiled with nvcc 13.5 (sm_86), nothing of these rounds was linked or run. Start with C3.

| | Task | Decision |
|---|---|---|
| C1 | Modes `sp`, `open`, `options`, `periodic`, `md`, `fd` with the defaults; then ctest `xtb_gpu` | no regression by the shared changes |
| C2 | The same modes for `-gpu_pair_kernels on` (change `auto` locally or add the option to `TIGHT`), then ms per MD step on/off at 231, 1410, 2910 atoms and 216 waters with a cell | default for CUDA |
| C3 | **GFN-FF, open**: ctest `gfnff_gpu_tuned_ab` and `ctest -L gfnff_gpu`, then the MD step at 20736 and 41472 atoms with `-gfnff.dev_hb_alpha_device 0` against the default | keep the default on, or off |
| C4 | Port what is behind `USE_SYCL`, in this order, each behind a switch that is off: `pseudoDiagStepOcc64` with W from `fockTimesC`; `fractionalStep` (open shell) and `spinChannelSolve`; `densitySplit`/`densityDelta`; `carryOrbitals`; `deviceHostTerms()` in `xtb_gpu_method.cpp` | keep what shortens the MD step |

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

**R1 and R2 done (Dec 27, 2026, RX 9060 XT gfx1200, `devel/methods` `783c372e`, plugin ABI 60, 🤖 ⚙️, n = 1 per row).** Full `release/` build (rc 0). Modes `sp`, `options`, `open`, `periodic`, `md`, `fd` of
`check_xtb_sycl.py` with `CURCUMA_CHECK_BACKEND=rocm` (strict, no fallback; the card was confirmed running): all rows ok, largest gradient difference to the CPU 1.7e-9 Eh/A (gfn1 173 anion), MD rows
bitwise equal in Epot, FD at most 5.2e-6 Eh/A. `ctest -R "rocm|xtb_gpu|gfnff_gpu"`: 289 selected, 271 passed, 16 skipped (CUDA registrations), 2 failed: `gfnff_rocm_charge_groups` (needs numpy, as before) and
`pbc_xtb_gpu_parity_rocm`. The latter fails in one row only, gfn2 216 waters: virial difference 2.3e-7 Eh against the limit of 1e-7. Cause: the CPU reference now runs the D4 three-body term in FP32 (`6d175751`).
With the CPU on the FP64 loop (`-xtb.fast_cpu_levers eig,ints,reduce`, set temporarily in the test, then removed) the same row gives 1.5e-8 Eh and the test passes. The limit of the test has to be set against the FP32 reference
or the test has to use the FP64 loop; not changed here. R2: gradient of 192 and 648 waters with a cell against the CPU, gfn1 and gfn2: `ritz` (default) at most 2.3e-10 Eh/A, `off` at most 2.4e-10, `raw` 2.0e-3 to 3.9e-3
(documented as diagnostic with a wrong periodic gradient, [ROCM_PBC_PSEUDO_2026-12-02.md](ROCM_PBC_PSEUDO_2026-12-02.md)). So no defect of the default, but the periodic row of `check_xtb_sycl.py` does not reach this switch:
it passes the SYCL option `-scf_pseudo_diag_fp64`, which ROCm ignores. R3 and R4 not started (R3 depends on the gains of C2 and C4).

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
