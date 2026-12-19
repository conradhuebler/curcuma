# ROCm: stream wait after rocSOLVER calls, solver lock, faults under several workers (Dec 2, 2026)

AI-generated code and measurement, machine-run. Work package P3 (S6, S7) of
[ROCM_POTENTIAL_REVIEW_2026-11.md](ROCM_POTENTIAL_REVIEW_2026-11.md); continues
[ROCM_RELIABILITY_2026-11-30.md](ROCM_RELIABILITY_2026-11-30.md). Machine: one RX 9060 XT (gfx1200), ROCm 7.2.4,
Linux 6.18.55, branch `feature/rocm-potential`, HEAD `10716196` plus the uncommitted change described here
("before" binary: the `release/` build of HEAD, copied aside). Every GPU run held `flock /tmp/claude-1000/rocm-gpu.lock`
except inside the concurrency programs themselves; nothing else used the GPU.

## Result in short

- The device-wide waits after rocSOLVER calls are not needed for correctness; a stream wait gives bit-identical
  results (md5 of `-dump_gradient`, 5 cases). It saves no wall time, neither with one worker nor with four
  (sections 5, 6). Switch `-xtb.rocm_stream_sync true`, default off (environment variables until Dec 3, 2026, both switches process-wide).
- rocSOLVER on this card returns wrong results also when the competing work contains no rocSOLVER call at all: one
  solver thread next to three threads that only run `rocblas_dgemm` and copies gave 75 wrong `ssygvd` of 18000 calls.
- Inside curcuma, with 4 workers on the card, 1 in 270 to 1 in 435 FP32 eigensolves fail a residual check (10 to 16 of
  4350 per configuration), with device wait, stream wait and solver lock alike; one worker: 0 of 870. The SCF repairs it in
  most runs (0 of 2175 caffeine energies changed per configuration), but 4 of 144 PR24 structures did not converge
  with 4 workers, 0 of 48 with one.
- A process-wide lock around the rocSOLVER calls (`-xtb.rocm_solver_lock true`) removes the fault between rocSOLVER
  calls (0 of 36000 calls per routine in the library test), not the one caused by other kernels, so it does not make
  `-gpu_workers_per_device > 1` safe. Default off, no automatic switch-on.
- Four workers on one card were slower than one worker for both test sets (section 6).

## 1. Inventory of the device-wide waits (code reading)

Before the change `hipDeviceSynchronize()` stood at the places below. Every kernel, copy and rocBLAS/rocSOLVER call
of an xTB context runs on that context's one stream (`hipStreamCreate` in `XtbHipContext` construction,
`rocblas_set_stream(handle, stream)` in `ensureSolver`; no second stream in `rocm/xtb_hip_context.hip` or its
`.hiph` parts), and the host then reads `info` with a blocking `hipMemcpy`. A wait for that stream therefore covers
everything the host reads; the device-wide wait additionally waits for the streams of other workers of the process.
Classification: caution, not needed for correctness.

| Place (function, file) | When | Calls |
|---|---|---|
| `eigensolveFp64`, `rocm/xtb_hip_context.hip` | every full FP64 eigensolve of the resident loop (not after a pseudo step) | one per such SCF iteration |
| `eigensolveFp32`, same file | every full FP32 eigensolve | one per such SCF iteration |
| `computeIntegrals` (dpotrf of S), same file | once per geometry | 1 per SCF |
| `XtbHipContext::solveGeneralized`, same file | host-driven loop (resident loop off or refused) | one per SCF iteration there |
| `spDownloadCholesky`, `rocm/xtb_hip_sparse_impl.hiph` | screened storage, host copy of L | at most once per geometry |
| `setGfnffFixModeHip`, `ff_methods/rocm/gfnff_rocm.hip` | change of the fixed-point mode (normally once per process) | kept: the device symbol is read by kernels of every stream |
| `FFWorkspaceHip::downloadHBondEnergies`, same file | opt-in hydrogen-bond energy log | kept: the triple kernel runs on a worker stream of the workspace |

Counted with `CURCUMA_ROCM_EIG_CHECK=1` (section 4): caffeine gfn2 `-sp` makes 2 full FP32 eigensolves and 0 full FP64
eigensolves (the FP64 steps are pseudo steps), so it had 3 device-wide waits per SCF. The GFN-FF step has no device-wide
wait in the default path; `-xtb.rocm_stream_sync` does not touch GFN-FF.

rocSOLVER call sites now inside `RocmSolverLock` regions: `factorDLc`, `cholFp64` (dpotrf), `linvFp64` (dtrtri),
`eigensolveFp64` (dsygvd or dsygst/dsyevd), `eigensolveFp32` (ssygvd or ssygst/ssyevd), `computeIntegrals` (dpotrf), the
pseudo step (`pseudo_blas::potrf`, also in `xtb_hip_ozaki_impl.hiph`), the D4 EEQ (dgetrf/dgetrs and the response
dgetrs), `solveGeneralized` (dsygvd), `xtb_hip_hostloop_impl.hiph` (dpotrf/dpotri), `xtb_hip_periodic_host.hiph` (dpotrf),
`xtb_hip_sparse_impl.hiph` (dpotrf); GFN-FF EEQ in `ff_methods/rocm/eeq_solver_hip.hiph`: `mixedFactorHip` (spotrf),
`mixedSolveRefineHip` (spotrs), dense factor (dpotrf, LU fallback dgetrf), dense solve (dpotrs/dgetrs), `sytrf` path
(dsytrf). A region ends with `hipStreamSynchronize(stream)` before the mutex is released.

## 2. Switches (environment variables until Dec 3, 2026, now PARAMs; the EIG_CHECK diagnostic stays an environment variable)

| Switch | Effect | Default |
|---|---|---|
| `-xtb.rocm_stream_sync true` | `hipStreamSynchronize(stream)` instead of `hipDeviceSynchronize()` at the five SQM places of section 1 | off |
| `-xtb.rocm_solver_lock true` or `-gfnff.rocm_solver_lock true` | process-wide recursive mutex around every rocSOLVER region (SQM and GFN-FF EEQ) | off |
| `CURCUMA_ROCM_EIG_CHECK=1` | diagnostic: residual max_ij abs((F C)_ij - eps_j (S C)_ij) / max(1, max abs(F)) after every default-branch `sygvd`/`ssygvd`, binned per process, printed to stderr at exit | off |

Code: `src/core/energy_calculators/qm_methods/rocm/rocm_solver_guard.h` (shared by the xTB context and the EEQ
solver, both in `libcurcuma_rocm.so`, so the mutex is one per process). Plugin ABI unchanged (31).

## 3. Library level: which concurrent work triggers the fault

Program: `scripts/rocsolver_concurrency_check_mt.cpp` extended by four modes (the extended copy is
`rocsolver_concurrency_check_mt2.cpp` in `scripts/`, same matrices n = 66, `srand(7)`, same criteria: `dpotrf`
max abs(L L^T - B) > 1e-10, `dsygvd` residual > 1e-8, `ssygvd` residual > 1e-5). `pin`: host buffers from
`hipHostMalloc` instead of pageable memory. `lock`: a mutex around [rocSOLVER call + `hipStreamSynchronize`], as
`-xtb.rocm_solver_lock`. `bg`: thread 0 runs the solver loop alone, threads 1 to 3 run only `rocblas_dgemm`
(n = 256, 4 per loop) plus host-device copies on their own streams until thread 0 ends. Every iteration also reads the
uploaded B back and compares it bitwise (copy check).

    hipcc -O2 --offload-arch=gfx1200 -std=c++17 -o check_mt2 rocsolver_concurrency_check_mt2.cpp -lrocsolver -lrocblas -lpthread
    check_mt2 <iterations per solver thread> 4 <pin> <lock> <bg>

| Condition | Command | Calls per routine | potrf wrong | dsygvd wrong | ssygvd wrong | Copy check wrong |
|---|---|---|---|---|---|---|
| 4 solver threads (C2 of Nov 30) | `3000 4 0 0 0`, n = 1 | 12000 | 28 (2.3e-3, CI 1.6e-3..3.4e-3) | 23 (1.9e-3) | 42 (3.5e-3) | 0 |
| same, pinned host memory | `3000 4 1 0 0`, n = 1 | 12000 | 13 (1.1e-3, CI 5.8e-4..1.9e-3) | 20 (1.7e-3) | 20 (1.7e-3) | 0 |
| 4 solver threads, lock | `3000 4 0 1 0`, n = 3 | 36000 | 0 (CI 0..1.0e-4) | 0 (0..1.0e-4) | 0 (0..1.0e-4) | 0 |
| 1 solver thread + 3 GEMM threads | `12000 4 0 0 1` and 2 x `3000 4 0 0 1` | 18000 | 1 (5.6e-5, CI 1.4e-6..3.1e-4) | 5 (2.8e-4, CI 9.0e-5..6.5e-4) | 75 (4.2e-3, CI 3.3e-3..5.2e-3) | 0 |

CI: Clopper-Pearson 95 %. Largest deviation per routine in the faulty conditions 5.9e-5 to 9.4e-4; with the lock
the maxima are those of one thread (1.8e-15, 2.2e-15, 8.5e-7). The pinned run with the GEMM load (`12000 4 1 0 1`) was
stopped unfinished and is not counted.

Reading: the uploaded matrices arrive intact (0 copy faults in every condition), pinned memory does not remove the
fault, and a second rocSOLVER call is not required: rocBLAS GEMMs on other streams of the process suffice, most for
`ssygvd`. Serialising the rocSOLVER calls against each other removes the fault between them (0 of 36000) but cannot
remove the one caused by other kernels.


## 4. curcuma level: 4 workers on one card

Input: `test_cases/structures/medium/caffeine.opt.xyz` plus 144 copies with every coordinate displaced uniformly in
[-0.02, 0.02] A (`random.seed(20261130)`, the geometry set of ROCM_RELIABILITY_2026-11-30), as one multi-XYZ file of
145 frames, which `-sp` evaluates as a batch (`executeSinglePointBatch`, `src/main.cpp`):

    curcuma -sp caffeine145.xyz -method gfn2 -scf_threshold 1e-9 -no_bmt -noprogress true -gpu rocm -gpu_strict true \
            -threads 4 -gpu_workers_per_device 4        (4 workers, pool active, the pool warning is printed)
            -threads 4                                   (4 workers, no pool flag: they share device 0, no warning)
            -threads 1                                   (one worker, reference)

CPU reference: the same batch with `-gpu none -threads 8`. The batch prints energies with 8 decimals, so the energy
comparison resolves 1e-8 Eh, not the 1e-10 of the Nov 30 campaign. Configurations alternated batch by batch.

Campaign 1 (energies only, 40 batches per configuration):

| Configuration | Runs | Energies different from CPU (printed digits) | 95 % upper bound | Batch wall, median (range) |
|---|---|---|---|---|
| 1 worker (n = 1 batch each, SS=0 and SS=1) | 145 + 145 | 0 | | 6.1 s, 6.2 s |
| 4 workers, device wait (SS=0) | 5800 | 0 | 6.4e-4 | 7.0 s (6.8..7.2) |
| 4 workers, stream wait (SS=1) | 5800 | 0 | 6.4e-4 | 7.0 s (6.7..7.2) |
| 4 workers, stream wait + lock | 5800 | 0 | 6.4e-4 | 6.8 s (6.6..6.9) |

GPU and CPU energies agree in all printed digits (largest difference 0).

Campaign 2 (`CURCUMA_ROCM_EIG_CHECK=1`, 15 batches per configuration, 3 batches with one worker). Per caffeine SCF
the check sees 2 FP32 `ssygvd` calls and no FP64 `sygvd` call. Threshold for "wrong": residual > 1e-4 (one worker:
largest residual 7.0e-7 in 870 calls, all above 1e-8, so the limit sits 140x above the FP32 rounding level).

| Configuration | Checked ssygvd calls | Residual > 1e-6 | Residual > 1e-4 (rate, CI 95 %) | Largest residual | Energies different from CPU |
|---|---|---|---|---|---|
| 1 worker (SS=1) | 870 | 0 | 0 (0..4.2e-3) | 7.0e-7 | 0 of 435 |
| 4 workers, device wait | 4350 | 14 | 14 (3.2e-3, 1.8e-3..5.4e-3) | 4.4e-3 | 0 of 2175 |
| 4 workers, stream wait | 4350 | 15 | 13 (3.0e-3, 1.6e-3..5.1e-3) | 5.5e-3 | 0 of 2175 |
| 4 workers, stream wait + lock | 4350 | 10 | 10 (2.3e-3, 1.1e-3..4.2e-3) | 6.9e-3 | 0 of 2175 |
| 4 workers, no pool flag (`-threads 4`) | 4350 | 16 | 16 (3.7e-3, 2.1e-3..6.0e-3) | 5.4e-3 | 0 of 2175 |

The intervals of the four 4-worker rows overlap; the lock does not change the rate within what 4350 calls resolve.
A wrong eigensolve in the FP32 phase is followed by further SCF iterations, which is why no caffeine energy changed.

PR24 (120 atoms, `test_cases/MOR41-testset/PR24/mol.xyz` plus 15 copies displaced as above, `random.seed(20261202)`),
16 frames per batch, 3 batches per configuration, without the check:

| Configuration | Batches with a failed structure | Structures failed | Batch wall, median (range) |
|---|---|---|---|
| 1 worker | 0 of 3 | 0 of 48 | 8.88 s (8.87..8.89) |
| 4 workers, device wait | 2 of 3 | 2 of 48 | 17.5 s (16.0..19.5) |
| 4 workers, stream wait | 0 of 3 | 0 of 48 | 17.0 s (14.2..18.6) |
| 4 workers, stream wait + lock | 2 of 3 | 2 of 48 | 12.8 s (11.6..17.5) |

Each failure is frame 4: "native SCF did not converge within 151 iterations" (last max abs(dq) 1.1e-4, 1.0e-6,
8.5e-8); the same frame converges in every 1-worker batch. All other frames gave the printed energies of the 1-worker
batch. Together: 4 of 144 structures failed with 4 workers (2.8e-2, CI 7.6e-3..7.0e-2), 0 of 48 with one (CI 0..7.4e-2).
That the eigensolver faults cause these failures is likely (same symptom class, no failure without concurrency) but
was not shown directly for PR24 (the check was off in these batches).


## 5. One worker: wall time with device wait (SS=0) and stream wait (SS=1)

Whole-process wall time, `-gpu rocm -gpu_strict true -no_bmt -threads 10`, input copied into a fresh directory per run,
the two settings alternating (rep 1: SS=0 then SS=1, rep 2 reversed, rep 3 as rep 1), n = 3 each. `-sp` with
`-dump_gradient`; `-md` with `-dt 1` and `-MaxTime` as given; GFN-FF ms per step = (t120 - t20) / 100.

| Case | Atoms | SS=0 median (range) | SS=1 median (range) | Gradient md5 (3 + 3 runs) |
|---|---|---|---|---|
| `-sp` PR24 gfn2 | 120 | 1.70 s (1.66..1.70) | 1.69 s (1.67..1.69) | 1 distinct |
| `-sp` peo201-chain gfn2 | 1410 | 4.90 s (4.83..4.93) | 4.83 s (4.82..4.83) | 1 distinct |
| `-sp` peo201-water500 gfn2 | 2910 | 18.71 s (18.70..18.76) | 18.72 s (18.71..18.73) | 1 distinct |
| `-md` PR24 gfn2, 50 steps | 120 | 17.19 s (15.91..17.46) | 16.47 s (16.20..17.07) | |
| `-md` peo201-chain gfn2, 10 steps | 1410 | 32.78 s (32.67..32.86) | 32.58 s (32.56..32.76) | |
| `-md` peo201-chain gfnff | 1410 | 5.21 ms/step (4.81..5.22) | 4.95 ms/step (4.76..5.27) | |
| `-md` peo201x2-water1500.gfnff-min gfnff | 7320 | 30.19 ms/step (30.13..31.01) | 30.28 ms/step (30.22..30.91) | |

Every difference lies inside the spread of the other setting. With one worker there is no other stream to wait for,
so this is the expected outcome; for GFN-FF the switch changes no code path (section 1), its rows are a control.
water500 gfn2 `-md` was not run (time budget). Four workers (section 4, caffeine): batch wall 7.0 s (device wait) and
7.0 s (stream wait), 40 batches each.

## 6. Throughput: one worker against four

| Batch | 1 worker | 4 workers, device wait | 4 workers, stream wait | 4 workers, stream wait + lock |
|---|---|---|---|---|
| caffeine145 (campaign 1, 40 batches; 1 worker n = 2) | 6.1 / 6.2 s | 7.0 s | 7.0 s | 6.8 s |
| caffeine145 (campaign 2 timing rows, n = 3) | 6.15 s (6.15..6.19) | | | 6.81 s (6.71..6.88) |
| PR24 x 16 (n = 3) | 8.88 s (8.87..8.89) | 17.5 s (16.0..19.5) | 17.0 s (14.2..18.6) | 12.8 s (11.6..17.5) |

The batch line reports for caffeine145 with 4 workers e.g. "5.83 s wall (19.84 s summed task time)": the per-structure
time grows about fourfold, so the workers run one after the other on the device. The lock costs no throughput here
(12.8 s against 17.0 s for PR24, n = 3 with wide ranges; 6.8 against 7.0 s for caffeine). For both sizes one worker is
faster than four; where the serialisation comes from (blocking `hipMemcpy` on the null stream, finding S7, or the
device itself) was not measured.


## 7. Acceptance

Bitwise, former path: md5 of `-dump_gradient` (`-sp ... -gpu rocm -gpu_strict true -no_bmt -threads 10`, fresh
directory per run) for the HEAD build ("before") and the new build with SS=0, SS=1 and SS=1 + lock:

| Case | before | SS=0 | SS=1 | SS=1 + lock |
|---|---|---|---|---|
| caffeine gfn1 | `6e475152917d` | same | same | same |
| PR24 gfn2 | `0feb31761d1f` | same | same | same |
| peo201-chain gfn2 | `4c4115969539` | same | same | same |
| urea-water-cluster197 gfnff | `12834c60958d` | same | same | same |
| peo201-chain gfnff | `857ae2f5172b` | same | same | same |

The SS=0/SS=1 runs of section 5 give one md5 per case as well (PR24, peo201-chain, peo201-water500 gfn2, 6 runs
each). Whether the 197-atom GFN-FF run takes the dense device EEQ (and so a locked region) was not read from its log.

FD gate (PR24 gfn2, SS=1 + lock, `-scf_threshold 1e-10`, h = 0.005 A, central differences of the `-dump_gradient`
energies, atoms 0, 24, 48, 72, 119 x 3): max abs(analytic - FD) = 2.47e-5 Eh/A over 15 components, the size of the
truncation residual of the earlier gates on PR24 (2.38e-5, ROCM_DENSITY_2026-11-30.md section 6).

ctest (`release/`, final build, `ctest -R "rocm|xtb|sqm|scf|gfnff|eeq" -j1`): 409 of 415 passed, 2 disabled. Failed:
`gfnff_rocm_charge_groups`, `cli_sqm_16_scf_criterion_xtb` (both expected beforehand) and the four CPU tests
`gfnff_charge_groups`, `gfnff_cn_zero_guard`, `gfnff_xb_gradient_fd`, `gfnff_order_invariance`, which need numpy; run
directly with a Python that has numpy (`test_cases/scripts/check_*.py release/curcuma <repo>`) all four pass (exit 0).

## 8. Not measured, limits

- One card, one ROCm version, two molecule sizes for the curcuma-level fault rate (caffeine for the check, PR24
  without it). The check covers only the default `sygvd`/`ssygvd` branch, not `potrf`, the pseudo step or the cached
  factor; caffeine SCFs reach no full FP64 eigensolve, so FP64 `sygvd` under 4 workers has no count.
- Energies in the batch are printed with 8 decimals; differences below 1e-8 Eh are not resolved.
- The PR24 failures are n = 4 events; their link to the eigensolver faults is inferred, not shown.
- `-threads N` without `-gpu_workers_per_device`/`-gpu_devices` on one GPU runs N workers on the device without the
  pool, so the pool warning does not appear (row "no pool flag" in section 4); nothing in the code warns there.
- Not run: confsearch, `-opt` batches and Hessian workers with several workers, GFN-FF with several workers, open shell,
  periodic cells, the host-driven loop (`solveGeneralized`), screened storage (`spDownloadCholesky`).
- Not compiled: CUDA (`rocm_solver_guard.h` and every changed file are ROCm-only; `gpu_device_pool.cpp` is shared and
  changed only in the warning text).
- Where the serialisation of four workers comes from (section 6) was not profiled.

