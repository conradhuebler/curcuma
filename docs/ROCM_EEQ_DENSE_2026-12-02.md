# ROCm GFN-FF EEQ: lazy dense matrix, size limit, residual check of the dense solve (Dec 2, 2026)

AI-generated code and measurement (🤖, ⚙️ machine-tested on one RX 9060 XT gfx1200, ROCm 7.2.4); human production
testing pending. Work package P9 (F9, F10) and the F8 item of [ROCM_POTENTIAL_REVIEW_2026-11.md](ROCM_POTENTIAL_REVIEW_2026-11.md),
findings in [ROCM_POTENTIAL_FINDINGS_2026-11.md](ROCM_POTENTIAL_FINDINGS_2026-11.md). Base: branch `feature/rocm-potential`,
HEAD `fa760e1f`, `release/` build; "old" = that build, "new" = the same tree with the changes below. Plugin ABI unchanged (31).

## Changes

- **F10** `cuda/gfnff_soa.h`: `CudaBuffer::alloc`/`ensure` take any integer type; a count above `INT_MAX` throws
  `std::runtime_error` before anything is allocated. Before, a `size_t` N*N was narrowed to `int` and `alloc` returned
  without memory and without an error for N > 46340.
- **F9** `rocm/eeq_solver_hip.hiph`: the N^2 FP64 matrix `d_A` is allocated by `ensureDenseMatrixHip()` on the first solve
  that reads it (dense Cholesky/LU, one-workgroup small solve, projected PCG), not in the constructor. The periodic hybrid
  (host charges), the CPU many-fragment route and the augmented sytrf path never allocate it. `EEQSolverHip(46341)`
  constructs; its dense solves return false (wrapper fallback, counted) with a warning.
- **F8** same file: FP64 residual check of the dense solve, `CURCUMA_ROCM_EEQ_DENSE_CHECK` (0 off, 1 on = default since Dec 2, 2026,
  2 on and every check rejects, test hook). The unfactored lower triangle is copied before `dpotrf` (N^2 doubles extra,
  only with the check on), the right-hand sides before `dpotrs`/`dgetrs`; then R = B - A X (`rocblas_dsymm`) and
  max over columns of |R_c|/|B_c| is compared with 1e-9. A rejected solve is a counted GPU fallback
  ("GFN-FF EEQ: ROCm dense residual check failed, CPU EEQ step", `-gpu_strict true` exits with 3); the wrapper
  (`consumeDenseResidualRejection()`, `qm_methods/gfnff_gpu_method_impl.h`) takes the exact CPU EEQ for that step and
  the cached factor is dropped. The opt-in mixed-precision factor (FP32) is not checked. `CURCUMA_ROCM_EEQ_DENSE_CHECK_LOG=1`
  prints every ratio to stderr.
- CUDA (`cuda/eeq_solver_gpu.cu`): constructor count in `size_t`, `d_A` left empty above 46340 atoms as before, the dense
  entry points return false on an empty or too small `d_A` (`denseMatrixFits`), `consumeDenseResidualRejection()` returns
  false. **Not compiled and not run** (no CUDA toolkit on this machine).
- Test `eeq_rocm_dense_alloc` (`test_cases/unit/test_eeq_rocm_dense_alloc.cpp`, `hipMemGetInfo`): 3/3 pass on the new build.
  It was not run against the old build.

## Measured

Structures: `m231` = `clusters/macrocycle-bgal.conf2` (231 atoms, 2 fragments), `p309` = `large/pep20-peptide.gfnff-min`
(309, 1 fragment), `c482` = p309 plus `clusters/jl22-bgal.xtb-gfnff-opt` shifted 6 A beyond its x extent (482 atoms,
3 fragments; constructed for this test, not in the library). All three take "WP2 dense Cholesky + CPU Schur" in MD.
`-sp` does not reach the device dense EEQ at all (the wrapper reuses the CPU charges of the unchanged geometry).

| check | result |
|---|---|
| old vs new, `-sp -dump_gradient -gpu rocm -gpu_strict true -threads 1`: caffeine, m231, p309, c482, peo201-chain (1410), peo201x2-water1500.gfnff-min (7320) | 6/6 gradient files md5-identical (energy 15 decimals) |
| old vs new check off vs new check on, NVT MD 100 steps (csvr 300 K, seed 42, dt 0.5 fs), m231, p309, c482 | trajectory (without the version string) and md.csv columns 1-14 identical, 3/3 |
| peak VRAM of `-sp` (sysfs `mem_info_vram_used`, 10 ms poll, minus idle), n = 3 alternating, all 3 equal | 1728-H2O box 5184 atoms, hybrid (`-gfnff.gpu_periodic true`): 1913 -> 1707 MB; 7320 atoms: 1581 -> 1171 MB |
| same, MD 4 steps of the 7320-atom system (projected PCG reads `d_A`), n = 2 | 1791 -> 1791 MB (no saving on that path) |
| clean ratio \|B - AX\|/\|B\| (no load, every MD step logged) | <= 9.9e-16 (300 solves, 3 structures) |
| FD gate, m231, 5 atoms x 3, h = 0.005 A, `-gpu rocm` | worst 2.3e-5 Eh/A at gnorm 0.30 Eh/A; the CPU (`-gpu none`) FD gives the same deviation per entry |

Cost of the check (1000-step MD wall time, median of n = 3, check off / on alternating, startup included):

| structure | off | on | difference |
|---|---|---|---|
| m231 | 3.42 s | 3.63 s | +0.20 ms/step (+6 %) |
| p309 | 4.06 s | 4.22 s | +0.16 ms/step (+4 %) |
| c482 | 5.36 s | 5.57 s | +0.21 ms/step (+4 %) |

Effectiveness: MD 500 steps (`-gpu_strict false`), while 3 processes run `scripts/rocsolver_concurrency_check_mt.cpp`
(`check_mt 1000 1` in a loop) on the same GPU. Reference: the same MD alone (two runs with the check off identical, one
with it on identical to them). Runs alternate check on / off.

| | p309, n = 20 + 20 | c482, n = 10 + 10 |
|---|---|---|
| check on: trajectory equal to the reference | 20/20 | 10/10 |
| check on: rejected solves | 110 of 10000 (1.1 %), ratios 1.2e-7 to 7.1e-3 | 87 of 5000 (1.7 %), 1.05e-7 to 5.5e-3 |
| check on: largest accepted ratio | 7.2e-16 | 8.9e-16 |
| check off: trajectory differs from the reference | 19/20, energy up to 9.2e-5 Eh (6 printed decimals) | 10/10, up to 6.5e-4 Eh |
| load processes: wrong `dpotrf` | 392 of 26000 | 254 of 16000 |

The accepted and the rejected ratios are separated by 8 orders of magnitude; the limit 1e-9 lies between them. The check
off runs keep the wrong charges silently (no fallback reported, the NaN/|q| > 50 test does not see them). Hook mode 2:
`-gpu_strict true` exits with code 3 at the first step; without it all 50 steps of a p309 run took the CPU EEQ and the
trajectory equals the plain GPU run (md5).

## Decision and limits

- The form measured here (extra synchronisation, `dsymm`) cost 4-6 % per MD step and stayed off. It was replaced on
  Dec 2, 2026 by a cheaper form (two kernels, ratio read at the existing synchronisation) that is on by default:
  [ROCM_EEQ_CHECK_CHEAP_2026-12-02.md](ROCM_EEQ_CHECK_CHEAP_2026-12-02.md). The cost table above is that of the former form.
- Not tested: CUDA side (not compiled), LU path under load (never taken here), systems below 129 atoms that fall back from
  the small solve to the dense path, the device Schur step `-gfnff.rocm_device_schur true` with the check, more than 3 load
  processes, other GPUs.
