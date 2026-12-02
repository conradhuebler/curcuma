# ROCm GFN-FF EEQ: cheap form of the dense residual check (Dec 2, 2026)

AI-generated code and measurement (🤖, ⚙️ machine-tested on one RX 9060 XT gfx1200, ROCm 7.2.4); human production
testing pending. Follows the F8 item of [ROCM_EEQ_DENSE_2026-12-02.md](ROCM_EEQ_DENSE_2026-12-02.md). Base: branch
`feature/rocm-potential`, HEAD `438e2779`, built in a separate build directory; "base" = that tree, "new" = the same tree
with the change below and the deletion of the D4 type-table stage (K4). Plugin ABI unchanged (31).

## Change

`rocm/eeq_solver_hip.hiph`, `CURCUMA_ROCM_EEQ_DENSE_CHECK=1`:

- Before: after `dpotrs`/`dgetrs` a D2D copy of B, `rocblas_dsymm` (R = B - A X), a ratio kernel per column, a D2H copy
  and an extra `hipStreamSynchronize`, then the host decided.
- Now: two kernels, `k_dense_residual_rows_hip` (one 64-thread workgroup per row, the stored lower triangle read
  once for up to 4 right-hand sides, r^2 and b^2 per row) and `k_dense_residual_final_hip` (one workgroup, sums per
  column in a fixed order, writes max_c |r_c|^2/|b_c|^2), then an asynchronous 8-byte copy into pinned memory. A
  one-kernel form with a last-workgroup reduction took 30-44 us at N = 482 in a micro benchmark, the pair 18-24 us. The host reads the value after
  the synchronisation that already follows the solve: the charge download (host Schur route) or the Schur sum
  download (device Schur route). No extra synchronisation, no rocBLAS call.
- Unchanged: limit 1e-9 on max_c |B_c - A X_c| / |B_c|, the unfactored lower triangle copied before `dpotrf`, the
  mixed-precision factor not checked, a rejected solve drops the cached factor and is a counted GPU fallback with the
  CPU EEQ for that step (`-gpu_strict true` exits with 3), hook mode 2 and `CURCUMA_ROCM_EEQ_DENSE_CHECK_LOG=1`.
- Default: `CURCUMA_ROCM_EEQ_DENSE_CHECK` is 1 (on) since this change; `0` switches it off.

Structures as in ROCM_EEQ_DENSE_2026-12-02.md: `m231` (231 atoms), `p309` (309), `c482` (482). MD: NVT, csvr 300 K,
seed 42, dt 0.5 fs, `-gpu rocm -threads 4 -no_bmt`.

## Bitwise identity

| check | n | result |
|---|---|---|
| ISA of `gfnff_rocm.hip` (with the included solver), `hipcc --cuda-device-only -S -O2`, gfx1200, base vs new | 1 | 156 kernels identical; new `k_dense_residual_rows_hip`, `k_dense_residual_final_hip`; former `k_dense_residual_ratio_hip` and the 4 K4 kernels removed |
| `-sp -dump_gradient -gpu_strict true -threads 10`, md5 of the gradient file, base vs new: urea-water-cluster197, peo201-chain (1410), urea400-water1000 (6200), peo201x2-water1500.gfnff-min (7320), MOR41 PR24, m231, p309, c482 | 8 | 8/8 identical |
| MD 100 steps, trajectory (without version string) and md.csv columns 1-14: base (check off) vs new with `=0` vs new with `=1` vs new default | 3 structures | identical, 3/3 |
| hook mode 2, p309, 50 steps | 1 each | `-gpu_strict true`: exit 3 at step 1; `false`: 50/50 steps CPU EEQ, trajectory equal to the plain run |

## Cost

GPU time added per MD step (rocprofv3 kernel and copy trace, 100 steps, check on minus off, n = 1 per cell):

| structure | `k_dense_residual_rows_hip` | `k_dense_residual_final_hip` | extra D2D copies | sum per step |
|---|---|---|---|---|
| m231 | 7.8 us | 4.3 us | 3.3 us | about 15 us |
| p309 | 7.8 us | 3.6 us | 1.9 us | about 13 us |
| c482 | 15.6 us | 6.0 us | 3.3 us | about 25 us |

Wall time of 1000-step MD (startup included), check off / on alternating, n = 3 each, median (range):

| structure | off | on | on - off |
|---|---|---|---|
| m231 | 3.477 s (2.904-3.484) | 3.467 s (3.464-3.529) | -0.010 s |
| p309 | 4.068 s (4.053-4.090) | 4.050 s (4.036-4.077) | -0.017 s |
| c482 | 5.394 s (5.381-5.396) | 5.364 s (5.361-5.372) | -0.030 s |

The wall-time difference is below its resolution (about 0.03 ms per step) and of the wrong sign; the kernel trace
bounds the cost at 13-25 us per step, 0.5-0.7 % of the step time (2.2, 2.8, 4.1 ms per step from 1000- minus 10-step
runs). The former form cost +0.16 to +0.21 ms per step in the same measurement.

## Effectiveness under load

As in ROCM_EEQ_DENSE_2026-12-02.md: MD 500 steps, `-gpu_strict false`, 3 processes `check_mt 1000 1`
(`scripts/rocsolver_concurrency_check_mt.cpp`) in a loop on the same GPU, runs alternate check on / off; reference: the
same MD alone (two runs off identical, one run on identical to them).

| | p309, n = 10 + 10 | c482, n = 10 + 10 |
|---|---|---|
| check on: trajectory equal to the reference | 10/10 | 10/10 |
| check on: rejected solves | 54 of 5000, ratios 3.8e-7 to 6.6e-3 | 98 of 5000, 4.1e-7 to 5.4e-3 |
| check on: largest accepted ratio | 7.0e-16 | 6.2e-16 |
| check off: trajectory differs from the reference | 10/10, energy up to 2.6e-4 Eh | 10/10, up to 7.2e-4 Eh |

FD gate (m231, 5 atoms x 3, h = 0.005 A, `-sp -gpu rocm`, check on): worst 2.33e-5 Eh/A, the value of the earlier
measurement (the CPU gives the same deviation per entry); `-sp` does not reach the device dense EEQ.

## Not tested

- CUDA: unchanged, nothing in `cuda/` touched.
- The device Schur route (`-gfnff.rocm_device_schur`) with the check reads the value after the Schur sum download;
  which of the two routes the MD runs above took was not recorded.
- LU path, more than 4 right-hand sides (second pass of `k_dense_residual_rows_hip`), other GPUs, more than 3 load
  processes; the full `ctest -R "rocm|gfnff|eeq"` set (the test executables did not fit into the build directory).
