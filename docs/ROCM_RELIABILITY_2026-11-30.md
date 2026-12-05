# ROCm reliability under concurrent GPU use: rocSOLVER, cached Cholesky factor (Nov 30, 2026)

AI-generated measurement, machine-run. Work package P3 of [ROCM_POTENTIAL_REVIEW_2026-11.md](ROCM_POTENTIAL_REVIEW_2026-11.md).
Machine: one RX 9060 XT (gfx1200), ROCm 7.2.4, Linux 6.18.55, `release/curcuma` of Nov 30, 2026 12:41 (branch
`feature/rocm-potential`, HEAD `096f3687`, clean tree). No source file changed. Earlier figures:
[ROCM_PARITY_N.md](ROCM_PARITY_N.md), [ROCM_GFN_POTENTIAL_2026-10-14.md](ROCM_GFN_POTENTIAL_2026-10-14.md).
All runs ran inside `flock /tmp/claude-1000/rocm-gpu.lock`; nothing else used the GPU.

## Question

Does rocSOLVER return wrong results when several processes, or several threads with their own stream and handle in
one process, use the GPU, and is the cached Cholesky factor with probe (`-xtb.rocm_cached_cholesky true
-xtb.rocm_explicit_linv true`) more or less reliable than the default `sygvd` path?

## Method

Part 1, library level. `scripts/rocsolver_concurrency_check.cpp` checks `dpotrf` and `dsygvd` (n = 66, fixed
matrices, one iteration = one call of each routine) and has no thread mode. A copy with the same matrices and criteria
was used: `check_mt <iterations per thread> <threads>`; every thread owns a `hipStream_t` and a `rocblas_handle`
(`rocblas_set_stream`), and each iteration also calls `rocsolver_ssygvd`. Criteria: `dpotrf` max |L L^T - B| > 1e-10,
`dsygvd` generalized residual > 1e-8, `ssygvd` residual (checked in double on the float result) > 1e-5. The solo
maxima are 1.8e-15, 2.2e-15 and 8.5e-7, so the `ssygvd` limit sits 12x above rounding.

    hipcc -O2 --offload-arch=gfx1200 -std=c++17 -o check_mt check_mt.cpp -lrocsolver -lrocblas -lpthread
    C0: check_mt 12000 1                      (one process, one thread)
    C1: 4 x  check_mt 3000 1  at the same time (4 processes)
    C2: check_mt 3000 4                       (one process, 4 threads, own stream and handle each)

Each condition 12000 calls per routine, repeated 3 times (n = 3), repetitions interleaved C2, C1, C0.

Part 2, curcuma level. 145 geometries: `test_cases/structures/medium/caffeine.opt.xyz` (g000, unchanged) plus 144
copies with every coordinate displaced uniformly in [-0.02, 0.02] A (`random.seed(20261130)`). The geometries of
the Oct 2026 campaign were not available, so these are equivalent, not identical. Run:

    curcuma -sp gNNN.xyz -method gfn2 -gpu rocm -gpu_strict true -scf_threshold 1e-9 -no_bmt -threads 1 \
            -verbosity 1 -dump_gradient gNNN.grad [-xtb.rocm_cached_cholesky true -xtb.rocm_explicit_linv true]

`-dump_gradient` is added because the printed `-sp` energy has 8 decimals, too coarse for 1e-10; it writes the
energy with 15 decimals and also computes the gradient. Reference: one process alone, twice. Campaign: 4 processes at
the same time, each running the 145 geometries 4 times in its own directory, plus a fifth process (caffeine gfn2
`-sp -verbosity 0` in a loop, default path) as load. The switch reaches the code: `-verbosity 3` prints "ROCm solver:
cached-Cholesky with explicit L^-1 (trmm/syevd/trmm) eigensolve". The `factorCheck` probe has no counter; its only
output is the warning "failed the L L^T v = S v probe and it was recomputed" (and the sygvd fallback notice). Counted
per run: |E - E_ref| > 1e-10 Eh, nonzero exit, and log lines matching `factor|retry|recompute|fallback|sygvd`.
Evaluation: `python3 -I` over the per-run lines (geometry, energy, wall time, exit code, log hits).

Part 3: P-A with one process, 145 geometries, 2 passes.

## Results

### Part 1: rocSOLVER standalone (3 repetitions of 12000 calls per routine and condition)

| Condition | Routine | Calls | Wrong | Rate | Upper 95 % | Largest deviation |
|---|---|---|---|---|---|---|
| C0 one process | dpotrf | 36000 | 0 | 0 | 8.3e-5 | 1.8e-15 |
| | dsygvd | 36000 | 0 | 0 | 8.3e-5 | 2.2e-15 |
| | ssygvd | 36000 | 0 | 0 | 8.3e-5 | 8.5e-7 |
| C1 4 processes | dpotrf | 36000 | 24 | 6.7e-4 | | 4.8e-4 |
| | dsygvd | 36000 | 33 | 9.2e-4 | | 7.6e-4 |
| | ssygvd | 36000 | 51 | 1.4e-3 | | 9.4e-4 |
| C2 1 process, 4 threads | dpotrf | 36000 | 33 | 9.2e-4 | | 7.3e-4 |
| | dsygvd | 36000 | 30 | 8.3e-4 | | 7.6e-4 |
| | ssygvd | 36000 | 99 | 2.8e-3 | | 9.4e-4 |

Upper 95 % is 3/N for the zero rows. Wrong per repetition (potrf, dsygvd, ssygvd; 12000 calls each):

| Repetition | C1 | C2 |
|---|---|---|
| 1 | 7, 7, 10 | 4, 6, 25 |
| 2 | 7, 16, 29 | 12, 10, 30 |
| 3 | 10, 10, 12 | 17, 14, 44 |

Earlier figure (one process 0 of 12000, four processes potrf 6 and sygvd 8 of 12000): C1 gives 7 to 10 potrf and 7 to
16 dsygvd per 12000, the same order. Wall time per condition: C0 88 s, C1 118 s, C2 120 s.

### Part 2: curcuma, 4 concurrent processes plus one load process

Reference: 145 energies, two solo passes, all 145 strings identical to 15 decimals, 0 failed runs.

| Path | Runs | Energy off by > 1e-10 Eh | Rate | Upper 95 % | Largest |dE| | Aborts | Probe/retry/fallback lines | Median wall |
|---|---|---|---|---|---|---|---|---|
| P-A default (`sygvd`) | 2320 | 0 | 0 | 1.3e-3 | 1.4e-14 | 0 | 0 | 1463 ms |
| P-B cached factor + L^-1 | 2320 | 0 | 0 | 1.3e-3 | 4.3e-14 | 0 | 0 | 1395 ms |

Solo reference median wall time: 1336 ms. The load process completed 592 (P-A) and 575 (P-B) runs.
P-A energies that differ from the solo reference at all: 4 of 2320 (largest 1.4e-14 Eh, the size class named in
ROCM_PARITY_N). For P-B the comparison with the `sygvd` reference is not a fault count: 1936 of 2320 energies differ
from it by at most 4.3e-14 Eh because the cached-factor solve is a different algorithm. A solo P-B reference was not
run, so P-B has no bitwise fault count.

### Part 3: P-A, one process, no competitor

| Path | Runs | Energy off by > 1e-10 Eh | Differs from reference at all | Upper 95 % | Aborts |
|---|---|---|---|---|---|
| P-A, 1 process | 290 | 0 | 0 | 1.0e-2 | 0 |

## Conclusion

Wrong rocSOLVER results occur at about 1e-3 per call with four processes (C1) and equally with four threads of one
process that each own a stream and a handle (C2), for `dpotrf`, `dsygvd` and `ssygvd`, and not at all with one thread
(0 of 36000 per routine), so the fault hits streams of one process. In curcuma, 2320 runs per path under this load
gave 0 energies off by more than 1e-10 Eh for both the default `sygvd` path and the cached factor with probe (upper
95 % bound 1.3e-3 per run each; the Oct 2026 rate of 7e-4 predicts about 2 events, so 0 is not a contradiction), and
the probe never fired. The cached path with probe is therefore equal to `sygvd` within what this campaign resolves,
neither better nor worse, and the probe covers only the factor and L^-1, not the later `syevd` and `trmm` steps.

## Not measured, limits

- Part 2 has 2320 runs per path, not the 8700 asked for (about 4 passes instead of 15, time budget); the
  statement for P-A and P-B is an upper bound only. n = 1 campaign per path.
- Energy resolution required `-dump_gradient`, so the Part 2 runs include the gradient, unlike plain `-sp`.
- No solo P-B reference run, no fault-injection run (`CURCUMA_ROCM_FAIL_LINV`) to show the probe warning appears, no count of probe
  passes (no counter exists).
- Geometries are equivalent to, not identical with, those of the Oct 2026 campaign; one card, one ROCm version, one
  system size (caffeine, n = 66 in Part 1).
- Part 1 `ssygvd` limit (1e-5) is an own choice; the other two follow the original program.
- No default changed. The thread program of Part 1 is `scripts/rocsolver_concurrency_check_mt.cpp` (build as in the
  head of `scripts/rocsolver_concurrency_check.cpp`); the Part 2 driver scripts were not kept in the repository.
