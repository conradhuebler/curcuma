# M7 PREREG: merge of origin/devel/methods (12f09780, SYCL backend, CUDA/ROCm SYCL techniques, CPU partitions) into revgfnff (Dec 25, 2026)

Written after conflict resolution and before the first build and measurement (Claude Generated, AI).
Merge branch `merge/devel-into-revgfnff` (worktree `/home/conrad/src/curcuma_branches/merge_devel`), fast-forwarded to
revgfnff `9ddcd929`, then `git merge --no-ff origin/devel/methods` (`12f09780`, 26 commits, merge base `27b72cc3`).
NEW = `release_merge/curcuma` (CPU, Release, FMA contraction on, the M1/M6 build directory, incremental).

## Expectation before measuring

devel's CPU changes: (i) partitions per thread (4 per thread from 4000 atoms and more than one thread, else 1), (ii) D4
compact loop loads the tables after the range test (same values and operations), (iii) opt-in `dev_cpu_recip` (not set).
P1 and K1 run `-threads 1` (one partition), so (i) does not act there; expected P1 2837/2837 and K1 1950/1950 bitwise.
(i) changes the summation order only for >= 4000 atoms with >= 2 threads (devel-side difference, not measured as a gate).

## Acceptance criteria

- **(a) Build**: `make -j12` exit 0 in `release_merge` (curcuma first, then the full `make` for ctest).
- **(b) P1** plain `gfnff`, NEW against `p1_devel/release/curcuma` rebuilt at `12f09780`: `p1_run.py`, `-threads 1`,
  all 2837 structures. Pass: |dE| <= 1e-8 Eh everywhere; reported: energies bitwise equal, gradient text differences
  (the known 7 <= 1.7e-17 Eh/A may stay, every new one is explained).
- **(c) K1** `q46_k1_bitwise.py` 975 x {revgfnff b2, gfnff} against REF `revgfnff_q51/curcuma_release_m` (b7e83126).
  Expected bitwise (single points; H1 reported K1 1950/1950 bitwise after its change, so REF still applies).
- **(d) ctest** `-L "gfnff|structinv" -j12`, plus devel's new tests; known failures: AlCl3 uff/uff-d3/qmdff, plumbane
  uff/uff-d3, `eeq_sytrf_cpu`, `cli_confsearch_05_seed_cold_bias`; any other is new. GPU/SYCL tests skip (counted).
- **(e)** No conflict markers in `src`; `CURCUMA_GPU_PLUGIN_ABI_VERSION` = 57 (devel added the FFWorkspace member
  `m_num_parts` without a raise), every reader uses the macro; CUDA/SYCL not built.
- Post hoc (named now, run after (a)): revgfnff b2 with `-threads 4` on one structure >= 4000 atoms, partitions 4/thread
  vs `-gfnff.dev_ws_parts_per_thread 1`: |dE| <= 1e-9 Eh (summation order only), no crash. Reason: the merge fix of the
  rev per-partition ranges (`m_num_threads` -> `m_num_parts`) is exercised by no other gate.
- Anything added after the first results is marked "post hoc".
