# M2 PREREG (Dec 22, 2026): red ctest gfnff_gpu_eeq_localinv_clamp after the devel merge

Observation (Q59, n = 2 runs): checks 4 and 7 fail; device PCG converges in 7-11 iterations; charges vs GPU diag run 3e-11 / 5e-11 e.

Hypotheses and the observation that refutes each:
- (a) Test problem: an expected log line is missing because its wording/format/verbosity gate differs on revgfnff, while the
  repair itself happens. Refuted if the source of the expected line is identical to devel and its emitting branch is
  reached (or would be reached) but the line is absent, or if the same test also fails on devel itself.
- (b) Real interaction of the devel clamp (k_li_clamp_rowsums / host-build clamp) with revgfnff paths: the clamp does not run
  (repair count 0, localinv not used, host build not taken). Refuted if the clamp provably runs (counter, iteration counts
  equal to devel, build=host in PPCG lines) and only the message text/gate differs.
- (c) Build/environment: wrong binary or plugin. Refuted if the script uses $<TARGET_FILE:curcuma> of release_m_cuda and the
  plugin next to it reports ABI 55, and a manual run with that binary reproduces the failure.
