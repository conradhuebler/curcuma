# Q46 PREREG: merge of origin/feature/gfnff-large-systems into revgfnff

Written Dec 19, 2026, after conflict resolution and before the first build or measurement (Claude Generated, AI).
Merge branch `merge/gfnff-large-systems` (worktree `/home/conrad/src/curcuma_branches/merge_lgfnff`), parent 1 = revgfnff
`ea905d23`, parent 2 = `origin/feature/gfnff-large-systems` `c4592941`. NEW = `release_merge/curcuma` of that worktree,
REF = `test_cases/revgfnff_q37/curcuma_b2` (md5 477e49a0..., built from revgfnff, same CMake options as `release_m`).

## Acceptance criteria (fixed before measuring)

- **K1 revgfnff behaviour unchanged.** 975 structures of `test_cases/revgfnff_q2b_evb/f120_run.structures()` x 2 arms
  (`-method revgfnff` = preset b2, `-method gfnff`), one `-sp` each with `-threads 1 -no_bmt -gfnff.cache_topology false
  -dump_gradient` (runner `f120_run.run_one`); pass = md5 of the gradient dump equal REF vs NEW for all 1950 runs.
  A differing structure is examined: size of the energy and gradient difference, cause, and whether the change is a
  deliberate change of the large-systems branch (named in its docs/changelog) or an accident of the merge. An accident
  blocks the acceptance; a deliberate change with |dE| <= 1e-9 Eh may pass if named in the report.
- **K2 ctest.** `ctest -R "gfnff|cli_gfnff|struct|gpu|unit"` in the CPU build (CURCUMA = NEW): only known failures
  (structinv allyl / formic-acid TS are `known_deviations`; `gfnff_gpu_charge_groups`, `eeq_sytrf_cuda` known report-line
  failures, these two only in a CUDA build); every new test of the large-systems branch present in that selection passes.
- **K3 FD gate.** The finite-difference gradient tests of the assembled surface pass for revgfnff b2 (structinv FD tests
  with revgfnff) and for periodic PME (tests of the branch, e.g. `gfnff_pme*`).
- **K4 CPU vs CUDA.** Only if the CUDA plugin builds: the 16 structures of Q45 (`q45_parity.py`, arm B0), max |dE| <= 1e-11 Eh
  over both frames, plus one periodic PME example of the branch on the GPU vs the CPU (its own test tolerance).
- **K5 `scripts/check_docs.py`**: not more failures than on revgfnff (2 known).
- **K6** (information only): `git log --oneline HEAD..origin/devel/methods | wc -l` reported; devel is not merged.

Not checked by design: ROCm (cannot be built here; only read), multi-GPU, MD trajectories beyond the ctest MD tests.
