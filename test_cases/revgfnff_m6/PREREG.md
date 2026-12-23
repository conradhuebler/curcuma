# M6 PREREG: merge of origin/devel/methods (27b72cc3, triclinic cells) into revgfnff (Dec 23, 2026)

Written after conflict resolution and during the first build, before any measurement (Claude Generated, AI).
Merge branch `merge/devel-into-revgfnff` (worktree `/home/conrad/src/curcuma_branches/merge_devel`), fast-forwarded to
revgfnff `c0acafba`, then `git merge --no-ff origin/devel/methods` (`27b72cc3`, 25 commits, merge base `0b0c6ce2`).
NEW = `release_merge/curcuma` (CPU, Release, FMA contraction on, the M1 build directory, incremental).

## Expectation before measuring

devel's 25 commits add skewed cells (CellGeometry). For boxes and cell-less input devel reports md5-identical `-sp` (gate
B of stage 0a/1). Expected: P1 energies bitwise on 2837 structures (single points use the set-up path, the M4 change
acts only on reused calculators); K1 1950/1950 bitwise against `revgfnff_q51/curcuma_release_m`.

## Acceptance criteria

- **(a) Build**: `make -j12` exit 0 in `release_merge` (curcuma first, then the full `make` for ctest).
- **(b) P1** plain `gfnff`, NEW against `p1_devel/release/curcuma` rebuilt at `27b72cc3`: `p1_run.py`, `-threads 1`,
  all 2837 structures. Pass: |dE| <= 1e-8 Eh everywhere; reported: energies bitwise equal, gradient text differences
  (the known 7 <= 1.7e-17 Eh/A may stay, every new one is explained).
- **(c) K1** `q46_k1_bitwise.py` 975 x {revgfnff b2, gfnff} against REF `revgfnff_q51/curcuma_release_m` (b7e83126).
  Expected bitwise; note: REF predates M4 (single points, so no M4 effect expected).
- **(d) ctest** `-L "gfnff|structinv" -j12` and `-R "pbc|triclinic|skew|ewald|pme|npt"`; known failures: AlCl3
  uff/uff-d3/qmdff, plumbane uff/uff-d3, `eeq_sytrf_cpu`, `cli_confsearch_05_seed_cold_bias`; any other is new.
- **(e) ABI**: `CURCUMA_GPU_PLUGIN_ABI_VERSION` = 56, every reader uses the macro; CUDA not built.
- Anything added after the first results is marked "post hoc".
