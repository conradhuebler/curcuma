# M1 PREREG: merge of origin/devel/methods into revgfnff (Dec 22, 2026)

Written after conflict resolution and during the first build, before any measurement (Claude Generated, AI).
Merge branch `merge/devel-into-revgfnff` (worktree `/home/conrad/src/curcuma_branches/merge_devel`), parent 1 = revgfnff
`e0f86ade`, parent 2 = `origin/devel/methods` `0b0c6ce2`. NEW = `release_merge/curcuma` of that worktree (CMake options
of `release_m`, identical option set checked by diff of the cache, FMA contraction on).

## Expectation before measuring

devel's 31 commits change CPU energies of plain gfnff and revgfnff only where (a) the local-inverse row-sum clamp
repairs a build that a guard rejected (ppcg path, `auto` from 500 atoms, or explicit `ppcg`), (b) `static_cn` /
`static_charges` / `pme` are set (all opt-in). The far-field threshold 6.5 was already the CPU value; it changes the GPU
only. Expected: P1 0 energy differences, K1 1950/1950 bitwise.

## Acceptance criteria

- **P1** plain `gfnff`, NEW against devel `p1_devel/release/curcuma` (worktree at `0b0c6ce2`, built Dec 22): runner
  `test_cases/revgfnff_p1/p1_run.py` (`-sp -method gfnff -threads 1`, energy from the `-dump_gradient` header), all
  2837 structures (MOR41 285, GMTKN55 2462, S30L-CI 90). Pass: |dE| <= 1e-8 Eh on every structure; reported: number
  bitwise equal in energy, gradient differences (P1 on HEAD had 7 structures <= 1.7e-17 Eh/A, these may stay).
- **K1** revgfnff modes: `test_cases/revgfnff_q46/q46_k1_bitwise.py`, 975 structures x {`-method revgfnff` (b2),
  `-method gfnff`}, REF = `test_cases/revgfnff_q51/curcuma_release_m` (md5 b7e83126, revgfnff `9c605c99`; the src
  changes up to `e0f86ade` are the opt-in `frag_charge_counterion`, default off). Pass: md5 of the gradient dump equal
  for all 1950 runs; every differing run is listed with |dE|, max |dg| and its cause (a deliberate devel change named in
  its changelog, or a merge accident, which blocks).
- **K2** `ctest -j8` in the CPU build, without GPU-only labels; failures compared with the known list (AlCl3 x5,
  plumbane x2, `cli_simplemd_08_cg_spheres`); every new failure is named. devel's `af380165`/`8b7ba95f` may repair
  `cli_simplemd_08_cg_spheres` and the AlCl3 gfn1/gfn2 tests; that is reported, not assumed.
- **K3** `ctest -L structinv` (CPU side) reported separately.
- **K4** plugin ABI: `CURCUMA_GPU_PLUGIN_ABI_VERSION` = 55, every reader uses the macro (grep), no plugin built.
- Anything added after the first results is marked "post hoc".
