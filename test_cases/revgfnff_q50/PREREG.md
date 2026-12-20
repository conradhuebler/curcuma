# Q50 PREREG: merge of origin/feature/hybrid-qmmm-gfnff into revgfnff

Written Dec 20, 2026, after conflict resolution and before the first build or measurement (Claude Generated, AI).
Merge branch `merge/hybrid-qmmm-gfnff` (worktree `/home/conrad/src/curcuma_branches/merge_hybrid`), parent 1 = revgfnff
`67fd1aa1`, parent 2 = `origin/feature/hybrid-qmmm-gfnff` `dc8ec8e3` (12 commits on the base `2c613e7f`).
NEW = `release_q50/curcuma` of that worktree (CMake options of `release_m`: Release, no external providers, CUDA off);
REF = `/home/conrad/src/curcuma_branches/revgfnff/curcuma/release_m/curcuma` (md5 477e49a06c8d398cd3efd451e046e5a5).

## Changes beyond the textual conflicts, fixed before measuring
- ABI 54 (union of revgfnff 53 and the hybrid numbers 46-48).
- Scoped H-bond factors: the triple list is re-sorted by class after `swapState` (rev corners) and `setParameters`.
- `pair_repulsion` with `topology_mode react` is an error (fragment ids from the set-up topology).
- Scoped H-bond factors with revgfnff: warning that `hb_coop_term`/`hb_qassist` (own components) stay unscaled.
- `REV_GFNFF_TODO.md` entries 22-24 of the branch renumbered 44-46 (revgfnff already has 22 and 24).

## Acceptance criteria
- **K1 revgfnff behaviour unchanged.** `test_cases/revgfnff_q46/q46_k1_bitwise.py --root <revgfnff checkout>`: 975
  structures x {`-method revgfnff` (b2), `-method gfnff`}, md5 of the `-dump_gradient` file REF vs NEW. Pass = 1950/1950
  bitwise. Any differing run is named with |dE|, max |dg| and cause; an accident of the merge blocks the acceptance.
- **K2 ctest.** `ctest -R "gfnff|cli_gfnff|struct|unit|hybrid|xtb"` in `release_q50` (CPU build). Pass = only the known
  failures (7 structure tests AlCl3/plumbane; `cli_gfnff_25` from Q46 if selected) and the new tests of the branch
  (`hybrid_qmff`, `xtb_fragments_pairs`, `gfnff_pair_repulsion`) pass; `gfnff_param_fallbacks` passes.
- **K3 FD gate of the assembled surface.** Central differences (h = 1e-4 A) against `-dump_gradient` with
  `-gfnff.hb_basicity_scale "N:0.5;Nconj:0.15"` and `-gfnff.pair_repulsion` (plus region and scoped factors), 3 structures,
  arms gfnff and revgfnff; pass = max |FD - analytic| <= 1e-6 Eh/A on atoms whose inversion neighbour order is unique
  (the branch documents FD noise of 2.6e-4 Eh/A on amino-N hydrogens from the order flip). Extra invariance check of the
  re-sort fix: `hb_scale_inside = _cross = _outside = s` with a region equals `hb_scale s` (energy within 1e-10 Eh),
  single point and a short revgfnff react MD (corners swapped).
- **K4 GPU.** If the CUDA plugin is built (ABI changed, so one plugin build is allowed): `-gpu cuda` with each new switch
  is a counted fallback (warning line; `-gpu_strict true` stops), and the default revgfnff/gfnff CPU vs CUDA on two
  structures agrees within 1e-11 Eh. If not built: only the fallback message of the CPU binary is reported.
- **K5** `scripts/check_docs.py`: not more errors than on revgfnff (2 known).
- **K6** `gfn2-in-gfnff` and `gfn2-pairs` on the acetic-acid dimer example of the docs/tests: energy equals the
  combination of separate runs (hybrid: E_FF(all) + E_GFN2(region) - E_FF(region); pairs with two molecules: full GFN2),
  gradient FD within 1e-6 Eh/A.

Not checked by design: ROCm, Vulkan, multi-GPU, MD beyond the ctest runs and the K3 react MD, GMTKN55/MOR41 scorecards.
