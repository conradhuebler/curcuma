# Merge of origin/devel/methods (triclinic cells) into revgfnff (M6, Dec 23, 2026)

AI-generated (Claude), machine-tested only (CPU); human review of the merge pending. Operator order: "merge remote
devel/methods in den aktuellen stand von revgfnff". Not pushed.

- Worktree `/home/conrad/src/curcuma_branches/merge_devel`, branch `merge/devel-into-revgfnff`: `git merge --ff-only
  revgfnff` (`94a50381` -> `c0acafba`), then `git merge --no-ff origin/devel/methods` (`27b72cc3`, 25 commits since the M1
  merge base `0b0c6ce2`: GFN-FF in skewed cells, stages 0-6). After the merge `git log HEAD..origin/devel/methods` is empty.
- Conflict files: the 9 predicted by `git merge-tree` (n = 9), no other.
- Preregistration: `test_cases/revgfnff_m6/PREREG.md` (written before the first measurement).
- Build: CPU `release_merge/` (Release, FMA on, M1 directory, incremental), `make -j12` all targets exit 0, no compile
  error; binary md5 `26d5b42da8842814ed59ec63d4602843`. Not built: CUDA, ROCm, Vulkan.

## Conflict resolution

| File | Resolution |
|---|---|
| `gpu_plugin_abi.h` | revgfnff 55 kept, devel 49 (CellGeometry members) as its own block; new number **56** (union). |
| `gfnff_method.cpp` (9 hunks) | devel renamed `m_cell_bohr_ortho` (OrthoCell) to `m_cell_bohr` (CellGeometry) and turned every minimum image into `PBCUtils::minimumImage`; HEAD side kept in all 9 hunks (M4 per-call EEQ fix, `cnAtoms()` of `rev_cation_nonbonded`, `perceiveGeometricBonds()`, react-scan neighbour list, `eeq_phase2_reg`/react/SQE periodic refusals), then the rename applied to all 21 revgfnff uses and the minimum image of `perceiveGeometricBonds()` made general. The M4 code (`rev_hyb_eeq`, `is_pi`, cache-hit handling) has no cell code and is unchanged. |
| `ff_workspace.h`, `ff_workspace_gfnff.cpp` | HB kernel: devel `<VIRIAL, SKEW>` and revgfnff `<VIRIAL, COOP>` merged to `calcHydrogenBondsImpl<VIRIAL, COOP, SKEW = false>`; `calcHydrogenBondsDispatch<VIRIAL>` picks COOP and SKEW. **Silent auto-merge trap**: git had inserted devel's skew branch `calcHydrogenBondsImpl<true, true>` into revgfnff's `calcHydrogenBonds`, where the second parameter is COOP; it is replaced by the dispatcher. HB-CN loop: HEAD indentation, devel's `wsMinimumImage`. |
| `qm_methods/gfnff_gpu_method_impl.h` | revgfnff moved the D4/Coulomb host settings into `configureHostInstance()` (also used for the frag-override instances); devel's skewed-cell rule (`skew_d4_pairs_on_device`) moved there through a new member `m_skew_input`. Not compiled (no CUDA/ROCm build). |
| `simplemd.h` | devel's barostat help text (GPU hybrid and gfn1/gfn2, skewed cells) plus the hybrid flags and the skew refusal of revgfnff; `simplemd.cpp` auto-merged, the rule "calculator one verbosity level lower" (`setVerbosity(max(0, v - 1))`) unchanged. |
| `docs/NPT.md`, `ff_methods/CLAUDE.md`, `AIChangelog.md` | both sides (revgfnff first); CLAUDE.md entry names `<VIRIAL, COOP, SKEW>`. |

## revgfnff with a periodic cell after the merge

- Before the merge every non-orthorhombic cell was refused (`makeOrthoCell`). The revgfnff-only minimum-image calls
  (`revPairVector`, cation induction/wall, HB cooperativity counts and pairs, `hb_qassist`, `ion_q2`) now use the general
  minimum image (`minimumImage`/`wsMinimumImage`, for a box the former orthorhombic call, the run-time branch selects it).
- New refusal (`GFNFF::initializeForceField`): a skewed cell together with `-method revgfnff`, `hb_cooperativity` or
  `hb_anticooperativity` != 0, `hb_coop_term on`, `hb_qassist on`, `ion_q2_k` != 0 or an active `rev_cation_nonbonded`
  throws. No such combination was supported or compared before, so no support is added. Boxes: unchanged (former
  refusals of react and SQE with a cell stay).
- Smoke check (water dimer, 26 A cell, n = 1 each): gfnff skewed -0.65528646 Eh, box -0.65528614 Eh; revgfnff skewed
  refused with the message above, box -0.65525950 Eh; `-method gfnff -gfnff.hb_coop_term on` skewed refused.
- `docs/GFNFF_TRICLINIC.md` names the refusal.

## ABI 56: who reads the constant

Only through the macro: loader `gpu_plugin.cpp:109`; plugins via `CURCUMA_GPU_PLUGIN_DEFINE_ABI_VERSION` (cuda, rocm,
vulkan entry files); ABI stub tests (`test_cases/CMakeLists.txt` 1431-1436) and `test_gpu_plugin_abi.cpp` use the macro.
No literal comparison (grep over `src`, `scripts`, `test_cases`). Every plugin built before (ABI <= 55, also
`release_m_cuda`) is refused by this core.

## Acceptance

- **(a) Build**: exit 0 (curcuma, then all targets).
- **(b) P1** plain gfnff, NEW against `p1_devel/release/curcuma` rebuilt at `27b72cc3` (detached, incremental, md5
  `5c7752cb`), `p1_run.py`, 8 jobs, `-threads 1`: **2837 of 2837 energies bitwise equal** (MOR41 285, GMTKN55 2462,
  S30L-CI 90; max |dE| 0, 0 failed). Gradient text differs on the same 7 structures as in P1/M1 (DC13/c20bowl, S30L-CI
  7 A/B/AB, 8 A/B/AB), max 1.7e-17 Eh/A; no new one. `test_cases/revgfnff_m6/p1_m6.csv`.
- **(c) K1** `q46_k1_bitwise.py` against `revgfnff_q51/curcuma_release_m` (b7e83126): **1950 of 1950 bitwise** (revgfnff
  b2 975, gfnff 975, 0 failed). `k1_m6.json`.
- **(d) ctest** (CPU build, `CURCUMA` = NEW): `-L "gfnff|structinv" -j12`: 722 tests, 702 passed, 13 skipped (GPU, no
  plugin), 7 failed = exactly the known list (AlCl3 uff/uff-d3/qmdff, plumbane uff/uff-d3, `eeq_sytrf_cpu` without
  LAPACK, `cli_confsearch_05_seed_cold_bias`). `-R "pbc|triclinic|skew|ewald|pme|npt"`: 47 tests, 33 passed, 14 skipped
  (GPU), 0 failed; devel's CPU tests `pbc_triclinic`, `pbc_md_triclinic`, `pbc_md_triclinic_drift` pass. No test hit the
  M2/M3 verbosity pattern. `ctest_summary.txt`.
- **(e)** CUDA not built (later order); ABI readers above.
- `scripts/check_docs.py`: 4 errors (root `CLAUDE.md:349` 625 characters, as before; `ff_methods/CLAUDE.md` 135 of 120
  lines, reported three times; was 134, devel added the skewed-cell line), 2 warnings (untracked paths TODO.md:221/223).
- `scripts/gpu_parity_check.py --fail-on-unexplained`: exit 1, the same 3 unexplained items as M1 (`has_rev_hybrid`,
  `has_eeq_fp32_matrix`, `supportsScfState`).
- No default changed.

## Decisions for the operator

1. **revgfnff in skewed cells**: refused now (above). Opening it needs a comparison run (rev terms box vs. the same
   lattice as a skewed supercell, as devel's T-tests) per extension.
2. **CUDA/ROCm**: rebuild the plugin (ABI 56) and compile the merged `gfnff_gpu_method_impl.h` (`m_skew_input` in
   `configureHostInstance`); the rev hybrid on a skewed cell reaches the host refusal through `InitialiseMolecule`
   (inferred, not run).
3. `ff_methods/CLAUDE.md` over budget (135/120): trim, or accept as in M1.

## Not checked

CUDA, ROCm, Vulkan builds and runs; revgfnff MD/NPT in boxes beyond the ctest MD tests; native-QM ctests; full
`ctest -j1`; minimal configuration; Windows.
