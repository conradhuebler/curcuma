# Merge of origin/feature/gfnff-large-systems into revgfnff (Q46, Dec 19, 2026)

AI-generated (Claude), machine-tested only; human review of the merge pending.

- Merge branch `merge/gfnff-large-systems` (worktree `/home/conrad/src/curcuma_branches/merge_lgfnff`), parents revgfnff
  `ea905d23` and `origin/feature/gfnff-large-systems` `c4592941` (328 commits, merge base `423d4fac`; 662 files).
- Acceptance criteria were fixed before the first build: `test_cases/revgfnff_q46/PREREG.md`.
- Builds: CPU `release_merge/` (CMake options of `release_m`), CUDA `release_merge_cuda/` (sm_120, options of
  `release_m_cuda`). Not built: ROCm (no ROCm tool chain on this machine), Vulkan.

## Conflict files and their resolution (19)

| File | Resolution |
|---|---|
| `src/core/energy_calculators/gpu_plugin_abi.h` | Both version histories kept; new number 52 (see ABI below). |
| `src/core/energy_calculators/ff_methods/eeq_solver.cpp` | Phase 1: the H19/P2-1 pool and packed-matrix hand-over of large-systems wraps the revgfnff split-charge (SQE) hook; Phase 2: the revgfnff branches (SQE, soft-fragment KKT, scaled 1,4 pairs, `eeq_phase2_reg`) stay on the dense matrix, the packed/FP32/matrix-free set-up of large-systems only on the plain dispatch branch; both function blocks (SQE functions, `memoryReport`) kept. Three semantic guards added, see below. |
| `src/core/energy_calculators/ff_methods/eeq_solver.h` | Both member sets kept (scaled pairs, `eeq_phase2_reg`, rejection counters; inline distances, buffer release). |
| `src/core/energy_calculators/ff_methods/gfnff_method.cpp` | 14 hunks: both includes, both solver set-up lines (`setRecordPhase1Definiteness`, `setTables`, `refreshCutoffs`), the `GFNFFCutoffs` constants of large-systems with the revgfnff CN atom mask `cnAtoms()` in all four CN calls, `refreshDispersionC6()` stays removed (revgfnff had removed it), the revgfnff repulsion blend with `kRepulsionRCutBohr`, memory checkpoints added next to the revgfnff lines. |
| `src/core/energy_calculators/ff_methods/gfnff.h` | Both public blocks kept; `coulomb_r_cut` help text of large-systems (the value > 0 is refused there). |
| `src/core/energy_calculators/ff_methods/ff_workspace.h` | Both accessors kept; one `forEachD4PairList` with the compact-storage case of large-systems and the corner lists of revgfnff; `shareCapForAtom` and `memoryReport` both kept. |
| `src/core/energy_calculators/ff_methods/ff_workspace_gfnff.cpp` | revgfnff H-bond cooperativity block kept; the dump switch reads `-gfnff.dev_hb_dump` (large-systems). |
| `src/core/energy_calculators/ff_methods/cn_calculator.cpp` | Large-systems version (race-free neighbour list, bitwise the one-thread result); the revgfnff change there was only `pairCNContribution`, the same expression. |
| `src/core/energy_calculators/ff_methods/cuda/ff_workspace_gpu.cu` | revgfnff repulsion-blend launch kept; the INACTIVE comment of large-systems moved onto the mixed-precision branch. |
| `src/core/energy_calculators/qm_methods/gfnff_gpu_method_impl.h` | Both traits kept; the early CPU-fallback decision of large-systems (before the upload) now uses the revgfnff `frag_fallback` result; the revgfnff checks that need the uploaded workspace stay after the upload; the host EEQ route comes before the reuse shortcut with the `dev_eeq_no_reuse` hook. |
| `src/capabilities/simplemd.cpp` | Held atoms of large-systems (`resolveHeld()`) before the revgfnff `BuildEnergyCalculatorConfig()`. |
| `src/core/citation_database.cpp` | QM entries of large-systems added; `crescale` kept once (revgfnff had moved it). |
| `test_cases/structures/manifest.json` | Three-way union by id (126 + 123 entries, base 87): 162 entries, no id changed on both sides. |
| `AIChangelog.md` | Both sides, revgfnff lines first in each hunk. |
| `TODO.md` | Both sides. |
| `README.md` | revgfnff long form kept, plus the new lines of large-systems (charge/spin, open shell incl. native QM, `cuda_eeq_fp32`, `eeq_matrix_free`, periodic native HF/DFT, wavefunction files). |
| `CLAUDE.md` (root) | ROCm line of large-systems, the four revgfnff lines, three new large-systems lines; GPU gaps line of large-systems. 470 lines (budget 500); the one line over 600 characters is the pre-existing revgfnff line. |
| `src/core/energy_calculators/ff_methods/CLAUDE.md` | Union, compressed to 132 lines (revgfnff was 132; budget 120, over before the merge): five short lines merged into neighbours, one duplicate XB line dropped. |
| `docs/GPU_TUNING.md` | Large-systems HB-detect row (ROCm too) plus the revgfnff row on the removed `gpu_ewald_recip`. |

## Changes beyond the textual conflicts

- **ABI**: revgfnff numbers 32-51 and large-systems numbers 30-45 (the latter partly from its own devel/methods merges)
  describe different layouts; `CURCUMA_GPU_PLUGIN_ABI_VERSION` = **52** (union of both member sets). The ABI test uses
  the macro, no literal changed. Mapping: revgfnff 46 heavy_split, 47 bond_keep, 48 tail_match, 49 skip_h, 50 onium
  counterion, 51 onium modes + system_charge; large-systems 35 PiBondOrderTable / int64 indices, 36 inline distances +
  packed Phase 2 + compact D4, 37 `d4_compact` in the parameter set, 38 EEQ FP32, 39 matrix-free, 40 packed Phase 1,
  41 inline plain, 42 ppcg extrapolation, 43 cutoff set, 44 sparse Phase 1, 45 `configurePme` + `setD4PairFP32`.
- **EEQ guards** (eeq_solver.cpp): the packed/FP32/matrix-free Phase-2 storage (`ppcg_packable`) and the packed Phase-1
  storage (`p1_packed`) are off while a revgfnff hook that reads or writes the dense matrix is active; with inline
  distances (`srab == nullptr`) the `eeq_phase2_reg` pair term forms r_ij with the statement of the inline build.
- **Compact D4 list off for revgfnff and react** (`GFNFF::d4CompactBuildWanted`, `FFWorkspace::compactD4Pairs`): the rev
  corners and slots swap full D4 lists (`swapState`); with the compact storage react MD crashed (SIGSEGV, ctest
  `cli_simplemd_18`). Single points are unchanged by it (the compact list is bitwise the full one, K1).
- `PiBondOrderTable` type in the revgfnff R5 diagnostic (compile fix); method catalog row for `revgfnff`/`gfnff-rev`
  (large-systems test `method_catalog_consistency` requires every MethodFactory name).

## Acceptance

- **K1** (975 structures x {`-method revgfnff` b2, `-method gfnff`}, REF `revgfnff_q37/curcuma_b2` md5 477e49a0, `-sp`
  md5 of `-dump_gradient`, `test_cases/revgfnff_q46/q46_k1_bitwise.py`): **1950 of 1950 runs bitwise equal** (revgfnff 975/975,
  gfnff 975/975, no failed run), repeated with the final binary (md5 9bba1ef3...) after the two fixes below.
- **Behaviour change found outside K1 (react MD)**: the large-systems default H4 (Phase-2 EEQ computes r_ij inline, the
  shared distance buffer is no longer kept) changes revgfnff react trajectories with the fragment-charge ensemble. Cause,
  shown by switching H4 off (`-gfnff.eeq_matrix_rebuild_eps_bohr 1e-300` disables inline distances): with it off the
  merged binary reproduces the REF trajectory md5 (water27-ohm-h2o6, q -1, react + ensemble + proton assign, 500 fs,
  n = 1) and the REF FD defects. In REF a react topology rebuild inside `Calculation()` runs before
  `computeSharedDistances()`, so its set-up Phase-2 solve read the distances of the previous step through the external
  buffer; with inline distances it reads the current geometry. The "undo defect" of `react_undo_energy_consistent`
  (docs/REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md) is this stale read: with the merged binary the switch-off FD error in
  the undo calls is 2.4e-8 to 4.0e-8 Eh/A (n = 6 calls) instead of 2.6e-3 to 3.3e-3 Eh/A in 5 of the same 6 calls with
  REF (the sixth, a formation in flight, 3.6e-8 in both). Hence ctest
  `cli_gfnff_25` fails its check "switch off shows the defect". Not reverted: operator decision.
- **K2** (`ctest -R "gfnff|cli_gfnff|struct|gpu|unit"`, 851 tests, CPU build): 843 pass, 8 fail. 7 are structure tests of
  library entries new from large-systems (`structcomp_aluminium_trichloride_gfn1/gfn2`, `structff_aluminium_trichloride_
  {uff,uff-d3,qmdff}`, `structff_plumbane_{uff,uff-d3}`) and fail identically with the REF binary (gfn1/gfn2 listed in
  the large-systems TODO; plumbane uff: rotation gradient 3.3e-8 vs limit 1e-8); 1 is `cli_gfnff_25` (above). New tests
  of large-systems in the selection pass (`gfnff_eeq_ppcg_warmstart`, `gfnff_lgfnff_cell_lists`); the CUDA/ROCm ones are
  skipped in the CPU build. Extra run `simplemd|md_hold|method_catalog|cli_wavefunction|cli_routing` (48 tests): all
  pass after the catalog row; `cli_simplemd_08_cg_spheres` failed once under `-j8` and passes alone (n = 1 rerun).
- **K3** FD of the assembled surface (`q46_k3_fd.py`, h = 1e-4 A, 6 components each): revgfnff b2 hydronium-water2
  8.4e-9, ahb21-fluoride-water 1.8e-8, formic-acid-water TS 8.2e-9 Eh/A; gfnff PME (`-gfnff.pme true`, 2160-atom
  orthorhombic water box of `check_gfnff_rocm_pme.py`) 4.0e-8 Eh/A. ctest `gfnff_rev_fd` passes. PME is active there:
  -247.31545196 Eh against -247.31543930 Eh for the direct Ewald sum (1.3e-5 Eh, 0.008 kcal/mol, 0.033 kJ/mol).
  The library box `water216-box.sc-s1` carries no unitcell line, so it is not periodic.
- **K4** CPU vs CUDA (RTX 5080, sm_120, plugin ABI 52; `q46_k4_parity.py` = the Q45 method, 2 frames per structure,
  1 thread): 16 structures + 4 react structures, arm B0 (revgfnff b2) max |dE| 7.4e-13 Eh, max |dg| 2.2e-13 Eh/A; arm
  gfnff 6.9e-13 Eh / 1.3e-13 Eh/A; arm react 7.2e-13 Eh / 2.2e-13 Eh/A (n = 20 each; Q45 had 7.37e-13 / 7.19e-13).
  One counted fallback as in Q45 (`react/clch3cl_sn2ts`, three ensemble variants); it no longer prints the hybrid
  announcement because the fallback is decided before the upload (P12 F12). PME on the GPU:
  `test_gfnff_gpu_pbc_virial --pme` 118 PASS, 0 FAIL, CPU vs CUDA |dE| <= 7.9e-13 Eh and max |dG| <= 3.1e-13 Eh/A on its
  5 periodic systems, FD of the virial within 2.3e-8 Eh (8 components, limit 1e-7). GPU ctests (`gfnff.*gpu|gpu.*gfnff|eeq_.*cuda`, 105): only the
  two known report-line failures `gfnff_gpu_charge_groups`, `eeq_sytrf_cuda`.
- **K5** `scripts/check_docs.py`: 2 errors, as on revgfnff (root `CLAUDE.md` line of 625 characters, ff_methods
  `CLAUDE.md` 133 by its count against 120).
- **K6** `git log --oneline HEAD..origin/devel/methods | wc -l` (devel/methods at `6c3dbb15`, fetched Dec 19): 243 before
  the merge, **0 after it**: every devel/methods commit is already in feature/gfnff-large-systems or revgfnff. devel/methods
  was not merged.

## Not checked

- ROCm: not built; the merge points in the shared header `gfnff_gpu_method_impl.h` were read only (traits used are
  defined for both backends). Vulkan, multi-GPU, the HIP side of `gpu_plugin_abi.h` users.
- GPU react (`rev_gpu_react`) with the large-systems device paths (compact device D4 list, FP32 D4 pairs).
- MD beyond the ctest runs and the one 500 fs react trajectory above; GMTKN55/MOR41 scorecards.
- 28 revgfnff diagnostic environment variables (`CURCUMA_REACT_FD`, `CURCUMA_FRAGENS_TRACE`, ...) stay `getenv`;
  large-systems moved the GFN-FF ones to `-gfnff.dev_*` (its root CLAUDE.md line says "no CURCUMA_* variables any more",
  which is not true for the revgfnff diagnostics).
