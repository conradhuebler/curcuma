# Merge of origin/feature/hybrid-qmmm-gfnff into revgfnff (Q50, Dec 20, 2026)

AI-generated (Claude), machine-tested only; human review of the merge pending.

- Merge branch `merge/hybrid-qmmm-gfnff` (worktree `/home/conrad/src/curcuma_branches/merge_hybrid`), parents revgfnff
  `67fd1aa1` and `origin/feature/hybrid-qmmm-gfnff` `dc8ec8e3` (12 commits on the base `2c613e7f`, 35 files).
- Content of the branch: fragment-wise GFN2 (`-xtb.fragment_mode porth2`), `gfn1-pairs`/`gfn2-pairs`, subtractive QM/MM
  `gfn2-in-gfnff`/`gfn1-in-gfnff` (mechanical and electrostatic embedding, `external_point_charges.h`), opt-in GFN-FF switches
  `pair_repulsion` (+ `pair_repulsion_region`), `hb_scale_inside/_cross/_outside`, `hb_basicity_scale` (keys `El`, `Nconj`), `xbond`.
- Acceptance criteria fixed before the first build: `test_cases/revgfnff_q50/PREREG.md`. Scripts and outputs in the same folder.
- Builds: CPU `release_q50/` (CMake options of `release_m`, identical option set checked by diff), binary kept as
  `test_cases/revgfnff_q50/curcuma_q50` (md5 af0b8f05...), build directory deleted. CUDA `release_q50_cuda/` (sm_120, options
  of `release_m_cuda`), only for K4, deleted afterwards. Not built: ROCm, Vulkan.

## Conflict files and their resolution (7)

| File | Resolution |
|---|---|
| `src/core/energy_calculators/gpu_plugin_abi.h` | Both histories kept; the branch numbers 46-48 (built on the large-systems 45) listed as their own block; new number **54**. |
| `src/core/energy_calculators/ff_methods/ff_workspace.cpp` | `updateHBonds`: revgfnff `++m_hb_list_version` and the branch `sortHBondsByScope()` both kept. |
| `src/core/energy_calculators/ff_methods/ff_workspace.h` | revgfnff `calcHydrogenBondsImpl<VIRIAL, COOP>` + `calcHydrogenBondsDispatch` kept, the branch `calcHydrogenBondsScaledBy` added (its body was auto-merged onto the revgfnff Dispatch call). |
| `src/core/energy_calculators/ff_methods/gfnff.h` | Union of the PARAM blocks (revgfnff HB/rev PARAMs and the six branch PARAMs); `hb_basicity_scale` help text gained the Q49 DLPNO caveat. |
| `src/core/energy_calculators/method_factory.cpp` | revgfnff CPU-only list (hb_cooperativity, hb_coop_term, hb_qassist, ion_q2_k, rev_enabled, charge_source) plus the branch switches; the branch checks now read the `gfnff` sub-scope and flat keys; they apply also with `rev_gpu_hybrid`. Method rows `gfn2-pairs`, `gfn1-pairs`, `gfn2-in-gfnff`, `gfn1-in-gfnff` auto-merged; revgfnff preset untouched. |
| `AIChangelog.md` | Both sides, revgfnff lines first; branch references to REV_GFNFF_TODO renumbered (below). |
| `docs/REV_GFNFF_TODO.md` | revgfnff already uses 22 and 24 (and up to 43): the branch entries 22, 23, 24 became **44, 45, 46** with their branch number in the heading; references in the merged-in files (`gfnff.h`, `ff_workspace.h`, `HYBRID_QM_FF.md`, `AIChangelog.md`, `test_cases/CMakeLists.txt`, `check_gfnff_pair_repulsion.py`) follow; entry 46 gained the Q49 result. |

## ABI mapping

`CURCUMA_GPU_PLUGIN_ABI_VERSION` = **54** = revgfnff 53 (Q48 thin EEQ layout) plus the branch members: 46 XTB `m_frag_opts`,
`m_fs_*`; 47 FFWorkspace `m_prx_*`; 48 FFWorkspace `m_xbond_enabled`, and without own numbers the FFWorkspace `m_hbs_*`
(scoped factors) and GFNFF `m_hb_bas_scale`, `m_hb_bas_conj_n`. The branch numbers 46-48 name other layouts than the revgfnff
46-48. A plugin of ABI 53 (`release_m_cuda`) does not load into this core.

## Changes beyond the textual conflicts (interaction with the revgfnff hooks)

- **Scoped H-bond factors and the rev corners**: `FFWorkspace::swapState` (rev transitions, react corners) swaps `m_hbonds`
  for a corner list that was never sorted by class, while `m_hbs_end` is one set per workspace; without a fix the class
  ranges would be wrong after a swap (silently wrong factors). Now the swapped-in list is re-sorted when the factors are active,
  also after `setParameters`; the sort raises `m_hb_list_version`. Off = no-op (K1 bitwise).
- **`pair_repulsion` with `topology_mode react` is an error**: the fragment ids come from the set-up topology; after a
  proton transfer or bond formation the term would act between newly bonded atoms.
- **Scoped factors and the rev H-bond components**: like the existing `hb_scale`, the factors scale the GFN-FF H-bond kernel
  (including the `hb_cooperativity` factor and its `hbond_coop` part) but not `hb_coop_term` and `hb_qassist`, which are
  own energy components; a warning says so when the rev settings are on. `hb_basicity_scale` acts in both HB set-up paths
  (`prepareHBDetectInputs`, `detectHydrogenBondsNative`) and therefore also in the `hb_coop_term` strength weight
  (reads `basicity_B`); the halogen-bond basicity table and `hb_qassist` are unchanged.
- **GPU**: all four switches are in the CPU-only list of `createNativeGfnff` also when `rev_gpu_hybrid` is on (the hybrid's
  device HB/XB and repulsion kernels do not apply them) = counted fallback.
- Documentation: one row per switch in `docs/REV_GFNFF_RULES_OVERVIEW.md` section 3 with the Q49 note, zone factors and
  `pair_repulsion` marked as system fits, not presets; section 5.3 names the refusal and the fallbacks.

## Not merged silently, for the operator

- Commit `0010dc92` of the branch (Nconj) also changed the aromaticity flag of `calculateTopologyInfoOnce`
  (`hybridization == 2` -> `> 0` for 6-rings and 5-ring heteroatoms). `is_aromatic` is read only by the topology JSON
  writer/reader, no energy path (code search, not measured beyond K1). Kept as on the branch; K1 is bitwise.

## Acceptance

- **K1** (975 structures x {`-method revgfnff` b2, `-method gfnff`}, REF `release_m/curcuma` md5 477e49a0, md5 of the
  `-dump_gradient` file, `revgfnff_q46/q46_k1_bitwise.py`): **1950 of 1950 runs bitwise equal** (975/975 each arm, no failed run).
- **K2** (`ctest -R "gfnff|cli_gfnff|struct|unit|hybrid|xtb"`, 684 tests, CPU build, `CURCUMA` = new binary): 677 pass,
  7 fail = the known structure tests (AlCl3 gfn1/gfn2/uff/uff-d3/qmdff, plumbane uff/uff-d3). The branch tests `hybrid_qmff`,
  `xtb_fragments_pairs`, `gfnff_pair_repulsion` and `gfnff_param_fallbacks` pass; `cli_gfnff_25` passes (Q47 marked its check
  inactive). Extra `method_catalog|cli_routing|cli_parser_golden|simplemd` (47 tests): all pass. A first run without
  `CURCUMA` set failed 74 CLI tests with "binary not found" (harness, not the code).
- **K3** FD of the assembled surface (`q50_k3_fd.py`, h = 1e-4 A, every component), with `hb_basicity_scale "N:0.5;Nconj:0.15"`,
  `hb_scale_cross 0.5`, `pair_repulsion` with a region (CHCl3 dimer: `Cl-H:56350:4.3:x`, `xbond false`):
  revgfnff NH3-H2O 3.3e-8, aniline-H2O 2.6e-8 (amino H 7.2e-9), CHCl3 dimer 1.2e-8 Eh/A; gfnff aniline-H2O 1.9e-8, CHCl3 dimer
  1.1e-8, NH3-H2O **4.4e-5** Eh/A. The NH3 value is pre-existing and not from the switches: plain gfnff without any switch
  gives the same 4.4e-5 with the REF binary, on N/H of NH3; with `-gfnff.inversion_role_rule orbit` it is 2.3e-8 with the
  switches (the ssort neighbour-order dependence of the inversion term, documented on the branch for amino N;
  `q50_followup.out`). Invariance of the re-sort fix: `hb_scale_inside = _cross = _outside = 0.7` with a region equals
  `hb_scale 0.7` bitwise in energy (gradient <= 2.8e-17 Eh/A) on 4 single points, two of them revgfnff `topology_mode react`
  (formic-acid-water TS, hydronium-water2). Whether a corner swap happened in those two single points was not verified; no react MD was run.
  `pair_repulsion` + react: refused with the error above (rc 1).
- **K4** GPU (CUDA build of the merge, RTX 5080, sm_120, plugin ABI 54, `q50_k4_gpu.py`, aniline-H2O): each of the four switches with
  `-gpu cuda` prints "GFN-FF: <switch> is implemented on the CPU only; using CPU", writes the CPU result, and stops with
  `-gpu_strict true` (rc 3), for `-method gfnff` and for `-method revgfnff` (rev GPU hybrid on); n = 8 runs. Defaults CPU vs CUDA
  (no fallback, strict rc 0): gfnff |dE| <= 1.4e-14 Eh, max |dg| <= 8.6e-14 Eh/A; revgfnff |dE| <= 2.5e-14 Eh, max |dg| <= 9.9e-14 Eh/A
  (aniline-H2O and acetic-acid dimer, n = 2 each). In the CPU-only build the plugin-missing fallback fires first, so the
  switch path is only visible with the plugin.
- **K5** `scripts/check_docs.py`: 2 errors as on revgfnff (root `CLAUDE.md` line of 625 characters, ff_methods `CLAUDE.md` 133 lines).
- **K6** (`q50_k6_hybrid.py`, acetic-acid dimer, region 1-8): `gfn2-in-gfnff` E -15.6750515603 Eh equals E_gfnff(all) +
  E_gfn2(region) - E_gfnff(region) to 1.3e-15 Eh; `gfn2-pairs` equals full gfn2 exactly (two molecules). FD (48 components):
  pairs 9.5e-7 Eh/A; hybrid **2.25e-6** Eh/A, above the pre-registered 1e-6. The deviation is independent of h (2e-4 to
  5e-5 A, Richardson the same) and sits entirely in plain native GFN2 on the region alone (2.25e-6 on the same component,
  identical with the REF binary); the GFN-FF parts are 7e-10. So it is a pre-existing GFN2 gradient/SCF-convergence
  property, not the hybrid assembly (the branch ctest uses 1e-5).

## Not checked

- ROCm and Vulkan (not built), multi-GPU; electrostatic embedding beyond the branch ctest; MD with the new switches
  (no react MD with the scoped factors); `hb_basicity_scale` quality beyond Q49 (no new reference calculation);
  GMTKN55/MOR41 scorecards (not needed for default-off switches, K1 covers the defaults).
