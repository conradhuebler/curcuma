# revgfnff merge preparation (Dec 19, 2026)

AI-generated report, read-only: nothing was merged, pushed, built or committed for it; no calculation was run. Basis:
skill `pre-merge-check` with profile `profil-curcuma` (vault `_artefacts/skills/pre-merge-check/`), root `CLAUDE.md`
(Git Best Practices: `devel/methods` is the integration branch, AI sessions neither push nor merge), branch `revgfnff`
at `99f132bf`. Labels: [read] = read from git/code/docs here, [run] = read-only script run here, [inferred] = deduced,
[not checked]. All remote refs are the local copies of the last fetch (`.git/FETCH_HEAD` Dec 4, 2026 18:06); no fetch
was made.

## Recommendation first

Merge `revgfnff` into `devel/methods` as one `--no-ff` merge after a fresh fetch and the gates of section 5; do not
squash. Against the local refs the merge is a fast-forward with zero conflicts, so the risk is not textual: it is
(a) plain `gfnff` never having been compared bitwise against devel since Nov 30 (44 src commits since), (b) a ROCm
plugin that was not compiled since the Nov 30 merge while the plugin ABI went from 31 to 51, and (c) 30.5 MB of
campaign data in `test_cases/` that would enter `devel/methods` and later `master` for good.

## 1. Position [read]

| ref | commit | date | relation to `revgfnff` |
|---|---|---|---|
| `origin/master` | `cf768062` | Nov 30, 2026 | merge base = its tip; revgfnff 440 commits ahead (402 non-merge), 0 behind |
| `origin/devel/methods` | `423d4fac` | Dec 4, 2026 | merge base = its tip (merged in `b43cc5ac`); 424 ahead (388 non-merge, 36 merges), 0 behind |
| `origin/revgfnff` | `63de9fe0` | Sep 30, 2026 | last push of this branch; local is 940 commits ahead, nothing of Oct-Dec is on the remote |
| local `master` | `9d65c6b1` | Oct 11, 2026 | stale, behind `origin/master` |

Commits span Sep 12 - Dec 19, 2026. Diff `origin/devel/methods...HEAD`: 3171 files, +890 831 / -1457 lines.

| area | files | lines + / - | size of changed files at HEAD |
|---|---|---|---|
| `src/` | 59 (11 new) | +21 284 / -1203 | 5.3 MB |
| `test_cases/` | 2897 | +835 086 / -192 | 30.5 MB |
| `docs/` | 176 (160 new, 101 `REV_GFNFF_*`, 6 PDFs in `docs/papers/`) | +22 576 / -39 | 3.5 MB |
| `scripts/` | 33 | +11 372 / -12 | 0.7 MB |
| root (`AIChangelog.md`, `TODO.md`, `CLAUDE.md`, `README.md`, `CMakeLists.txt`, `.gitignore`) | 6 | +513 / -11 | |

- `src` concentrates in `ff_methods/` (39 files, +19 225): `gfnff_method.cpp` +7088 (now 20 760 lines; 14 120 on devel,
  10 690 after the Sep cleanup), `ff_workspace_gfnff.cpp` +3410, `gfnff_frag_charge.cpp` +1323, `ff_workspace.h` +1220,
  `gfnff.h` +1056; GPU: `gfnff_gpu_method_impl.h` +884, `cuda/gfnff_kernels.cu` +562, `cuda/ff_workspace_gpu.cu` +382;
  shared capabilities `simplemd.cpp` +375/-94, `method_factory.cpp` +235, `main.cpp` +212.
- `test_cases/`: `revgfnff/` 1960 files, `revgfnff_q2b_evb/` 169, `revgfnff_scorecard/` 125, `revgfnff_q*` campaign
  folders; 527 `.xyz` files outside `test_cases/structures/` (499 in `test_cases/revgfnff/`), against the root rule
  "no structure file anywhere else". Largest blobs: `revgfnff_q7/q7_results.json` 2.7 MB, `revgfnff_q16/q16_terms.json`
  2.1 MB, `revgfnff/_log/tail_remeasure.csv` 1.3 MB.
- Untracked in the working tree: 370 entries, about 100 GB (`release_m/` 37.7 GB, `release_m_cuda/` 47.7 GB, `runs*`
  folders of the campaigns up to 1.3 GB each, `KoeRh26.pdf`, `scienceOS.md`, logs in the root). None is tracked; the
  tracked tree is clean.

## 2. Merge risks [run: `git merge-tree --write-tree`]

- `HEAD` with `origin/devel/methods` and with `origin/master`: exit 0, result tree = `HEAD^{tree}` (`8da92938`), 0
  conflict files. The throwaway worktree under `/tmp/q46_merge_probe` was not needed and not created.
- Valid only for the Dec 4 refs. If `devel/methods` moved since, merge it into `revgfnff` first, as on Nov 24, Nov 30
  and Dec 4 (those merges had conflicts only in `AIChangelog.md`, `KNOWN_ISSUES_ARCHIVE.md`, `ff_methods/CLAUDE.md`,
  plus one semantic conflict on Nov 30: `assembleHybridVirial` called a CUDA-only function once ROCm got
  `has_periodic_virial`, fixed with `if constexpr (Backend::has_rev_hybrid)`).
- Branches outside `revgfnff` that would collide with it later (merge-tree against `HEAD`):

| branch | not in HEAD | conflict files (markers) |
|---|---|---|
| `origin/feature/ammonia-synthesis-md` (pushed, not in devel, Nov 21) | 2 commits | `simplemd.cpp` (2), `simplemd.h` (1), `AIChangelog.md`, `TODO.md`, `README.md`, `test_cases/structures/manifest.json` (1 each) |
| `fix/topo-cache-reuse` (Sep 13) | 1 commit | `gfnff.h`, `gfnff_method.cpp` |
| `agent/ammonia-revgfnff`, `agent/pt-storm` (local agent branches) | 3 each | 6 files each (docs, manifest, `ff_methods/CLAUDE.md`) |

- Semantic risk without textual conflict: shared headers instantiated for HIP changed (`cuda/ff_workspace_gpu.h` +62,
  `gfnff_gpu_method_impl.h` +884). The ROCm plugin was not compiled on this branch (no ROCm SDK on this machine,
  `hipcc` absent; every REV_GFNFF_GPU section says "ROCm not built").
- CI does not build `revgfnff` or `devel/methods` (`ccpp.yml` triggers on `master`, `feature/**`, `fix/**`), so Windows
  MinGW and the CPU-only branch build have not seen the 424 commits [read].

## 3. Check matrix (profile curcuma)

### 3a Backend parity

| change since devel | CPU | CUDA | ROCm | Vulkan |
|---|---|---|---|---|
| `revgfnff` static topology | yes | host/device hybrid, CPU = GPU 4.1e-13 Eh on 98 structures (Nov 30 merge doc) | counted CPU fallback (`has_rev_hybrid` false) [read]; not compiled | plugin declines GFN-FF; not built |
| `revgfnff` react (`rev_gpu_react`, opt-in) | yes | opt-in hybrid, host CPU during transitions | counted fallback [read] | not built |
| `revgfnff` with cell, SQE, frag ensemble | yes | counted CPU fallback (`-gpu_strict true` exits 3) | counted fallback | not built |
| `eeq_phase2_reg` (opt-in) | yes | counted fallback | counted fallback | not built |
| plain `gfnff`, `gpu_frag_charge_placement` (new, default true) | n/a | charged multi-fragment ensemble on the device when one placement carries the weight | [not checked] | not built |
| multi-GPU | n/a | revgfnff hybrid never run on two GPUs | n/a | n/a |

- `scripts/gpu_parity_check.py --fail-on-unexplained`: exit 1, one unexplained difference, trait `has_rev_hybrid`
  (CUDA true, ROCm false) [run]. The behaviour is documented (`docs/REV_GFNFF_GPU.md` lines 89, 137-140, 232), but
  `scripts/gpu_parity_known.json` has no entry; the Nov 30 merge doc already listed it as "pre-existing". Per profile
  this is a gap until the entry with reason exists.
- Plugin ABI: `origin/master` and `origin/devel/methods` 31, `HEAD` 51 [read]. Every CUDA and ROCm plugin archive
  published from `master` becomes unusable with the merged binary (refused, counted fallback). The `release_m_cuda`
  plugin was rebuilt today (14:10); whether it carries ABI 51 was not checked.
- Traits/defaults of the profile (ppcg tolerance relative/absolute, far field 6.5/6.0 Bohr, `frag_charge_model` CPU
  ensemble vs GPU reference rule) were not re-audited here [not checked]; the parity script reports no new trait
  differences besides `has_rev_hybrid`.

### 3b Dead paths and deliberate inactive code [read]

- 22 `INACTIVE (` markers new in `src` (devel: 6): `gfnff.h` 8, `gfnff_method.cpp` 10, `gfnff_frag_charge.cpp` 3,
  `ff_workspace_gfnff.cpp` 1; they cover the stopped Q2b/Q5 lines (`rev_vb_diabat`, `rev_vb_contact_rep`,
  `rev_vb_bond_dissoc`, `rev_vb_bond_fade`, `rev_vb_cn_exclude`, `rev_vb_evb`, `react_frag_proton_window_cross`,
  `rev_well_ionic_xh`), operator decision Dec 13, deletion "later" (TODO.md section 6). Tests `cli_gfnff_21`-`24` use them.
- Not marked although recommended for retirement (`REV_GFNFF_DEFAULT_REVIEW_2026-11-27.md` F7, nine switches):
  `rev_tm_l_depth`, `hb_qassist_bounded`, `rev_well_strength_ionic_h`, `rev_share_onethree`, `rev_pair_validity`,
  `rev_h_scope`, the oxonium trio, `hb_cooperativity`/`hb_anticooperativity`; open in TODO.md section 6.
- Diagnostic environment switches still read in `src`: 17 `getenv("CURCUMA_REACT*|CURCUMA_Q*|CURCUMA_REV*")`
  (`gfnff_method.cpp` 15); the Dec 14 cleanup removed four and kept those used by `cli_gfnff_25/30/31`.
- Registry: 228 new PARAMs (gfnff 225, of them 160 `rev_*`; simplemd 3), 0 removed, 0 defaults changed against devel
  (parsed from both trees) [run]. `test_cases/scripts/check_gfnff_fallbacks.py`: 388 literal fallbacks equal [run].
- `rev_share_onium_counterion`: `any_q` or `any_neutral` still to be chosen (TODO.md section 6).

### 3c Documentation [run: `scripts/check_docs.py`]

- Before this report: 2 errors, 3 warnings. Errors: root `CLAUDE.md:332` line of 625 characters (max 600);
  `src/core/energy_calculators/ff_methods/CLAUDE.md` 133 lines (budget 120). Warnings: untracked `scienceOS.md` in the
  root; `TODO.md:211/213` cite untracked `test_cases/revgfnff_overcoord/REPORT.md` and
  `test_cases/revgfnff_share_onium/AUFTRAG.md`.
- `docs/KNOWN_ISSUES_ARCHIVE.md` carries rows 44 and 45 twice (the second pair marked "(revgfnff)", from the Dec 4
  merge); renumbering before `master` avoids two meanings of "#44" in the root `CLAUDE.md`.
- `docs/REV_GFNFF_RULES_OVERVIEW.md` section 1 still states the branch at `8dadb460` (Nov 16); rows were updated later.
- 103 distinct revgfnff-only commit hashes are cited in `docs/`, `AIChangelog.md`, `TODO.md`, `CLAUDE.md` [run].

### 3d Build configurations [read]

New CMake option `CURCUMA_FP_CONTRACT_OFF` (default OFF, CPU targets only). Built on this branch: Release CPU
(`release_m`) and CUDA (`release_m_cuda`, sm_120, generic x86-64). Not built: ROCm, Vulkan, Windows MinGW, the minimal
configuration with every optional dependency off on HEAD (last done Nov 30), `-march=native` canonical `release/`
(binary of Nov 16).

## 4. What changes for users who do not run `revgfnff`

| item | state | evidence |
|---|---|---|
| PARAM defaults | none changed or removed; 228 added | registry parse of both trees [run] |
| plain `gfnff` energies/gradients, CPU | bitwise devel `cf768062` on 89 SP gradient dumps and 8 MD runs (md.csv, diag values) on Nov 30, generic x86-64 build | `MERGE_DEVEL_METHODS_2026-11-30.md` [read] |
| same, after Nov 30 | 44 src commits since; per-change gates hold plain `gfnff` bitwise within the branch (e.g. Q23 G2 5 structures, `a4bbd63e` 1124/1124, Q36 975 x 2 for revgfnff modes); no HEAD vs devel `423d4fac` comparison exists | commit messages and Q docs [read]; gap |
| default FMA build (`-march=native`) | restructured bonded/repulsion kernels contract differently: 2/7 `-opt` and 7/62 SP gradients differ from devel in the last bit (Oct 31); bitwise with `-ffp-contract=off` | `GFNFF_FMA_CONTRACTION_2026-10-31.md`, `FP_CONTRACTION.md` [read] |
| `gfnff` vs pprcht | three-way tables (MOR41/GMTKN55/S30L) were measured on devel binaries (`68d54818`, `f0a662bf`); carries over only if the bitwise gate holds; gfnff WTMAD-2 92.59 (Oct) vs 92.52 (Dec 19, n = 1505), other binaries, cause not attributed | `GFNFF_THREEWAY_GMTKN55.md`, Q37 [read] |
| gfn1/gfn2/xTB | bitwise devel on 76 structures each (Nov 30); no xTB source change since | Nov 30 doc; src file list [read] |
| output | energy decomposition of `gfnff` carries `RepulsionBonded` + `RepulsionNonbonded` instead of `Repulsion`, plus `OverCoord`, `SqeHardness`, `sTors`; MD summary line `EEQ Phase-2 rejected solves`; scripts that parse `Repulsion` break | Nov 30 doc, `CLAUDE.md` [read] |
| `gfnff -gpu cuda`, charged multi-fragment | `gpu_frag_charge_placement` true: computed on the device where devel fell back to the CPU | PARAM help [read]; result equality vs devel [not checked] |
| `gfnff` react mode | `react_scan_neighbor_list` true (Verlet list, stated result-identical) | PARAM help, `99102bbd` [read] |
| GPU plugins | ABI 31 -> 51, old plugins refused | `gpu_plugin_abi.h` [read] |

Answer to "is default `gfnff` bitwise?": yes for the generic (no-FMA) build up to Nov 30 against devel; unproven for
HEAD and not true in the last bit for the default FMA build. The Q23 figure "975 structures bitwise" compares revgfnff
presets (b0, b1s, old b2) between two revgfnff binaries, not plain `gfnff` against devel.

## 5. Proposed order, effort, acceptance (plan only, nothing built)

Durations are estimates without measurement on this machine.

1. Operator: `git fetch`; if `origin/devel/methods` moved, merge it into `revgfnff` (precedent: three merges, 1-3 h
   each with acceptance). Push `revgfnff` as backup (940 unpushed commits). 5 min.
2. Result-neutral doc/config fixes on `revgfnff` (Sonnet, about 1 h): the two `check_docs.py` errors; a
   `gpu_parity_known.json` entry for `has_rev_hybrid` with reason and link (`REV_GFNFF_GPU.md`); renumber the duplicate
   Known Issues 44/45; head of `REV_GFNFF_RULES_OVERVIEW.md`. Script runs: `check_docs.py` 0 errors,
   `gpu_parity_check.py --fail-on-unexplained` exit 0.
3. Reference builds in worktrees (not `release_m`): devel `423d4fac` and HEAD, each Release `-march=native` and generic
   x86-64 (or `-DCURCUMA_FP_CONTRACT_OFF=ON`); all targets. About 1-2 h machine time.
4. Bitwise gate, sample not chosen by the implementing agent: plain `gfnff` `-sp -dump_gradient` md5 on the 975-structure
   set and every single-frame xyz of `test_cases/structures` (gfn1/gfn2 on the 77 small ones); MD 250 fs with
   `-md_diagnostics` (gfnff NVE, CSVR, Berendsen + wall; gfn2 CSVR), md5 of `diag.jsonl` and md.csv energy columns;
   memory cap `systemd-run ... MemoryMax=24G`, fresh directory per run (topo cache). Expected: generic builds bitwise,
   FMA builds last-bit differences of the Oct 31 kind only. About 2-3 h.
5. CUDA: plugin ABI 51 from HEAD, revgfnff and plain gfnff GPU vs CPU on the 98-structure matrix (gate 1e-10 Eh /
   1e-9 Eh/A), second GPU run bitwise, `-gpu_strict true` counts; `ctest -j1 -R "gpu|cuda"`. About 1-2 h.
6. ROCm machine (operator): build the plugin from HEAD, `ctest -j1 -R rocm`, `-method revgfnff -gpu rocm` must give a
   counted fallback and the CPU result. Unknown effort; the Nov 30 merge found, by reading, one CUDA-only call reachable from HIP code.
7. Full `make` of all targets and `ctest -j1` in `release/` (794 tests listed in `release_m`); failures compared with
   devel's known list (Nov 30: merge 12 failed, devel 4). About 2-4 h.
8. Minimal configuration (no optional dependencies) build; Windows MinGW via CI by pushing a `feature/` name of the
   branch (CI builds only `master`, `feature/**`, `fix/**`).
9. Operator: `git merge --no-ff revgfnff` into `devel/methods`, sync and test on the CUDA and ROCm machines, then
   `devel/methods` into `master` as usual. Afterwards rebase or re-merge `feature/ammonia-synthesis-md`
   (`simplemd.cpp`/`.h` conflicts, 3 hunks).

Total about two working days, mostly machine time; ROCm open-ended.

## 6. Decisions for the operator

1. **Merge form**: `--no-ff` merge (recommended; keeps the 103 hashes cited in docs valid and marks the integration
   point), fast-forward (same content, no marker) or squash (one commit, but every cited hash then lives only on the
   `revgfnff` ref, and a later devel-into-revgfnff merge is no longer trivial).
2. **Campaign data**: take the 30.5 MB `test_cases/revgfnff*` tree (2897 files, 527 xyz outside `structures/`) into
   `devel/methods`, or remove the campaign folders in a cleanup commit first (history keeps the blobs in any non-squash
   form), or move them to a data repository. Same question for `docs/papers/` (49 files, 6 PDFs).
3. **Opt-ins**: delete the 8 INACTIVE Q2b/Q5 switches before the merge or carry them; mark the nine F7 switches
   INACTIVE or keep them live; `rev_share_onium_counterion` `any_q` vs `any_neutral`.
4. **Whole branch or subsets**: recommended whole branch (devel is already merged in; subsets would duplicate commits
   and create conflicts on the next devel-into-revgfnff merge). Candidates if subsets are preferred: `a4bbd63e`
   (param_file overrides reach the Phase-2 Coulomb energy), `CURCUMA_FP_CONTRACT_OFF`, external charges.
5. **Output change for plain gfnff** (repulsion split in the term table and diagnostics): accept, or keep a summed
   `Repulsion` key for parsers.
6. **Plugin ABI 51**: publish new CUDA/ROCm plugin archives together with the next `master` binary.
7. **Bitwise standard**: is the generic/no-FMA build the acceptance criterion, with last-bit FMA differences tolerated
   (as decided for the Oct 31 record), or must the `-march=native` build be bitwise against devel?

## Not checked

No build, no calculation, no ctest run; ROCm, Vulkan, Windows, multi-GPU; refs newer than the Dec 4 fetch; whether the
`release_m_cuda` plugin is ABI 51; the profile's per-trait parity items beyond the parity script; the 388-commit history
for commits that changed plain-gfnff numerics and were not gated.
