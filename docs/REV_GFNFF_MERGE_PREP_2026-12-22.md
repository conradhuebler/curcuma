# revgfnff merge preparation, update (Dec 22, 2026)

AI-generated report, read-only: nothing was merged, built, pushed or committed for it, no calculation was run. It replaces
[REV_GFNFF_MERGE_PREP_2026-12-19.md](REV_GFNFF_MERGE_PREP_2026-12-19.md) as the working state; the old report stays as
history (it was written against the local Dec 4 refs). Basis: `git fetch origin` on Dec 22, 2026 (the remote refs below
are from that fetch), branch `revgfnff` at `e0f86ade`, `origin/devel/methods` at `0b0c6ce2` (Dec 22, 14:00), skill
`pre-merge-check` with profile `profil-curcuma` (vault `Wissen/_artefacts/skills/pre-merge-check/`). Labels: [read] = read
from git/code/docs, [run] = read-only script or `git merge-tree` run here, [inferred], [not checked].

## Recommendation first

Do not merge `revgfnff` into `devel/methods` directly: `git merge-tree` finds 8 conflict files (4 code/build, 4 docs), and
`devel/methods` moved by 31 commits that are not in `revgfnff`. As on Nov 24, Nov 30, Dec 4 and Dec 19, merge
`origin/devel/methods` into `revgfnff` first (plugin ABI to 55 or higher, union of both member sets), repeat the P1 parity
and the K1 gate on the merged tree, rebuild the CUDA plugin for that ABI, then `git merge --no-ff revgfnff` into
`devel/methods`. Plain `gfnff` is bitwise equal to devel in the energy on 2837 structures (P1); open are the merged tree
itself, ROCm (never built on this branch), the full `ctest -j1` and the CUDA result Q58.

## 1. Distance to devel/methods [run]

| ref | commit | date | relation to `revgfnff` (`e0f86ade`) |
|---|---|---|---|
| `origin/devel/methods` | `0b0c6ce2` | Dec 22, 2026 | 469 ahead (429 non-merge, 40 merges), 31 behind |
| merge base | `c4592941` | Dec 18, 2026 | a `feature/gfnff-large-systems` commit, merged into revgfnff in `d52c6bcd` (Q46) |
| `origin/master` | `79cafb9d` | Dec 11, 2026 | 533 ahead, 0 behind |
| `origin/revgfnff` | `63de9fe0` | Sep 30, 2026 | last push; local is 1313 commits ahead, nothing of Oct to Dec is on the remote |
| `origin/feature/hybrid-qmmm-gfnff` | `c53b32aa` | Dec 21, 2026 | fully in revgfnff (Q50, `5787034a`, `9c605c99`); 15 of its commits are not in devel |
| `origin/feature/gfnff-large-systems` | `24996cbb` | Dec 22, 2026 | fully in devel; 28 commits not in revgfnff |
| `origin/feature/ammonia-synthesis-md` | `e7b8f044` | Nov 21, 2026 | 4 commits in neither (old report: 2) |

- The 31 devel commits (Dec 19-22): the rest of `feature/gfnff-large-systems` after `c4592941` and four merges of it
  into devel: per-instance host PME (devel ABI 46), EEQ local-inverse row-sum clamp on CPU/CUDA/ROCm (ABI 47,
  `eeq_localinv_clamp`), `static_cn` on the GPU path (ABI 48), one Coulomb far-field threshold g r >= 6.5 on CPU, CUDA,
  ROCm (`282bc24b`, class C), ROCm cell lists, native xTB SCF retry from the bare-H0 guess (`8b7ba95f`), 24 ctest repairs
  (`af380165`), `-gfnff.dev_*` conversion of the localinv scripts.
- Diff `origin/devel/methods...HEAD`: 3400 files, +939 112 / -1471. `src/` 72 files (16 new, +24 392 / -1217);
  `test_cases/` 3087 files (+877 796), 32.9 MB at HEAD, 530 `.xyz` outside `test_cases/structures/`; `docs/` 200 files
  (181 new, 121 `REV_GFNFF_*`, 16 in `docs/papers/`); `scripts/` 35 files (+11 592).
- PARAM names (grep `PARAM(` over `src`, modules not separated): 272 names only on revgfnff, 2 only on devel
  (`dev_localinv_dump`, `eeq_localinv_clamp`); the merged tree from `merge-tree` holds both.
- Untracked in the working tree: 438 entries (`release_m` 68 GB, `release_m_cuda` 48 GB, campaign `runs*`, root logs,
  `KoeRh26.pdf`, `scienceOS.md`); the tracked tree is clean.

### 1a Conflicts: `git merge-tree --write-tree HEAD origin/devel/methods` (exit 1)

| file | hunks | content | assessment [read] |
|---|---|---|---|
| `src/core/energy_calculators/gpu_plugin_abi.h` | 1 | revgfnff 54 (52 large-systems merge, 53 thin EEQ, 54 hybrid merge) vs devel 48 (46 PME host, 47 localinv clamp, 48 static_cn) | real: both lines used 46-48 for different layouts; the merge must take a number above both (55) and keep both comment blocks |
| `src/core/energy_calculators/dispersion/d4param_generator.cpp` | 2 | `devflag("dev_stepphase")`/`devflag("dev_listhash")` vs devel's inline `devopt` lambda | cosmetic: `devflag` (`gfnff_dev_options.cpp:136`) is the same test (`v && *v && v != "0"`); take either |
| `src/core/energy_calculators/ff_methods/eeq_solver.h` | 1 | include `gfnff_param_tables.h` vs include `pme.h` | keep both |
| `test_cases/CMakeLists.txt` | 1 | revgfnff adds `xtb_fragments_pairs`, `hybrid_qmff`, `gfnff_pair_repulsion`; devel adds `gfnff_eeq_localinv_clamp`, `gfnff_gpu_eeq_localinv_clamp` | keep both blocks |
| `AIChangelog.md`, `README.md`, `TODO.md`, `src/core/energy_calculators/ff_methods/CLAUDE.md` (3 hunks) | 1-3 | text | union; `ff_methods/CLAUDE.md` is already over its 120-line budget |

### 1b Files changed on both sides since the merge base (28)

Auto-merged without markers, but both sides touched them: `eeq_solver.cpp` (rev +1021/-31, devel +185/-52),
`gfnff_gpu_method_impl.h` (+885/-45, +61/-18), `gfnff_method.cpp` (+7272/-437, +34/-9), `gfnff.h` (+1099/-88, +13/-1),
`cuda/ff_workspace_gpu.cu` (+384/-12, +22/-17), `cuda/gfnff_kernels.cu` (+562, +18/-8), `ff_workspace.cpp/.h`,
`ff_workspace_gfnff.cpp`, `gfnff_inversions.cpp`, `gfnff_dev_options.cpp`, `gfnff_hip_method.h`, `gfnff_gpu_method.h`,
`cuda/ff_workspace_gpu.h`, `cuda/gfnff_kernels.cuh`, `xtb_native.cpp` (+648, +18), `struct_test_policy.json`,
`scripts/struct_invariants.py`, `docs/EEQ_SOLVER_CONTROL.md`, `docs/GPU_TUNING.md`.

- Highest semantic risk [inferred]: `eeq_solver.cpp/.h`. revgfnff's thin EEQ (Q48: `Phase2HookOperator`, `m_ppcg_hook`,
  `m_p2reg_pairs`, soft contacts as operator corrections of the projected PCG) and devel's local-inverse row-sum clamp
  (`m_localinv_clamp`, `clampRowSums()`) both act on the ppcg preconditioner path. Whether the clamp and the hook
  signature (`m_localinv_hook_sig`) interact was not read in detail [not checked]; the merged tree must pass
  `gfnff_eeq_localinv_clamp` and the Q48 dense-vs-thin gate.
- `gfnff_gpu_method_impl.h`/`gfnff_hip_method.h`: devel's `captureStaticCNFromDevice` and clamp members meet
  revgfnff's rev hybrid; compiles only checkable by building CUDA and ROCm [not checked].
- Far-field threshold: devel unified CPU/CUDA/ROCm at 6.5 (class C, result-changing on the GPU). The profile line "CUDA
  6.0 Bohr" is outdated after this merge; revgfnff's GPU numbers (Q45, Q50 K4, Q58) were measured before it.
- `xtb_native.cpp`: devel's SCF retry acts only on a non-converging SCF [read in commit message, not in code].

### 1c New on revgfnff since the Dec 19 report (`99f132bf`)

373 commits reachable since `99f132bf`; 328 of them are large-systems commits already in devel, 45 are not in devel (30
revgfnff own, 15 from `feature/hybrid-qmmm-gfnff`). First-parent: 28 commits (24 non-merge). [run]

| item | state | source |
|---|---|---|
| Merge `feature/gfnff-large-systems` (Q46, `d52c6bcd`) | 19 conflict files, ABI 52, K1 1950/1950 bitwise vs b2 reference; compact D4 list off for revgfnff/react | [REV_GFNFF_MERGE_LARGE_SYSTEMS_2026-12-19.md](REV_GFNFF_MERGE_LARGE_SYSTEMS_2026-12-19.md) |
| Merge `feature/hybrid-qmmm-gfnff` (Q50, `5787034a`, `9c605c99`) | 7 conflict files, ABI 54; brings `gfn2-in-gfnff`, `porth2`, `gfn1/2-pairs`, `pair_repulsion`, `hb_basicity_scale`, scoped HB factors, `xbond`, umbrella `com`; K1 1950/1950 bitwise | [REV_GFNFF_MERGE_HYBRID_2026-12-20.md](REV_GFNFF_MERGE_HYBRID_2026-12-20.md) |
| `-gfnff.dev_*` (Q47, `8b7d611b`, branch `feature/revgfnff-dev-params` fast-forwarded into revgfnff by `6ca995e6`) | 26 dev PARAMs only on revgfnff (92 at HEAD, 67 on devel) replace 29 environment variables; `getenv` calls in `ff_methods/`: 0 (two `#include <cstdlib>` comments left) [run] | [Q47](REV_GFNFF_Q47_DEV_PARAMS_REACT_REMEASURE_2026-12-19.md) |
| Thin EEQ for revgfnff (Q48, `b0c42904`) | ABI 53; dense vs thin on 996 structures max abs dE 7.0e-12 Eh | [Q48](REV_GFNFF_Q48_THIN_EEQ_2026-12-19.md) |
| `-gfnff.frag_charge_counterion` (Q55 `dfb385ad`, Q56 `43abd4ac`) | opt-in, default false (`gfnff.h:399`) [read]; Q56: BH76 unchanged (n = 76), two sub-criteria missed narrowly | [Q55](REV_GFNFF_Q55_COUNTERION_PLACEMENT_2026-12-22.md), [Q56](REV_GFNFF_Q56_COUNTERION_HOST_GUARD_2026-12-22.md) |
| `rev_well_tail_match_skip_h` in preset b2 | not new: since Dec 12 (Q23, `94366287`, `method_factory.cpp:678`) [read]; the Dec 19 report did not list it | [Q23](REV_GFNFF_Q23_PRESET_SKIP_H_2026-12-12.md) |
| `react_undo_energy_consistent` marked INACTIVE (`abbb960a`) | comments only | Q47 |
| Measurements only: Q44, Q49, Q51, Q52, Q53, Q54, Q57 | no src change | AIChangelog Dec 19-22 |
| CUDA: Q45 (ABI 51), Q58 (ABI 54) | see section 2 | |
| P1 plain gfnff vs devel | see section 2 | [P1](REV_GFNFF_P1_PARITY_DEVEL_2026-12-22.md) |

## 2. Acceptance state

- **P1, plain `gfnff` CPU vs devel** (revgfnff `836949c3`, devel `0b0c6ce2`; no src change between `836949c3` and HEAD
  [run]): energy bitwise on all 2837 structures (MOR41 285, GMTKN55 2462, S30L-CI 90), FMA and `FP_CONTRACT_OFF` builds;
  gradient differs on 7 structures by at most 1.7e-17 Eh/A (c20bowl, S30L-CI 7 and 8), cause on the revgfnff side, commit
  not bisected; 10-step NVE MD hashes equal (n = 2 systems); `-threads 1` only.
  [REV_GFNFF_P1_PARITY_DEVEL_2026-12-22.md](REV_GFNFF_P1_PARITY_DEVEL_2026-12-22.md). Covers HEAD, not the merged tree.
- **revgfnff modes**: K1 1950/1950 bitwise in Q50 and Q51 (975 structures x {b2, gfnff}, against the previous revgfnff
  binary, not against devel, which has no revgfnff).
- **CUDA plugin ABI 54**: Q58 läuft, Ergebnis wird vom Orchestrator eingetragen. (Known before: Q45, ABI 51, CPU vs CUDA
  7.4e-13 Eh / 2.2e-13 Eh/A on 20 structures x 2 frames; Q50 K4, ABI 54, aniline-water, defaults |dE| <= 2.5e-14 Eh,
  the four hybrid switches give counted fallbacks, n = 8 runs.) After the devel merge the ABI rises again, so the plugin
  must be rebuilt and Q58's check repeated on the merged tree.
- **ROCm**: never built on `revgfnff` (no ROCm SDK on this machine). devel's ROCm work (cell lists, PME port, clamp) was
  built on the AMD machine on the devel side only. `has_rev_hybrid` is false on ROCm (counted CPU fallback by design).
- **ctest**: last run Q51 (`release_m` at `9c605c99`), selection of 704 tests, 8 failed (section 3). No full `ctest -j1`
  of HEAD or of a merged tree.

### 2a `/pre-merge-check` checklist (skill not run; state per item)

| # | item (skill / profile) | state |
|---|---|---|
| 1 | Frame: fetch, ahead/behind, merge base, diff stat | done, section 1 [run] |
| 2 | `scripts/gpu_parity_check.py --fail-on-unexplained` | open: exit 1, 3 unexplained: `has_rev_hybrid` (revgfnff), `has_eeq_fp32_matrix` (devel `51e9acb2`), `supportsScfState` (devel `443df79f`); none in `gpu_parity_known.json` on either side [run] |
| 3 | Audit A, parity matrix per change and backend | open: no audit run; partial evidence in Q45, Q46, Q48, Q50 merge docs |
| 4 | PARAM defaults = literal fallbacks | done for gfnff: `test_cases/scripts/check_gfnff_fallbacks.py` checked 361 literal fallbacks, exit 0 [run]; GPU wrapper fallbacks not checked |
| 5 | Audit B, dead paths | open: 67 `INACTIVE (` markers in `src` (devel 42) [run]; nine F7 switches unmarked (TODO.md section 6) |
| 6 | No environment switches in the GFN-FF path | done: 0 `getenv` calls in `ff_methods/` [run] |
| 7 | Audit C, conflicts against the target | open: 8 conflict files (section 1a) |
| 8 | Bitwise gate on a sample not chosen by the implementing agent | done for HEAD CPU (P1, full sets, n = 2837); open for the merged tree |
| 9 | Time series bitwise (`-md_diagnostics`, `diag.jsonl` md5) | partial: P1 10-step NVE, n = 2; profile gate (250 fs, thermostats, wall) not run |
| 10 | GPU vs CPU, run-to-run scatter n >= 3 | CUDA: Q58 pending (placeholder above); ROCm: not checkable on this machine |
| 11 | Multi-GPU | not checked; revgfnff hybrid never ran on two GPUs |
| 12 | Wall time old vs new, n >= 3 | open for plain gfnff vs devel; not measured |
| 13 | All targets built, full `ctest -j1` | open (Q51 ran a 704-test selection) |
| 14 | Minimal configuration (no optional dependencies) | open; not built since Nov 30 |
| 15 | Windows MinGW, AVX2/AVX512 CI | open: CI builds `master`, `feature/**`, `fix/**` on push and any branch by `workflow_dispatch` (`ccpp.yml`) [read]; not triggered |
| 16 | Vulkan | not built (profile: not shipped) |
| 17 | `scripts/check_docs.py` 0 errors | open: 2 errors (root `CLAUDE.md:349` 625 characters; `ff_methods/CLAUDE.md` 133 lines of 120), 4 warnings (`scienceOS.md`, TODO.md:22/220/222 untracked paths) [run, before this report's edits] |
| 18 | Changelog/TODO hygiene | open: TODO.md section 6 still says `feature/revgfnff-dev-params` "nicht gemergt" (it is, `6ca995e6`); `REV_GFNFF_RULES_OVERVIEW.md` head still at `8dadb460`; Known Issues 44/45 doubled ("(revgfnff)") |

## 3. Known failures and deviations

| item | state | reference |
|---|---|---|
| `cli_simplemd_08_cg_spheres` | fails on revgfnff (exit 1, "MD aborted", 0/6 runs pass with `release_m`, n = 6); flaky on devel too (40 of 41 clock seeds explode); devel fixed the test input (`af380165`, epsilon 0.5 -> 0.05, 40/40), which arrives with the merge [inferred: not run] | [Q51](REV_GFNFF_Q51_RELEASE_M_REBUILD_2026-12-21.md), devel `f38dad69`, `af380165` |
| 7 structure tests: `structcomp_aluminium_trichloride_gfn1/gfn2`, `structff_aluminium_trichloride_uff/uff-d3/qmdff`, `structff_plumbane_uff/uff-d3` | fail identically with the reference binary (entries from large-systems; plumbane uff rotation gradient 3.3e-8 vs limit 1e-8); devel's `8b7ba95f` adds `compressed_scale_overrides` for AlCl3 gfn1/gfn2 (scale 0.5), so 2 of 7 may pass after the merge [inferred]; uff/uff-d3/qmdff remain | [Q46 merge](REV_GFNFF_MERGE_LARGE_SYSTEMS_2026-12-19.md), [Q50 merge](REV_GFNFF_MERGE_HYBRID_2026-12-20.md) |
| Aromaticity flag (`0010dc92`, `hybridization == 2` -> `> 0` in `calculateTopologyInfoOnce`) | operator Dec 22: keep, secure with the gfnff parity run before the devel merge; P1 (energy bitwise, n = 2837) is that run for HEAD; `is_aromatic` is read only by the topology JSON writer/reader per Q50 (code search, not re-read here) | [Q50 merge](REV_GFNFF_MERGE_HYBRID_2026-12-20.md), TODO.md section 6 |
| `pair_repulsion` with `topology_mode react` | error by design (operator Dec 22) | Q50 merge doc |
| Scoped HB factors do not scale `hb_coop_term`/`hb_qassist` | warning stays (operator Dec 22) | Q50 merge doc |
| 7 gradient differences <= 1.7e-17 Eh/A vs devel | rounding level, revgfnff side, not bisected | P1 |
| Plain gfnff output | term table `RepulsionBonded`/`RepulsionNonbonded` instead of `Repulsion` (devel has no `RepulsionBonded` in `src` [run]); parsers of `Repulsion` break | Dec 19 report section 4 |
| Plugin ABI | revgfnff 54, devel 48, master 34 [read]; every published plugin is refused by the merged binary | `gpu_plugin_abi.h` |

## 4. Decisions for the operator

1. **Merge form.** Recommendation: merge devel into `revgfnff` first, then `git merge --no-ff revgfnff` into
   `devel/methods`. A rebase of 469 commits with 40 merges is not practical; a squash makes every revgfnff hash cited in
   docs/TODO/AIChangelog (103 counted on Dec 19, more since) point to commits outside devel. Fast-forward is no longer
   possible (31 behind).
2. **Campaign data.** 32.9 MB, 3087 files in `test_cases/` (530 `.xyz` outside `test_cases/structures/`, against the root
   rule), 16 files in `docs/papers/`. Options: keep (simplest; with any non-squash merge the blobs are in the history
   anyway), a cleanup commit before the merge (lighter checkout, same history size), or a data repository plus squash
   (the only way to keep them out of history, with the costs of 1.). Recommendation: keep for `devel/methods`, decide
   again before `master`.
3. **`feature/hybrid-qmmm-gfnff` rides along.** 15 of its commits (`gfn2-in-gfnff`, `porth2`, pairs, `pair_repulsion`, HB
   factors) enter devel through revgfnff. Recommendation: accept and say so in the merge message; merging it into devel
   separately first would repeat the ABI and doc conflicts already resolved in Q50.
4. **Opt-ins to document or remove.** (a) The 8 INACTIVE Q2b/Q5 switches plus `react_undo_energy_consistent`: carry
   (recommended, deletion is a separate result-neutral commit; tests `cli_gfnff_21`-`24` use them) or delete before.
   (b) Nine F7 switches: mark INACTIVE or keep live. (c) `rev_share_onium_counterion`: `any_q` (pre-registered rule) or
   `any_neutral`. (d) User documentation (README/docs) only for opt-ins with a passed registered criterion:
   recommendation `frag_charge_counterion` (Q56 option A) and the hybrid methods; `hb_basicity_scale`, scoped HB factors
   and `pair_repulsion` as system fits (marked provisional in the code); `-gfnff.dev_*` as developer options only.
5. **Order.** Recommendation: (i) push `revgfnff` as backup (1313 commits unpushed); (ii) merge devel into revgfnff,
   resolve the 8 files, ABI 55; (iii) P1 and K1 on the merged tree, plus `gfnff_eeq_localinv_clamp` and the Q48 gate;
   (iv) CUDA plugin rebuild and the Q58 check again; (v) ROCm build and `ctest -j1 -R rocm` on the AMD machine; (vi) full
   `make` and `ctest -j1`, minimal configuration, CI via `workflow_dispatch`; (vii) doc fixes of 2a items 17-18 and a
   `gpu_parity_known.json` entry for `has_rev_hybrid` with reason; (viii) `--no-ff` into `devel/methods`.
6. **Gradient last-bit differences** (7 structures, <= 1.7e-17 Eh/A): accept as rounding level (recommended) or bisect
   (one build per step).
7. **Output change for plain gfnff** (repulsion split) and **plugin ABI** (new archives with the next `master` binary):
   unchanged from the Dec 19 report, decisions 5 and 6 there.

## Not checked

No build, no calculation, no ctest; the merged tree compiles or passes anything; ROCm, Vulkan, Windows, multi-GPU; the
interaction of devel's localinv clamp with the thin-EEQ hooks; the GPU wrapper fallbacks against PARAM defaults; Q58.
