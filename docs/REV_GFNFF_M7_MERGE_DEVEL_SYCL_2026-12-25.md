# Merge of origin/devel/methods (SYCL backend, SYCL techniques on CUDA/ROCm, CPU partitions) into revgfnff (M7, Dec 25, 2026)

AI-generated (Claude), machine-tested only (CPU); human review of the merge pending. Operator order: "merge devel,
revgfnff nachziehen". Not pushed; revgfnff not fast-forwarded.

- Worktree `/home/conrad/src/curcuma_branches/merge_devel`, branch `merge/devel-into-revgfnff`: `git merge --ff-only
  revgfnff` (`8f3f3752` -> `9ddcd929`), then `git merge --no-ff origin/devel/methods` (`12f09780`, 26 commits since the M6
  merge base `27b72cc3`: GFN-FF on Intel GPUs `-gpu sycl`, SYCL techniques on CUDA and ROCm, CPU partitions per thread,
  D4 loop order, opt-in `dev_cpu_recip`). After the merge `git log HEAD..origin/devel/methods` is empty.
- Conflict files: the 5 predicted by `git merge-tree` (n = 5), no other.
- Preregistration: `test_cases/revgfnff_m7/PREREG.md` (written before the first build and measurement).
- Build: CPU `release_merge/` (Release, FMA on, M1/M6 directory, incremental), `make -j12 curcuma` and then all targets
  exit 0, 0 compile errors; binary md5 `dbde17bc7d45bd7a0e34fb5843d3033b`. Not built: CUDA, ROCm, Vulkan, SYCL.

## Conflict resolution

| File | Resolution |
|---|---|
| `cuda/gfnff_kernels.cu` (1 hunk, end of file) | both appends: revgfnff's M4 rev HB kernels (`k_rev_hb_triples`, `k_rev_hbcoop_pairs` and launchers) first, then devel's `#include "gfnff_kernels_tuned.cuh"` (`#ifndef USE_SYCL`). Check of the whole file: the changed lines relative to revgfnff equal devel's own diff from the merge base (one blank line apart), and relative to devel equal revgfnff's diff; revgfnff added only lines (562/0) to this file since `27b72cc3`. |
| `ff_workspace.cpp` (3 hunks) | `calculate()`: devel's counter-driven worker over `m_num_parts` partitions, with revgfnff's Nov 15 rule kept (each partition zeroes its own accumulator on the thread that takes it, `resetAndRun`). `reduce()`: revgfnff's row-parallel reduction of all per-atom arrays (incl. `dEdshare`, `grad_hbcoop`, `grad_hbq`, `grad_ionq2`) kept, its loops run over `m_num_parts` instead of `m_num_threads`; devel's own `par_grad` block is dropped (the revgfnff code already splits the rows over the pool with the same ascending partition order). The cation-term functions after `reduce()` (revgfnff only) kept. |
| `AIChangelog.md` | both sides, revgfnff first. |
| `README.md` | revgfnff's structured GPU section kept; devel's SYCL backend added as its own bullet (with the revgfnff CPU fallback), plugin list `libcurcuma_{cuda,rocm,vulkan,sycl}.so`; the EEQ solver bullet follows devel's disabled `batched`. |
| `ff_methods/CLAUDE.md` | revgfnff's short periodic bullets kept; devel's appended sentences on the D4 lines taken (567 and 577 characters); devel's addition to the "CPU phase trace" line went to `docs/FF_METHODS_NOTES_2026-12.md`, where that line now lives. New trap line "Partitions are not threads". 100 lines (budget 120), longest line 600 characters (the limit). Post hoc runs: `test_cases/revgfnff_m7/posthoc_parts_mixture2.txt`. |

## Silent auto-merge traps found and fixed

1. **Per-partition ranges of the rev terms** (CPU, results at >= 4000 atoms with >= 2 threads). devel's `partition()`
   creates `m_num_parts` = 4 x threads partitions from 4000 atoms on and calls `executeMethod(p)` for every p. Four revgfnff
   sites outside the conflicts still divided by `m_num_threads`: `calcHBCoopImpl`, `calcHBQAssistImpl`, `calcIonQ2Impl`
   (range `np * p / T`) and the bond re-partition after the topology compaction (`ff_workspace_gfnff.cpp` ~line 119). For
   p >= threads the first three read past the end of their pair lists; the fourth left stale bond ranges in partitions
   >= threads. All four now use `m_num_parts` (identical for every run below 4000 atoms or with one thread). The Ewald
   path keeps one partition per thread (devel's `setEwald` re-partitions), so `calcCoulombEwaldImpl` keeps `m_num_threads`.
2. **SYCL inherits the rev hybrid**. `GFNFFSyclBackend` derives from `GFNFFCudaBackend`, which on revgfnff carries
   `has_rev_hybrid = true`; `-method revgfnff -gpu sycl` would have run the never compiled, never run hybrid with the rev
   kernels translated by `cuda2sycl.py`. `GFNFFSyclBackend` now sets `has_rev_hybrid = false` (counted CPU fallback as on
   ROCm). Not compiled (no oneAPI build here).
3. **ABI**: devel added the member `FFWorkspace::m_num_parts` and a parameter to `FFWorkspaceGPU::setCoulombSplitDevices`
   without raising its number (still 49 on devel). FFWorkspace is shared between core and plugin, so the number is raised
   to **57** with its history line in `gpu_plugin_abi.h`. Readers: only the macro (loader `gpu_plugin.cpp:109`; entry files
   of cuda, rocm, vulkan and the new `sycl/gpu_plugin_entry_sycl.cpp:30`; ABI stub tests `test_cases/CMakeLists.txt`
   1444-1449; `test_gpu_plugin_abi.cpp`); no literal comparison (grep over `src`, `scripts`, `test_cases`). Every plugin built
   before (ABI 56, `release_m_cuda` of Q60) is refused by this core.

Checked without a finding: every auto-merged file touched by both sides (24) has, relative to revgfnff, the changed lines
of devel's diff and, relative to devel, those of revgfnff's (line multisets, script in the session); the only differences
are the hunks above. In `ff_workspace_gpu.cu` the rev repulsion blend keeps precedence (`m_rep_blend_on &&
has_blend` branch before devel's `k_repulsion_soa_cu`); devel's warp-summed HB kernel (`launch_k_hbonds_sh_cu`) replaces
only the plain HB launch, the rev HB terms are separate kernels; `k_hbonds_body` gained a third template parameter
`SH = false` that no revgfnff code instantiates. `-gfnff.cuda_eeq_fp32` became a string (`auto`); its only reader
(`eeqFp32Wanted`) accepts booleans. No conflict markers in `src` (`grep -rn '^<<<<<<<\|^>>>>>>>' src`: 0).

## Devel-side differences that change numbers (reported, not changed)

- **CPU partitions per thread** (`505028e0`): from 4000 atoms and with more than one thread the GFN-FF lists are cut into
  4 partitions per thread (`-gfnff.dev_ws_parts_per_thread`), summed in index order: the result then depends on threads
  x parts and differs from the former result in the last bits. Measured post hoc on `mixture2.xyz` (6200 atoms, no cell,
  n = 1 per arm, `-sp` with gradient): revgfnff b2 (hb_coop_term active, E_hbcoop +0.00703 Eh) `-threads 4` with 4, 3 and
  1 parts per thread: |dE| <= 9e-13 Eh between them, max |dg| <= 2e-15 Eh/A; against `-threads 1` |dE| 1.5e-11 Eh. gfnff
  the same (|dE| <= 6e-13, max |dg| <= 2e-15). No crash. Wall time 4 threads: 3.08 s (4 parts) vs 3.98 s (1 part), n = 1.
- D4 compact loop: table loads moved after the range test, same values and operations (P1 bitwise confirms on CPU).
- `dev_cpu_recip` opt-in: not set anywhere.
- EEQ solver `batched` disabled (error) by operator decision on devel; revgfnff uses it nowhere (grep).
- CUDA: the SYCL techniques are on by default (`dev_cuda_row_lists`, `dev_cuda_soa_forces`, `dev_cuda_hb_shared`, same bits
  per devel) and change the list builders used by the revgfnff GPU hybrid; not compiled or run here.

## Acceptance (criteria of `test_cases/revgfnff_m7/PREREG.md`)

- **(a) Build**: exit 0 (curcuma, then all targets), md5 above.
- **(b) P1** plain gfnff, NEW against `p1_devel/release/curcuma` rebuilt at `12f09780` (detached, incremental, md5
  `642b44d6`), `p1_run.py`, 8 jobs, `-threads 1`: **2837 of 2837 energies bitwise equal** (MOR41 285, GMTKN55 2462, S30L-CI
  90; max |dE| 0, 0 failed). Gradient text differs on the same 7 structures as P1/M1/M6 (DC13/c20bowl, S30L-CI 7 A/B/AB,
  8 A/B/AB), max 1.7e-17 Eh/A; no new one. `test_cases/revgfnff_m7/p1_m7.csv`.
- **(c) K1** `q46_k1_bitwise.py` against `revgfnff_q51/curcuma_release_m` (b7e83126): **1950 of 1950 bitwise** (revgfnff b2
  975, gfnff 975, 0 failed). `k1_m7.json`.
- **(d) ctest** (CPU build, `CURCUMA` = NEW): `-L "gfnff|structinv" -j12`: 723 tests, 703 passed, 13 skipped (GPU, no
  plugin), 7 failed = exactly the known list (AlCl3 uff/uff-d3/qmdff, plumbane uff/uff-d3, `eeq_sytrf_cpu` without LAPACK,
  `cli_confsearch_05_seed_cold_bias`). devel's new tests (`gfnff_sycl_*`, 8 + `gfnff_sycl_farfield`, labels gpu;sycl) are
  registered only with `USE_SYCL`, so 0 of 9 exist in this build; devel's changed test scripts (`cli_gfnff_06_eeq_solver_control`,
  `eeq_gpu_supports`) pass. `ctest_summary.txt`.
- **(e)** CUDA/SYCL not built; markers, ABI and readers above.
- `scripts/check_docs.py`: 1 error (root `CLAUDE.md:350` 625 characters, as before, one line lower), 2 warnings (untracked
  paths TODO.md:221/223); `ff_methods/CLAUDE.md` is now within its budget.
- `scripts/gpu_parity_check.py --fail-on-unexplained`: exit 1, the same 3 unexplained items as M1/M6 (`has_rev_hybrid`,
  `has_eeq_fp32_matrix`, `supportsScfState`).
- No default changed.

## Decisions for the operator

1. **revgfnff on SYCL**: refused (counted CPU fallback) by the trait above. Opening it needs a oneAPI build and the CPU =
   GPU check of `REV_GFNFF_GPU.md`; the rev kernels in `gfnff_kernels.cu` are now part of the `cuda2sycl.py` input and
   were never translated.
2. **CUDA rebuild (ABI 57)**: the rev hybrid now runs next to devel's row-list builders and SoA force kernels (default
   on); devel states same bits, but the rev blend list (`nonbonded_rep.blend`, uploaded per pair) must stay aligned with
   the device-built repulsion list. Repeat the Q60 CPU vs CUDA check (revgfnff b2 and gfnff) with the new plugin.
3. **devel did not raise the ABI** for `FFWorkspace::m_num_parts`; on devel itself a plugin built before `505028e0` would
   load into a newer core. Tell the devel line or accept.
4. revgfnff MD at >= 4000 atoms with several threads now sums in another order than before the merge (above); bitwise
   references made at those sizes with several threads need `-gfnff.dev_ws_parts_per_thread 1` to be reproduced.

## Not checked

CUDA, ROCm, Vulkan, SYCL builds and runs; revgfnff react (corners, variants) at >= 4000 atoms with several threads (the
corner partitions are rebuilt by `partition()`, inferred from the code, not run); MD beyond the ctest MD tests;
native-QM ctests; full `ctest -j1`; minimal configuration; Windows.
