# Merge of origin/devel/methods into revgfnff (M1, Dec 22, 2026)

AI-generated (Claude), machine-tested only; human review of the merge pending. Operator released the merge on Dec 22
("remote devel muss mit rein"); backup `origin/backup/revgfnff-2026-12-22` = `e0f86ade`.

- Merge branch `merge/devel-into-revgfnff` (worktree `/home/conrad/src/curcuma_branches/merge_devel`), merge commit
  `a268d27e`, parents revgfnff `e0f86ade` and `origin/devel/methods` `0b0c6ce2` (31 commits, merge base `c4592941`).
  After the merge `git log HEAD..origin/devel/methods` is empty (n = 0).
- Plan and conflict list: [REV_GFNFF_MERGE_PREP_2026-12-22.md](REV_GFNFF_MERGE_PREP_2026-12-22.md); the 8 conflict files
  were exactly those predicted there by `git merge-tree`.
- Acceptance criteria fixed before the first measurement: `test_cases/revgfnff_m1/PREREG.md`.
- Build: CPU `release_merge/` in the worktree, CMake options of `release_m` (option set equal by diff of the cache), FMA
  contraction on, `make -j12` exit 0, no compile error; binary md5 `d8d59cc7139a816661f718dd263f2e8b`. Not built: CUDA,
  ROCm, Vulkan (later order).

## Conflict files and their resolution (8)

| File | Resolution |
|---|---|
| `src/core/energy_calculators/gpu_plugin_abi.h` | revgfnff history (52 large-systems merge, 53 thin EEQ, hybrid 46-48, 54 hybrid merge) kept, devel 46 (`m_pme_host`), 47 (local-inverse clamp members, `has_localinv_device_clamp`), 48 (`captureStaticCNFromDevice`) as their own block; new number **55** (union of both member sets). |
| `src/core/energy_calculators/dispersion/d4param_generator.cpp` | revgfnff `devflag("dev_stepphase")`, `devflag("dev_listhash")`; devel's inline lambda is the same test (`gfnff_dev_options.cpp`, `devflag` = `v && *v && v != "0"`). |
| `src/core/energy_calculators/ff_methods/eeq_solver.h` | both includes (`gfnff_param_tables.h`, `pme.h`). |
| `test_cases/CMakeLists.txt` | both blocks (`xtb_fragments_pairs`, `hybrid_qmff`, `gfnff_pair_repulsion`; `gfnff_eeq_localinv_clamp`, `gfnff_gpu_eeq_localinv_clamp`). |
| `AIChangelog.md` | both sides, revgfnff lines first. |
| `README.md` | devel's shortened periodic-cell bullet (ROCm, PME, `GFNFF_PERIODIC.md`) plus the revgfnff fact (CUDA rev hybrid with virial and barostats, `REV_GFNFF_GPU.md` section 8). |
| `TODO.md` | revgfnff items (`param_json` readers, fragment mode/pairs) kept; for the three items both sides had edited, devel's newer text ("CUDA nach der ROCm-Portierung: Rest", "Testsuite nach dem Merge", new `static_cn` item). |
| `src/core/energy_calculators/ff_methods/CLAUDE.md` | revgfnff trap line (N1 addendum) and `dev_listhash true`; devel's GPU lines (`dev_vram`, `dev_rocm_split_same_device`) plus the four revgfnff GPU lines; devel's split localinv guard/clamp lines. 134 lines (was 133; budget 120). |

## ABI 55: who reads the constant

`CURCUMA_GPU_PLUGIN_ABI_VERSION` is read only through the macro: the loader `gpu_plugin.cpp:109` compares
`curcuma_<backend>_abi_version()` with it; the plugins define that function with `CURCUMA_GPU_PLUGIN_DEFINE_ABI_VERSION`
(`cuda/gpu_plugin_entry_cuda.cpp:62`, `rocm/gpu_plugin_entry_rocm.cpp:76`, `vulkan/gpu_plugin_entry_vulkan.cpp:17`), so
host and plugin check the same number when built from the same tree. The ABI stub tests (`test_cases/CMakeLists.txt`
1345-1350) use the macro (+1 for the wrong stub). No literal 48 or 54 is compared anywhere (grep over `src`, `scripts`,
`test_cases`). Every published plugin (ABI <= 54) is refused by this core; `release_m_cuda` (ABI 54) too.

## Thin EEQ (Q48) and devel's local-inverse clamp and far-field threshold

`eeq_solver.cpp` merged without markers; read after the merge:
- **Where the clamp acts.** `buildLocalInverse` (clamp_mode 1: after a failed S factorisation, mode 2 once a repair
  happened: every build) and the CG guard block in `solveWithProjectedPCG` (one repair of a G that failed rz/pAp,
  convergence or the true-residual check, then the solve is repeated). Both live in `solveWithProjectedPCG`, which is also
  the thin path: the Q48 hook operator `HK = m_ppcg_hook` enters (i) the Jacobi diagonal, (ii) the block fill of the local
  inverse (blocks of A + H), (iii) every product (`matvec_any`: `HK->apply`; `matvec_free` adds it itself). The clamp
  modifies only G (diagonal += -negative row sum), never A or H, so the stopping rule is still on the projected residual of
  A + H; with hooks the clamp repairs a preconditioner of A + H. The true-residual check after a repair uses the same
  `matvec` with the hook. Hence scaled 1,4 pairs (`coulomb_14_oo_scale`), `eeq_phase2_reg` pairs and the soft-charge contact
  components (`rev_frag_soft_charge`) all keep acting on the thin path; SQE (`rev_charge_model sqe`) uses its own pair-space
  CG (`solveSplitChargeSystemOp`, Jacobi), which the clamp does not touch.
- **Hook signature and stickiness.** A new hook operator (`m_localinv_hook_sig`) forces a rebuild of G; after one repair
  `m_localinv_clamp_sticky` stays true for the solver instance, so later builds (also for another hook signature) are
  clamped at once. For revgfnff react with several solver instances (variants, corners) each instance has its own flag.
- **When it changes results.** Only where a guard rejected G before (formerly a Jacobi fallback with a warning): the
  converged charges are the same to the CG tolerance, the iterates and the last bits differ. Default PPCG selection is
  `auto` from 500 atoms; K1/P1 below contain no such case (bitwise).
- **Far-field threshold.** The CPU used g r >= 6.5 already (`EEQ_FARFIELD_X2 = 6.5 * 6.5`); devel moved the constant into
  `coulomb_farfield.h` and changed the GPU kernels (CUDA, ROCm) from 6.0 to 6.5 (`282bc24b`, class C on the GPU). The thin path's
  `phase2ElementFromR` reads `EEQ_FARFIELD_X2`, the CPU Coulomb `COULOMB_FARFIELD_*`; no other threshold literal is left
  in `ff_methods/` or the GPU wrappers (grep for 36.0 / 6.0*6.0: 0 hits). CPU results unchanged by it (P1, K1); the CUDA
  results of revgfnff (Q45, Q50 K4, Q58) were measured with 6.0 and need the planned repeat.
- No default changed.

## Changes beyond the textual conflicts

- `test_cases/scripts/check_eeq_localinv_clamp.py` and `check_eeq_ppcg_guards.py`: the "no warning" checks searched the
  log for the bare word `rejected`; revgfnff's MD end line `EEQ Phase-2 rejected solves: 0` (`eeq_phase2_reg`, Dec 4)
  matched it, so `gfnff_eeq_localinv_clamp` failed its MD check with the merged binary although the PPCG lines (10 solves)
  were identical to the devel binary. The checks now look for the solver's warning `preconditioner rejected`; with that
  the test passes (all checks) on the merged binary.
- `src/core/energy_calculators/ff_methods/CLAUDE.md`: the devel line "No numerical path may depend ..." joined to the
  Phase-2 line again (as on revgfnff), 134 lines.

## Acceptance (criteria of `test_cases/revgfnff_m1/PREREG.md`)

- **P1** plain `gfnff`, NEW against devel `p1_devel/release/curcuma` (`0b0c6ce2`, FMA build), `p1_run.py`, 8 jobs,
  `-threads 1`: **2837 of 2837 energies bitwise equal** (MOR41 285, GMTKN55 2462, S30L-CI 90; max |dE| 0, no failed
  run). The gradient text differs on the same 7 structures as P1 on HEAD (DC13/c20bowl, S30L-CI 7 A/B/AB, 8 A/B/AB),
  max 1.7e-17 Eh/A; 2830 gradient dumps text-equal. Data `test_cases/revgfnff_m1/p1_m1_fma.csv`.
- **K1** revgfnff modes, `q46_k1_bitwise.py`, REF `revgfnff_q51/curcuma_release_m` (md5 b7e83126): **1950 of 1950
  runs bitwise equal** (revgfnff b2 975/975, gfnff 975/975, 0 failed). No devel change acts on these structures, as
  expected. `test_cases/revgfnff_m1/k1_m1.json`.
- **Q48 thin-EEQ gate** (post hoc, named in the prep doc): `q48_k1.py --mode equiv --set all` (dense cholesky vs thin
  ppcg + `eeq_matrix_free`, b2, 996 structures): max |dE| 6.98e-12 Eh, max |dg| 4.35e-12 Eh/A, max |dq| 2.06e-11 e,
  0 over the limits, 0 failed (Q48: 7.0e-12 Eh). `test_cases/revgfnff_m1/q48_equiv_m1.json`.
- **K2** `ctest -j8 -LE "gpu|cuda|rocm|vulkan"` (2017 selected, `CURCUMA` = NEW). Stopped by me after 1264 tests (every
  non-`qm_*` test had run): the remaining 753 are native-QM tests (`qm_dh` 154,
  `qm_mgga` 88, `qm_dft` 57, ...) that ran at about 2 tests per minute on the shared machine (load 30-38 from other
  jobs), i.e. several hours. `git diff origin/devel/methods HEAD` touches no native-QM source (only comments in
  `units.h`), so they run devel's code. Instead one test per family (23 tests, first of each `qm_<family>` group): 23/23
  pass, so 730 native-QM tests were not run. Of the 1264: 1244 passed, 3 disabled, 1 skipped, 16 failed:
  - 5 known structure tests: `structff_aluminium_trichloride_{uff,uff-d3,qmdff}`, `structff_plumbane_{uff,uff-d3}`.
  - 7 harness failures from the build directory name: `parameter_io_tests`, `cli_errors_01`-`06` look for
    `<root>/release/curcuma`; with a symlink `release -> release_merge` in the worktree all 7 pass (and `cli_errors_07`).
  - `eeq_sytrf_cpu`: 4 checks "no sytrf fallback" fail because the build has no LAPACK (`USE_BLAS=OFF`, as `release_m`);
    the same 4 fail with REF and with the devel binary (also `USE_BLAS=OFF`). Pre-existing.
  - `cli_confsearch_05_seed_cold_bias`: fails with REF and the devel binary too (listed in TODO.md as red before the merge).
  - `gfnff_eeq_localinv_clamp`: merge interaction, fixed in the test (section above); passes now (with `gfnff_eeq_ppcg_guards`).
  - `qm_hess_direct_formaldehyde_distorted` failed under `-j8` only (5.97 s, output not kept); alone it passed 4 of 4
    reruns. Load-dependent [cause not examined]; a CUDA ctest of another session ran on the same machine. (The skipped
    test is `cli_deltaml_06_gpu_path`, 77 in a CPU build.)
  - Repaired by the merge (devel `8b7ba95f`, `af380165`): `structcomp_aluminium_trichloride_gfn1/gfn2` and
    `cli_simplemd_08_cg_spheres` pass (n = 1 run each).
- **K3** `ctest -L structinv` (part of K2, CPU build): 518 tests, 513 pass, 5 fail = the known uff/uff-d3/qmdff
  structure tests above.
- **K4** plugin ABI 55, readers see section "ABI 55"; no plugin built.
- `scripts/check_docs.py`: 2 errors as before the merge (root `CLAUDE.md:349` 625 characters; `ff_methods/CLAUDE.md`
  134 lines of 120), 2 warnings (untracked paths in TODO.md:219/221).
- `scripts/gpu_parity_check.py --fail-on-unexplained`: exit 1 with the same 3 unexplained items as before the merge
  (`has_rev_hybrid`, `has_eeq_fp32_matrix`, `supportsScfState`).

## Decisions for the operator

1. **CUDA after the merge**: devel's far-field threshold 6.5 changes the CUDA Coulomb/EEQ kernels (class C); the revgfnff
   CUDA numbers (Q45, Q50 K4, Q58) were measured with 6.0. Rebuild the plugin (ABI 55) and repeat the Q58 check.
2. **`eeq_localinv_clamp` default true also for revgfnff** (devel default, not changed here). It acts on the thin path
   only where a guard rejects G (before: Jacobi fallback); no structure of P1/K1/Q48 reached that case. Keep as is
   (recommended) or measure a revgfnff case with a rejected G first (none known).
3. **ctest**: the 730 remaining native-QM tests were not run here (machine load); a full `ctest -j1` is the next stage
   anyway. The `release/` hard-coding of `parameter_io_tests` and `cli_errors_*` is a harness defect (any other build
   directory name fails them): fix to honour `CURCUMA`, or accept.
4. Comment line 21 of `gfnff_gpu_method_impl.h` says the device clamp is "false on ROCm", while `gfnff_hip_method.h:62`
   sets it true (devel text, unchanged here).

## Not checked

CUDA, ROCm, Vulkan builds and runs (the shared GPU headers `gfnff_gpu_method_impl.h`, `gfnff_hip_method.h` auto-merged
and were not compiled); the per-instance host PME with revgfnff react instances (variants, corners) and `-gfnff.pme
true`; `static_cn` with revgfnff; MD beyond the ctest MD tests; 730 native-QM ctests; full `ctest -j1`; minimal
configuration; Windows.
