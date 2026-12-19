# RWP-Q Q48: revgfnff on the thin EEQ system (Dec 19, 2026)

AI-generated (Claude), machine-tested only; human review and production testing pending.

- Branch `feature/revgfnff-thin-eeq` (worktree `/home/conrad/src/curcuma_branches/rev_thineeq`, from revgfnff `33b66046`).
  Builds: CPU `release_q48/` (CMake options of `release_m`), CUDA `release_q48_cuda/` (sm_120, options of `release_m_cuda`).
- Acceptance criteria fixed before the first measurement: `test_cases/revgfnff_q48/PREREG.md` (one amendment before any K
  measurement: solvated SN2 TS added, because the soft-charge hook acted in only one listed library structure).
- Scripts: `test_cases/revgfnff_q48/q48_k1.py` (K1, K1b, bitwise), `q48_k2.py`, `q48_k3_fd.py`, `q48_k4_md.py`,
  `q48_k6_gpu.py`. Generated structures (not in test_cases): `q48_runs/gen_boxes.py`, `q48_runs/gen_k4.py` next to the
  worktree (water clusters cut from a 3x3x3 replica of the library box water216-box.sc-s1).

## What was dense and why

Since the merge of feature/gfnff-large-systems (Q46) `EEQSolver::calculateFinalCharges` kept the stored dense Phase-2 matrix
whenever a revgfnff hook was set (guard `ppcg_packable`), because the hooks wrote into A or solved a dense system. In
preset b2 only `rev_frag_soft_charge` is on by default, and it acts only for a charged multi-fragment system with a heavy-atom
contact (SN2 TS: 2 contacts; 0 in hydronium-water2, hydroxide-water30, water167_h3o and 7 more, n = 1 each). A neutral or
plainly charged water box under b2 therefore already ran the thin path of plain gfnff before this change.

## Hooks and their thin form

| hook | dense form (unchanged below the threshold) | thin form (projected PCG resolved) |
|---|---|---|
| `rev_frag_soft_charge` (b2 default) | KKT [[A, C^T], [C, -L]], dense LU of size N + nfrag; L nfrag x nfrag in GFNFF | exact reformulation: per connected contact component c, (A + C^T L_c^+ C) q + D^T t = chi + C^T L_c^+ Q with one constraint per component (L conserves the component total); lambda_f = (L_c^+ (C q - Q))_f (only differences are read); O(sum k_c^2) memory. GFNFF now hands the contacts, not the dense Laplacian |
| `coulomb_14_oo_scale` (opt-in) | A_ij *= s on listed pairs | pair entries H_ij = (s^k - 1) A_ij of the operator |
| `eeq_phase2_reg` (opt-in) | +lambda on A_ii, A_jj, -lambda on A_ij (O(N^2) scan) | same scan, pairs recorded as H entries (no matrix write); 0 pairs in water at normal geometry, 1 in hydronium-water.hh0.60 |
| `rev_charge_model sqe` (opt-in), Phase 2 and probe mode | dense B^T A B (n_pair x N rows of A, n_pair^2 matrix, LDL^T) | `solveSplitChargeSystemOp`: CG in pair space with A as operator (packed FP64 rows or matrix-free elements), Jacobi on diag(M); a non-converged CG takes the dense solve for that step |
| SQE together with a pair hook; Phase-1 SQE (`rev_sqe_phase1`); `rev_react_p1_definite` | dense | kept dense (decision below) |

The operator H (`Phase2HookOperator`, eeq_solver.h) enters every CG product, the Jacobi diagonal and the local-inverse
blocks; the stopping rule is unchanged. A failed thin solve writes the hooks into the full matrix and runs the former dense
path for that step (warning, counter `m_thin_hook_fallbacks`; exercised with `eeq_ppcg_max_iter 2` on water167_sn2ts:
energy equal to dense within 1e-13 Eh, n = 1). Selection as for plain gfnff: `auto` dense below `eeq_ppcg_min_atoms` (500),
thin above; `-gfnff.solve_method ppcg` (with `-gfnff.eeq_matrix_free true` for no stored matrix) forces it at any size.
Plugin ABI 52 -> 53 (EEQSolver and GFNFF layouts).

## Acceptance

- **K1** (dense = `cholesky`, thin = `ppcg` + `eeq_matrix_free`, tol 1e-12; 1 thread): 975 scorecard + 21 ion/fragment
  structures, n = 996: max |dE| 7.0e-12 Eh (pdmaema-ab2-h2-water24-cl2.grad-defect; 4.4e-9 kcal/mol, 1.8e-8 kJ/mol),
  max |dg| 4.3e-12 Eh/A, max |dq| 2.1e-11 e (both water167_sn2ts); 0 failed, 0 over the limits (1e-8 Eh, 1e-7 Eh/A,
  1e-6 e). Soft charge acted in 2 of the 21 (chloride-ch3cl.sn2-ts, water167_sn2ts).
- **K1b** (every 10th scorecard structure + the 21, n = 119 per arm): `eeq_phase2_reg true` max |dE| 7.0e-12 Eh,
  |dg| 4.3e-12 Eh/A, |dq| 2.1e-11 e; `coulomb_14_oo_scale 0.9` the same maxima; additionally (not in the PREREG list, the hook
  only got its thin path during the work) `rev_charge_model sqe` 7.0e-12 Eh, 2.4e-11 Eh/A, 8.5e-12 e. 0 failed, 0 over limit.
  The maxima of the first two arms equal those of K1 because they come from structures where the hooks do not act.
- **Bitwise below the threshold**: NEW vs REF (`33b66046`), `auto`, md5 of `-dump_gradient`: 996 of 996 equal (includes
  water167_h3o, 502 atoms, plain path, and water167_sn2ts, 468 atoms, soft on the dense path).
- **K2** (`-threads 6`, revgfnff b2 `-sp`, n = 1, n = 3 at 4998/4999 atoms, median):

| system | N | dense s / MB | thin (matrix-free) s / MB | default (auto) s / MB |
|---|---:|---:|---:|---:|
| water167 | 501 | 0.09 / 125 | 0.07 / 122 | 0.06 / 124 |
| water667 | 2001 | 1.36 / 433 | 0.22 / 379 | 0.20 / 348 |
| water1666 | 4998 | 17.50 / 1597 | 0.84 / 1174 | 0.70 / 1264 |
| water167_h3o (+1) | 502 | 0.15 / 181 | 0.12 / 174 | 0.11 / 181 |
| water667_h3o (+1) | 2002 | 2.91 / 763 | 0.45 / 652 | 0.42 / 690 |
| water1666_h3o (+1) | 4999 | 37.88 / 2911 | 1.83 / 2126 | 1.55 / 2320 |
| water667_sn2ts (-1, soft) | 1968 | 6.46 / 1504 | 0.96 / 1200 | 0.79 / 1268 |

  (i) Thin runs: no Phase-2 N x N or N(N+1)/2 buffer in any solve (memory report after every Phase-2 solve, 12 of 12 solves
  on water1666_h3o, also water667_sn2ts with the soft hook): only the local inverse (3 MiB at 4998 atoms) and the hook
  operator (< 1 MiB). (ii) thin - dense energy <= 8.6e-12 Eh at every size (water1666). Exponents over 501-4998 atoms:
  time dense p = 2.27, thin p = 1.05, default p = 1.02; (RSS - RSS(501)) p = 1.71 / 1.54 / 1.78. The whole-process RSS is
  not EEQ-dominated: at 4998 atoms 700 MB appear in the dispersion set-up and 280 MB in the workspace lists (plain gfnff
  418 / 695 MB at the same points, max RSS 712 MB against 1174 MB for revgfnff: the compact D4 list is off for revgfnff
  since Q46). Phase 1 still builds its packed atom block (+97 MB transient at 4998 atoms, 0.5 N^2 doubles), as for gfnff.
  The default (`auto`, packed FP64 storage) is 0.1-0.3 s faster than matrix-free at 6 threads on these sizes.
- **K3** FD of the assembled surface, thin, h = 1e-4 A, 6 components: hydronium-water2 5.8e-9, ahb21-fluoride-water 6.5e-8,
  formic-acid-water TS 1.5e-8, water167_h3o 2.9e-8, water167_sn2ts (soft, components on the TS atoms) 9.3e-8,
  hydronium-water2 with `eeq_phase2_reg` / `coulomb_14_oo_scale 0.9` 5.8e-9 each (neither hook acts there), plus
  hydronium-water.hh0.60 with `eeq_phase2_reg` (1 pair) 7.5e-10 and ethanediolate with `coulomb_14_oo_scale 0.9` (1 pair)
  8.0e-9 Eh/A; limit 1e-6.
- **K4** react MD (H3O+ Cl- + 30 H2O, 95 atoms, NVE 250 fs; the react cap reduces the step to 0.125 fs, so 2000 steps; 4
  seeds): dense and thin give the same Etot drift and std (Etot printed with 6 decimals) and the same events in every seed; |drift| 1.7e-5,
  2.9e-5, 4.2e-5, 1.3e-5 Eh in both arms (median 2.3e-5 Eh, 0.014 kcal/mol); formed/broken 2/2, 1/1, 3/3, 7/7. No crash.
  Soft charge is off in react mode by design, so K4 tests the plain thin path under topology rebuilds.
- **K5** `ctest -R "gfnff|cli_gfnff|struct|unit"` (664 tests, `CURCUMA=release_q48/curcuma`): 656 pass; failures exactly the
  7 large-systems library structure tests and `cli_gfnff_25`. (A first run without `CURCUMA` failed 71 CLI tests that look
  for the binary in `release/`.)
- **K6** CPU vs CUDA (RTX 5080, sm_120, plugin rebuilt in `release_q48_cuda/`, ABI 53 loaded; Q45 method: `-sp -batch`
  with 2 frames, 1 thread): `coulomb_14_oo_scale 0.9` on ethanediolate (forced thin; hybrid, host EEQ route = the thin CPU
  solver) max |dE| 2.6e-14 Eh, |dg| 9.9e-15 Eh/A; plain b2 water667_h3o (2002 atoms, device EEQ) 4.5e-12 Eh / 1.8e-12 Eh/A
  (limit 1e-11 Eh). Soft charge (water667_sn2ts auto, water167_sn2ts thin): the run is a counted CPU fallback before the
  EEQ is reached (`frag_charge_model ensemble blends 3 charge variant(s)`, the pre-existing rule of the GPU path), so CPU =
  "GPU" exactly; the soft hook on the device path is therefore not tested. `eeq_phase2_reg` and SQE stay counted CPU
  fallbacks on the GPU (unchanged). ROCm: not built; its host EEQ route calls the same CPU solver (read only).
- **K7** `scripts/check_docs.py`: 2 errors, as on revgfnff (root `CLAUDE.md` line of 625 characters, ff_methods
  `CLAUDE.md` 133 lines against 120).

## Late decisions (after the PREREG, criteria unchanged)

- K1b: an SQE arm was added (the hook got its thin path during the work). K3: two cases added where the opt-in hooks act
  (the prereg'd hydronium-water2 has no regularised pair and no 1,4 O...O pair). K4: the react cap set the step to
  0.125 fs instead of the requested 0.5 fs (default behaviour kept). K6: the soft-charge case uses the solvated SN2 TS
  instead of hydronium-water2 (soft inactive there); it turned out to be a CPU fallback on the GPU path anyway.

## Decisions for the operator

- Kept dense: SQE combined with `coulomb_14_oo_scale`/`eeq_phase2_reg` (the pair hook and the pair-space CG were not
  combined), Phase-1 SQE (`rev_sqe_phase1`, Phase 1 below 1024 atoms is dense for plain gfnff too), `rev_react_p1_definite`
  (a Cholesky of Z^T A Z decides definiteness; a thin equivalent would be a different test).
- "Always thin": not made a default. `auto` is thin from 500 atoms exactly as for gfnff; `-gfnff.solve_method ppcg`
  (plus `eeq_matrix_free true`) forces it below. Below 500 atoms the dense Cholesky is as fast (K2) and keeps the results
  bitwise.
- `eeq_matrix_free` stays opt-in (as for gfnff, TODO.md); with it the EEQ is O(N) memory, but revgfnff keeps O(N^2) memory
  in the full D4 list (compact list off since Q46) and the workspace lists. That, not the EEQ, is the next memory lever.
- The soft-charge multipliers of a component are formed only up to the per-component constant on the thin path (only
  differences are read: transfer energy and gradient).

## Not tested

ROCm (not buildable here; the ROCm host EEQ route calls the same CPU solver), Vulkan, multi-GPU; MD longer than 250 fs and
MD with soft charge (react mode switches it off; a non-react MD with an active contact was not run); systems above 4999
atoms; ALPB together with a hook (the reaction field keeps the dense path, unchanged); optimisations.
