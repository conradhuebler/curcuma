# EEQ local inverse: measurements with the C++ code (Dec 19, 2026)

AI-generated measurements (🤖, ⚙️ machine-run); no human review. Follows [EEQ_LOCALINV_LOCALITY_2026-12.md](EEQ_LOCALINV_LOCALITY_2026-12.md),
whose numbers came from a Python model; here the matrix A and the local inverse G come from the C++ code itself. All tables
are generated from the raw files in `scripts/localinv_locality/results_cpp/` by `scripts/localinv_locality/real_summary.py`.

## What was measured, and how

- **Binary:** CPU-only build of this branch (`-DUSE_CUDA=OFF -DUSE_GFNFF=OFF`, Ninja, GCC 16.2.1, BLAS from oneMKL) in a separate directory.
  `release/` could not be reconfigured because `gfortran` is missing on the machine (`external/gfnff` needs it with `USE_GFNFF=ON`);
  the native GFN-FF does not. ctest was **not** run.
- **Diagnostic hook (C++):** `-gfnff.dev_localinv_dump <prefix>` in `EEQSolver::solveWithProjectedPCG` writes, for the first local-inverse
  build of the process, A (N x N), geometry, fragment map, right-hand side, fragment charges, the warm-start vector and G in CSR form.
  Off unless the variable is set; no numerical path depends on it.
- **Runs:** `curcuma -sp <xyz> -method gfnff -eeq_solver.solve_method ppcg` (single point, 16 threads), preconditioner `diag` (Jacobi)
  or `localinv` with radius/extension R/R_ext in bohr (8/10 = default); `-gfnff.dev_ppcg_iters true` prints the iterations of every solve. A single
  point usually solves the EEQ in the sequence Phase 1, Phase 2, Phase 1, Phase 2 (pdma108_q2 prints six lines); the table value is the second printed solve, which was the first Phase-2 solve (the dumped one) in the cases checked.
- **Structures:** the repo test set (`test_cases/structures`: water216 box, PEO chain, PEO + 500 and + 1500 waters, urea/water mixture, peptide,
  polystyrene, trisaccharide, macrocycle, host-guest, PDMAEMA with Cl-, a +2 polymer with `-charge 2`, Pt7, HgCl2, caffeine) and generated,
  **unrelaxed** structures (`gen_scenarios.py`): water cubes 192 to 8232 atoms, a dilute water lattice, H-terminated diamond nanocrystals
  (one fragment, compact 3D, 235 to 9137 atoms), graphene patches (one fragment, 2D, 66 to 1916 atoms). Only the geometry and topology enter
  A; GFN-FF energies of the generated structures are not chemistry.
- **Analysis in Python** from the dumps (`real_analyze.py`, `real_perturb.py`, `real_fix_tests.py`, `real_md.py`): exact eigenvalues of
  P_G A on null(C) for N <= 3200 (dense), Ritz estimate of the extreme eigenvalues from the CG coefficients for every N (it underestimates
  kappa, by up to 25 %: graphene_14 li10-12 1.27 against 1.57 exact, graphene_30 li10-12 2.10 against 2.78; above 3200 atoms only the Ritz value exists).

## Facts

1. **Pattern and range (C++).** In all 143 dumps every stored entry of G has r_ij < R (largest r/R = 0.9999998). Perturbation test on four
   structures (whole fragments of a slab moved by 3 A, then G rebuilt): 8500 of 8500 rows farther than R + R_ext = 18 bohr from the moved atoms
   are bitwise identical, the largest distance of a changed row is 17.49 bohr, A between unmoved atoms is bitwise identical.
2. **Python replay equals the C++ solve.** From the dumped A, G, b and warm start the replay predicts, for all 143 dumps, whether the C++ guards
   keep G or fall back to Jacobi (and for a fallback which kind), and reproduces the C++ iteration count in 133 of 135 runs without fallback
   (two differ by one). The kind of rejection (S not positive definite at the build, or indefinite in the CG) agrees with the C++ warning in all 8 fallbacks. The Python rebuild of G from A and the geometry equals the dumped G to 3e-15.
3. **Many small neutral fragments (water cubes 192 to 8232 atoms, urea/water 6200):** iterations of Jacobi 14 to 17 (urea 37), localinv 8/10: 6 to 7 (urea 9),
   practically constant over the sizes measured; kappa of P_G A on null(C) with localinv rises slowly from 1.06 (192 atoms) to 1.15 (3000 atoms), Ritz 1.16 at 8232 atoms; Jacobi 2.3 to 2.4 (exact, up to 3000 atoms). At 8232 atoms the Ritz value for Jacobi is 7.5: the topology merged two waters into one fragment (2743 instead of 2744 fragments), localinv is unaffected (second analysis).
4. **One large fragment (PEO chain, peptide, polystyrene, graphene, diamond):** iterations and kappa grow slowly with N for Jacobi and for
   localinv. localinv 8/10: PEO chain 14 (N = 1410), PEO + 1500 waters 16 (7320); kappa PEO chain 2.88 (1410), PEO + 500 waters 2.99 (2910), PEO + 1500 waters 3.09 (7320, Ritz).
   Graphene kappa 1.13, 1.50, 2.04, 2.96, 3.90 for N = 66, 194, 444, 1052, 1916 (iterations 6, 7, 8, 11, 12; Jacobi 20 to 56).
5. **No fallback in 135 of 143 runs** (of the first measurement series, before the clamp of the last section), including all 75 runs on the repo structures (PDMAEMA with Cl-, a +2 polymer, Pt7, HgCl2, caffeine). Pt7 and HgCl2 (7 and 3 atoms) are smaller than R_ext, G is then the exact inverse and the case is trivial. All 27 fragment charges in the PDMAEMA/Cl- dump are zero; only the +2 polymer carries a charge (qfrag = 2). G depends on A only, so a charge does not change what these runs show. The 8 fallbacks are all hydrogen-terminated
   diamond nanocrystals (one fragment, compact 3D) with R/R_ext = 6/8 (5 runs) or 8/10 (3 runs of N >= 2035).
6. **The fallback is a window in R.** For the diamond crystals R = 3 to 5 works, R = 6 to 7 fails, R = 8 works at 741 atoms and fails from 2035 atoms,
   R = 10 works up to 9137 atoms; a larger R_ext does not help (table "radius scan"). Two kinds of rejection occur (reason letters below):
   S = C G C^T not positive definite at the build (R), or indefinite in the CG, rz <= 0 or pAp <= 0 (U).
7. **G is only weakly indefinite in the failing cases:** 1 to 4 negative eigenvalues in 235 to 2035, lambda_min(G) from -5.5e-4 to -0.11 against
   lambda_max(G) = 3.5 (Lanczos for N > 3200: -0.098, -0.020, -0.107, -0.028 for the 4407 and 9137 atom crystals). The Python rebuild is exact, so this is not a numerical error. The symmetrisation is not involved (x^T G x = x^T Gl x for every x; the unsymmetrised Gl has the same negative eigenvalues); the cause is the truncation, see the second analysis.
8. **Repairs tried offline (Python, on the dumps; not in the C++ code):** shifting G by 1.01 |lambda_min(G)| converges in 12 to 19 iterations (Jacobi 34 to 96),
   FSAI (G = L^T L, pattern within R, SPD for any pattern) in 10 to 19, clipping the negative eigenvalues of G in 10 to 27 (dense, diagnostic); a smooth taper
   and block-Jacobi on cubic cells are much worse (taper 19 to 57, block 31 to 75). Shifted G has kappa up to 5300 (isolated tiny eigenvalue) although CG needs few iterations.
9. **Reuse in MD (300 to 1000 steps, 1 fs, unrelaxed generated structures and the PEO chain):** with a working G the iterations stay at the
   single-point level over the whole run (PEO chain 13 against 59, graphene 9.4 against 38.9, water 7.6 against 14.0); G is rebuilt when an atom moved more than 1 bohr
   (18 to 116 builds). For failing settings every rebuild fails again (diamond 13, 8/10: 27 rebuilds, 27 fallbacks; diamond 9, 6/8: both kinds of rejection occur along the same trajectory), all steps run with Jacobi.
10. **Wall time:** the MD runs of this document used `-verbosity 2` with captured output and are no timing. The second analysis timed 8-thread runs with `-verbosity 0`, two repeats each (`second_analysis/md_time.out`): water 1536 atoms, 300 steps: 4.33 and 4.36 s with Jacobi, 4.40 and 4.45 s with localinv (+1.6 %); diamond 13 (10/12), 100 steps: 2.69 and 2.68 s against 2.38 and 2.37 s (-12 %); water 8232 atoms, 30 steps: 8.78 and 8.76 s against 7.61 and 7.49 s (-14 %). So localinv is slightly slower at 1536 atoms although the iterations are halved, and faster from a few thousand atoms.
11. **Decay (dense dumps):** the median of |K_ij| for water cubes falls as about r^-3 (2.2e-3 at 12.5 bohr, 3.2e-4 at 24.5, 6.3e-5 at 42.5 bohr), while the median of
    |A^-1_ij| is orders of magnitude smaller (1e-7 to 1e-9 at 24.5 to 42.5 bohr in the 1536 and 3000 atom cubes) but its maximum is not (1.3e-3 at 42.5 bohr, 3000 atoms). For single large fragments K and A^-1 coincide. See `results_cpp/tables.md`.

12. **Default.** The PARAM default of `eeq_ppcg_precond` is `localinv` (`gfnff.h`:312), so the failures concern the default path whenever the projected CG is used (explicit `ppcg`, or `auto` above the size thresholds named in `ff_methods/CLAUDE.md`). The comments in `eeq_solver.h` that call it opt-in are out of date.

## Tables

### Radius scan (C++, diamond nanocrystals, iterations; F = fallback)

| structure (N) | diag | li3-6 | li4-6 | li5-8 | li6-8 | li6-10 | li6-12 | li6-14 | li7-9 | li8-10 | li8-12 | li8-14 | li8-16 | li10-12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| diamond 9 (741) | 47 | 22 | 19 | 14 | 47 **F** | 47 **F** | 47 **F** | 47 **F** | 47 **F** | 9 | 9 | 9 | 9 | 7 |
| diamond 13 (2035) | 63 | 27 | 25 | 18 | 63 **F** | 63 **F** | 63 **F** | 63 **F** | 63 **F** | 63 **F** | 63 **F** | 63 **F** | 63 **F** | 9 |

### Iterations, generated structures and repo structures

| structure | N | fragments | diag | li4-6 | li6-8 | li8-10 | li10-12 |
|---|---|---|---|---|---|---|---|
| waterbox_4 | 192 | 64 | 14 | 9 | 7 | 6 | 5 |
| waterbox_6 | 648 | 216 | 14 | 10 | 8 | 6 | 5 |
| waterbox_8 | 1536 | 512 | 15 | 10 | 8 | 7 | 6 |
| waterbox_10 | 3000 | 1000 | 15 | 10 | 8 | 7 | 6 |
| waterbox_12 | 5184 | 1728 | 15 | 10 | 8 | 7 | 6 |
| waterbox_14 | 8232 | 2743 | 17 | 10 | 8 | 7 | 6 |
| dilute_7 | 1029 | 343 | 8 | 5 | 5 | 5 | 5 |
| diamond_6 | 235 | 1 | 34 | 15 | 34 **F** | 7 | 5 |
| diamond_9 | 741 | 1 | 47 | 19 | 47 **F** | 9 | 7 |
| diamond_13 | 2035 | 1 | 63 | 25 | 63 **F** | 63 **F** | 9 |
| diamond_17 | 4407 | 1 | 78 | 31 | 78 **F** | 78 **F** | 10 |
| diamond_22 | 9137 | 1 | 96 | 39 | 96 **F** | 96 **F** | 10 |
| graphene_5 | 66 | 1 | 20 | 9 | 6 | 6 | 5 |
| graphene_9 | 194 | 1 | 29 | 12 | 7 | 7 | 6 |
| graphene_14 | 444 | 1 | 38 | 14 | 8 | 8 | 7 |
| graphene_22 | 1052 | 1 | 47 | 17 | 10 | 11 | 8 |
| graphene_30 | 1916 | 1 | 56 | 20 | 12 | 12 | 9 |

F = the C++ guards rejected the local inverse and the solve ran with Jacobi (the number is then the Jacobi count).

Fallback reasons (R = rejected at the build, U = unusable in the CG):

- diamond_6 li6-8: U:indefinite in the CG (rz <= 0 or pAp <= 0
- diamond_9 li6-8: R:S = C G C^T is not positive definite
- diamond_13 li6-8: R:S = C G C^T is not positive definite
- diamond_13 li8-10: U:indefinite in the CG (rz <= 0 or pAp <= 0
- diamond_17 li6-8: R:S = C G C^T is not positive definite
- diamond_17 li8-10: U:indefinite in the CG (rz <= 0 or pAp <= 0
- diamond_22 li6-8: R:S = C G C^T is not positive definite
- diamond_22 li8-10: R:S = C G C^T is not positive definite

| structure | N | fragments | diag | li4-6 | li5-8 | li6-8 | li8-10 | li10-12 |
|---|---|---|---|---|---|---|---|---|
| w216 | 648 | 216 | 15 | 10 | 9 | 8 | 6 | 5 |
| chain1410 | 1410 | 1 | 62 | 32 | 26 | 19 | 14 | 11 |
| peo2910 | 2910 | 501 | 64 | 31 | 26 | 19 | 14 | 12 |
| urea6200 | 6200 | 1400 | 37 | 16 | 12 | 11 | 9 | 8 |
| peo7320 | 7320 | 1502 | 76 | 35 | 28 | 22 | 16 | 13 |
| pep309 | 309 | 1 | 59 | 23 | 16 | 13 | 10 | 9 |
| ps325 | 325 | 1 | 40 | 17 | 15 | 13 | 10 | 9 |
| tri66 | 66 | 1 | 28 | 13 | 11 | 9 | 8 | 7 |
| mac231 | 231 | 2 | 40 | 18 | 16 | 13 | 10 | 9 |
| jl173 | 173 | 2 | 41 | 17 | 14 | 11 | 9 | 8 |
| pdw182 | 182 | 27 | 39 | 15 | 12 | 11 | 9 | 7 |
| caff24 | 24 | 1 | 21 | 11 | 9 | 7 | 7 | 6 |
| pt7 | 7 | 1 | 6 | 6 | 6 | 5 | 1 | 1 |
| hgcl2 | 3 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| pdma108_q2 | 108 | 1 | 37 | 16 | 12 | 11 | 8 | 8 |

F = the C++ guards rejected the local inverse and the solve ran with Jacobi (the number is then the Jacobi count).

### Replay of the C++ solve in Python

- guard outcome (fallback or not) predicted by the Python replay: 143 agree, 0 differ
- iteration count of runs without fallback: 133 equal, 2 differ
  - differ: ('m2', 'chain1410', 'li4-6', 'iterations C++ 32 Python 31')
  - differ: ('m2', 'pep309', 'li4-6', 'iterations C++ 23 Python 24')

### Perturbation test (C++ G rows after moving atoms)

| structure | N | moved atoms | rows farther than 18 bohr | identical | rows 10 to 18 bohr: changed of | rows within 10 bohr: changed of | largest distance of a changed row |
|---|---|---|---|---|---|---|---|
| peo500 | 2910 | 450 | 1611 | 1611 | 375 of 536 | 313 of 313 | 17.489 |
| peo7320 | 7320 | 2760 | 4013 | 4013 | 161 of 311 | 236 of 236 | 17.356 |
| urea6200 | 6200 | 1890 | 2752 | 2752 | 584 of 741 | 817 of 817 | 17.316 |
| w216 | 648 | 195 | 124 | 124 | 124 of 191 | 138 of 138 | 17.491 |

### Short MD runs

| structure | variant | time (fs) | iterations mean | max | builds | build time (ms) | solves with Jacobi although localinv | rejected / unusable warnings | wall (s) |
|---|---|---|---|---|---|---|---|---|---|
| water8 | diag | 1000 | 13.98 | 14 | 0 | 0 | 0 | 0 / 0 | 17.0 |
| water8 | li8-10 | 1000 | 7.62 | 10 | 116 | 410.5 | 0 | 0 / 0 | 17.3 |
| chain1410 | diag | 300 | 58.59 | 62 | 0 | 0 | 0 | 0 / 0 | 4.9 |
| chain1410 | li8-10 | 300 | 13.0 | 14 | 23 | 65.2 | 0 | 0 / 0 | 3.5 |
| graphene14 | diag | 300 | 38.91 | 40 | 0 | 0 | 0 | 0 / 0 | 1.5 |
| graphene14 | li8-10 | 300 | 9.44 | 10 | 18 | 6.3 | 0 | 0 / 0 | 1.1 |
| diamond9 | diag | 300 | 42.94 | 44 | 0 | 0 | 0 | 0 / 0 | 2.1 |
| diamond9 | li6-8 | 300 | 42.94 | 44 | 26 | 21.4 | 300 | 14 / 12 | 2.0 |
| diamond9 | li8-10 | 300 | 9.45 | 10 | 26 | 67.8 | 0 | 0 / 0 | 1.8 |
| diamond9 | li10-12 | 300 | 7.73 | 9 | 26 | 176.7 | 0 | 0 / 0 | 1.9 |
| diamond13 | diag | 300 | 57.05 | 59 | 0 | 0 | 0 | 0 / 0 | 8.7 |
| diamond13 | li6-8 | 300 | 57.05 | 59 | 27 | 76.4 | 300 | 27 / 0 | 10.1 |
| diamond13 | li8-10 | 300 | 57.05 | 59 | 27 | 220.5 | 300 | 0 / 27 | 9.5 |
| diamond13 | li10-12 | 300 | 8.66 | 10 | 27 | 677.1 | 0 | 0 / 0 | 8.8 |

### Candidates to avoid the fallback (Python, on the dumps)

| dump | N | Jacobi | dumped G (guard) | lambda_min(G) | shift | clip/deflate | FSAI | taper | blockjac 10 |
|---|---|---|---|---|---|---|---|---|---|
| diamond_13__li10-12 | 2035 | 63 | ok | 2.51e-02 | 9 | 9 | 11 | 23 | 52 |
| diamond_13__li6-8 | 2035 | 63 | rejected_S | -8.25e-02 | 15 | 27 | 15 | 37 | 52 |
| diamond_13__li8-10 | 2035 | 63 | indefinite_CG | -7.43e-03 | 14 | 13 | 13 | 27 | 52 |
| diamond_17__li6-8 | 4407 | 78 | rejected_S |  | 16 | - | 16 | 46 | 64 |
| diamond_17__li8-10 | 4407 | 78 | indefinite_CG |  | 16 | - | 14 | 36 | 64 |
| diamond_22__li6-8 | 9137 | 96 | rejected_S |  | 18 | - | 19 | 57 | 75 |
| diamond_22__li8-10 | 9137 | 96 | rejected_S |  | 19 | - | 16 | 45 | 75 |
| diamond_6__li6-8 | 235 | 34 | indefinite_CG | -5.51e-04 | 12 | 10 | 10 | 19 | 31 |
| diamond_9__li6-8 | 741 | 47 | rejected_S | -5.31e-02 | 12 | 16 | 12 | 27 | 42 |
| diamond_9__li8-10 | 741 | 47 | ok | 1.76e-02 | 9 | 9 | 10 | 22 | 42 |

Spectra of P_G A on null(C), Ritz estimates and the decay of A^-1 and K for every dump: `results_cpp/tables.md`.

## Second analysis (Fable agent, same day; Python reproductions on the dumps plus six C++ single points)

AI analysis, files and outputs in `scripts/localinv_locality/second_analysis/`. Hand-checked by me only where stated.

**Cause of the failures (computed).**
- The negative eigenvector of G sits in the crystal volume (87 % of its weight on interior carbons at 2035 atoms, 96 % at 9137) and is 77 to 89 % the constant vector; the next three are linear functions of x, y, z. Smooth long-wavelength modes, not edge or corner states.
- For the constant vector x^T G x / N is the mean row sum of G. The truncated row sum of an interior carbon, summed over shells (R_ext = R + 2): +0.12 (R = 5.5), -0.125 (6.0), -0.136 (6.5 to 7.0), -0.044 (7.5 to 8.0), -0.002 (8.5), +0.002 (9.0), +0.003 to +0.007 (9.5 to 12.5), about -4e-4 (13 to 14.5) (`second_analysis/cause1.out`, row sums checked by me). The window R = 6 to 8 bohr is where the truncated row sum is negative; R_ext hardly matters (same curve for R_ext = R + 2 and 20).
- lambda_min(G) = eps(R) + c N^(-2/3) (fit on three sizes: eps(6) = -0.12, eps(8) = -0.04, eps(10) = +0.006), which is why R = 8 works at 741 atoms and fails from 2035. S = C G C^T is for one fragment the sum of all entries of G, hence negative once the interior outweighs the positive hydrogen rows (S = -12 for 741 atoms at 6/8, +41 for 2035 atoms at 8/10 with G still indefinite).
- Six new C++ single points on the predictions (diamond 17: R 5.5, 8.5, 9 work, 7.5 fails; diamond 22: 8.5 and 9 work) all agreed (`second_analysis/cpp_pred_results.jsonl`).
- Mean row sums at 8/10 are positive for graphene (+0.19), PEO chain (+0.12) and water (+0.13). Not computed for other dense compact single fragments, so "only diamond fails" may be an artefact of the test set.

**Repairs (Python replay; "clamp" = add max(0, -s_i) to G_ii, s_i the row sum of G).**
- Clamp fixes all 8 failing cases with 8 to 13 iterations (Jacobi 34 to 96), also the intermediate radii (6.5, 7, 7.5, 6/12 at 2035 atoms, 10 to 11 iterations); on 13 working cases the iteration count changes by -1 to +1, 0 to 25 % of the rows are clamped; the row-wise dependence radius R + R_ext is kept; kappa 1.4 to 1.8, lambda_min of the clamped G +0.028 (2035), +0.019 (4407), +0.013 (9137). The clamp lifts the k = 0 symbol to zero; it is not a proof of definiteness, the CG guards must stay.
- Shift by 1.5 |lambda_min| (instead of 1.01 used in the first test) gives 10 to 13 iterations and kappa 2 to 8; it needs a Lanczos run and is global. FSAI is SPD by construction, 1 to 3 iterations worse than localinv at equal R and equal at R + 2, but its reach is 2R and the result depends on the atom numbering. Lumping all truncated entries onto the diagonal improves single large fragments (PEO chain kappa 2.88 to 1.99, graphene_30 3.90 to 2.81) but creates indefiniteness itself. Allowing an LU instead of a Cholesky factor of S helps only for one negative eigenvalue with S < 0. Gl^T A Gl is definite but slow (23 to 39 iterations).
- **GPU (read, not run):** the CUDA device build applies z = P G r without S (`cuda/eeq_solver_gpu.cu` from line 2645), has no definiteness check of G and no S rejection, and uses a true-residual threshold of 2 tol (CPU 10 tol). ROCm has the same guards at 2 tol; whether it also works without S was not read. CPU and CUDA therefore use different preconditioners. By the replay the CUDA variant would pass diamond 6, 9 and the 8/10 cases up to 4407 atoms (20 instead of 12 iterations) and fail the 6/8 cases from 2035 atoms and 8/10 at 9137; not measured on a GPU.

**Scaling (fits; five points over 1.5 orders of magnitude, not distinguishable):**
graphene 8/10 kappa = 0.44 + 0.078 sqrt(N) (residuals < 0.06), water 8/10 kappa = 1.00 + 0.0106 N^(1/3), diamond 10/12 kappa = 0.68 + 0.060 N^(1/3) (predicts 1.66 and 1.93, Ritz gives 1.68 and 1.96 for 4407 and 9137 atoms). Iterations fit a + b ln N and N^0.2 equally well. "Iteration count independent of N" holds for many small fragments only.

**Corrections to the code comments (not yet made):** `eeq_solver.h` says P_G is positive definite on the tangent space exactly when G is SPD. Counter-example diamond_9 li6-8: G has one negative eigenvalue and S < 0, yet the replayed CG with that G converges in 16 iterations; the rejection of S is a false alarm there. "A^-1 is short-ranged" holds only in the dense 3D interior.

**Dump hook:** without the environment variable nothing happens except a static lookup per build. Only the diagnostic case has weaknesses (non-atomic `dump_done`, unchecked `fwrite`, `tol` written with four digits).

### Derivation: why K = (PAP)^+ decays like r^-3 for neutral molecules

Symbols: A the EEQ matrix (A_ij = 1/|r_i - r_j| for distant atoms), P subtracts the mean of a vector per fragment, dq an allowed charge change (sum zero in every molecule), **R** the vector between two molecule centres (length R, direction R^), **s**_i the position of atom i relative to its molecule centre, **mu**_m = sum_i dq_i **s**_i the dipole of the change in molecule m.
1. Coupling energy of the changes in molecules m and n: W = sum_i in m sum_j in n dq_i dq_j / |**R** + **s**_j - **s**_i|.
2. With **d** = **s**_j - **s**_i small against R: 1/|**R** + **d**| = 1/R - (**d**.R^)/R^2 + [3(**d**.R^)^2 - d^2]/(2R^3) + ...
3. The first term is independent of i and j; summed it gives (sum dq_i)(sum dq_j)/R = 0.
4. The second term splits into a part with **s**_j only and a part with **s**_i only; each is multiplied by the sum of the other charges and vanishes.
5. In the third term the pure-i and pure-j parts vanish as in step 4; the mixed part -[3(**s**_i.R^)(**s**_j.R^) - **s**_i.**s**_j]/R^3 remains.
6. Summed with the charges: W = [**mu**_m.**mu**_n - 3(**mu**_m.R^)(**mu**_n.R^)]/R^3, the dipole-dipole energy.
7. On the allowed space PAP = D + T: D the response inside molecules (short ranged), T the intermolecular coupling of size 1/R^3.
8. K = D^+ - D^+ T D^+ + D^+ T D^+ T D^+ - ...; the first distance-dependent term falls like 1/R^3.
9. Higher terms run over intermediate molecules k; sum_k 1/(R_mk^3 R_kn^3) also falls like 1/R^3 and changes the prefactor (dielectric screening), not the power.
Consequence: a molecular insulator has no exponential screening, K is not sparse. The preconditioner works because G captures the near field exactly; this is an empirical finding, not a locality theorem for K. Measured: water median |K| 2.2e-3, 3.2e-4, 6.3e-5 at 12.5, 24.5, 42.5 bohr (I checked the ratios 6.9 and 5.1 against r^-3: 7.5 and 5.2). Suggested (not verified): in a conductor-like 3D bulk the Fourier symbol of A^-1 is k^2/(J k^2 + 4 pi rho), analytic, hence exponential screening; in a 2D layer it is k/(J k + 2 pi sigma), not smooth at k = 0, hence r^-3, which fits graphene.

### Wording supported by the data (agent's proposals, edited)

1. "The sparsity pattern of G is bounded by the cut-off R, and row i of G depends only on atoms within R + R_ext of atom i. In a perturbation test on four systems (648 to 7320 atoms) all 8500 rows farther than R + R_ext from the displaced atoms were bitwise unchanged."
2. "The operator that G approximates is not short ranged: for molecular liquids the constrained inverse K decays like r^-3. The locality claimed is that of the construction, not of K."
3. "For water boxes of 192 to 8232 atoms the local inverse (R = 8 bohr) needs 6 to 7 iterations against 14 to 17 with Jacobi; the condition number rises from 1.06 to 1.16."
4. "For a single extended fragment the condition number grows with the linear size, as for Jacobi but with a smaller prefactor (graphene, 66 to 1916 atoms: 3.9 against 68 at 1916 atoms)."
5. "The truncated local inverse is not positive definite in general. For hydrogen-terminated diamond the truncated row sum of an interior atom is negative for 5.6 < R < 8.3 bohr, which makes G indefinite along smooth charge modes once the interior dominates. The solver detects this and falls back to Jacobi; the result is unaffected, only the iteration count." (after the clamp is built: "Compensating negative row sums on the diagonal removes the failure in all tested cases.")
Not supported: "independent of N" without restriction, "A^-1 is short ranged", "G is SPD", general wall-time gains, any GPU statement for the failing cases, relaxed structures.

### Missing measurements named by the analysis

Clamp in the C++ code (about a day; criteria: the 8 failures plus diamond 13 at 6.5/8.5, 7/9, 7.5/9.5 and diamond 17 at 7.5/9.5 in at most 15 iterations; the 135 other runs unchanged; charges bitwise equal for 1, 4, 16 threads; perturbation test on a diamond case; ctest `gfnff_eeq_ppcg_guards`); other dense compact single fragments (amorphous polymer globule, protein, silicon or ionic crystal, metal cluster); chain series (PEO 500 to 10000 atoms) and graphene to about 8000 atoms; relaxed structures and 10 ps MD; wall time over N with `-gfnff.dev_phase 1`; GPU runs of the eight failures; a perturbation test with a single atom or an interior fragment; thread reproducibility of the dumps (1 against 16 threads); ctest. In a single point the Phase-1 solve always runs with Jacobi (56 to 58 iterations for diamond against about 10 in Phase 2), so localinv acts on part of the EEQ time only.

Literature in the headers and scripts was not checked (Gould, Hribar and Nocedal 2001; Keller, Gould and Wathen 2000; Benzi 2002; Kolotilina and Yeremin 1993). Unverified associations from the analysis: restricted additive Schwarz (Cai and Sarkis 1999) for the construction, diagonal compensation of modified incomplete factorisations (Gustafsson 1978) for the clamp. Check at the source and delimit the novelty before citing.

## Row-sum clamp in the C++ code (Dec 19, 2026, 🤖 ⚙️, CPU build only)

Built after the second analysis: `LocalInversePreconditioner::clampRowSums()` adds max(0, -s_i) to G_ii (s_i the row sum of G) and
`factorise()` (the former tail of `buildLocalInverse`, moved unchanged) rebuilds H and S. It runs only after a guard rejected G: at the build when
S = C G C^T is not positive definite (`clamp_mode` 1), or in the solve when the CG finds G indefinite, does not converge or fails the
true-residual check; then H and S are rebuilt and the solve repeated once; a G that fails again falls back to Jacobi. After one repair every later
build of the solver is clamped at once (sticky), so an MD does not repeat the failed first attempt. `-eeq_solver.eeq_localinv_clamp false` restores the
plain fallback. The PPCG print line gains `clamped=<0|1>`, the verbosity-2 summary the number of repairs. CUDA and ROCm builds were unchanged
at this point (`clamp_mode` 0); the plugin ABI version is raised to 35 because the shared class layouts changed (plugins must be rebuilt). The GPU part follows in the next section (ABI 36).

Measured with the build of this branch (single points as above, same structures and settings):
- **The 8 fallbacks are repaired** (iterations; Jacobi in brackets): diamond 235 atoms 6/8: 8 (34); 741 atoms 6/8: 9 (47); 2035 atoms 6/8: 11 and 8/10: 10 (63);
  4407 atoms 6/8: 12 and 8/10: 12 (78); 9137 atoms 6/8: 13 and 8/10: 13 (96). These are exactly the numbers the Python replay of the second analysis predicted.
  The intermediate radii 6.5/8.5, 7/9, 7.5/9.5 and 6/12 at 2035 atoms give 10 to 11, at 4407 atoms 12 to 13 (`results_cpp/clamp_radii_results.jsonl`).
- **Nothing else changed:** 175 runs compared with the earlier results (`real_compare.py`, `clamp_regress_m*_results.jsonl`): 167 are identical in iterations,
  printed energy and the whole PPCG line (residual norm, discarded iterations, true-residual ratio); the 8 that differ are the repaired ones.
- **Dependence radius with a clamped G:** perturbation test on the 741 and 2035 atom crystals at 6/8 (one fragment; 0.02 A random displacement of the atoms of a slab, `real_run.py perturb --perturb-atoms`):
  157 and 681 rows farther than R + R_ext = 14 bohr are bitwise identical, the largest distance of a changed row is 12.5 and 13.0 bohr; the dumped G has row sums of -1e-15 or more (the clamp was active).
- **MD (300 steps, unrelaxed crystals):** 741 atoms 6/8: 9.7 iterations per step (Jacobi 42.9); 2035 atoms 6/8: 11.1 and 8/10: 9.9 (57.1); no warning, no solve on Jacobi, no discarded iterations (`clamp_md_results.jsonl`).
- **Tests:** new ctest `gfnff_eeq_localinv_clamp` (two generated crystals: both repair paths, an untouched working setting, 1 and 4 threads, MD reproducibility); `gfnff_eeq_ppcg_guards`
  adapted (mode 2, G_ii negated for every 10th atom, is now repaired by the clamp; the guards are tested with the clamp off, and modes 1, 3, 4 stay bit-identical to diag with it on);
  `cli_gfnff_07_eeq_localinv`, `gfnff_param_fallbacks`, `method_catalog_consistency`, `method_catalog_knob_table` pass. The CLI test must be run with `CURCUMA=<build>/curcuma` (the `release/curcuma` of the tree is stale).
  The rest of the suite was not run.
- **Threads:** SP at 1 and 4 threads gives the same energy (1e-9) and the same iterations; the matrix itself differs by ~1e-13 between thread counts (as noted in `cli_gfnff_07`), so bitwise charges across thread counts are not a property of this code; at a fixed thread count two MD runs give bit-identical charges.
- **Not tested here (CPU build):** the GPU builds (next section), other dense compact single fragments, relaxed structures, long MD, ctest outside the listed tests.
- **Not a proof:** the clamp lifts the k = 0 mode of the symbol to zero; G can still be indefinite at other wave vectors in other lattices. The guards stay, and a repair that fails falls back to Jacobi as before.

## Row-sum clamp on the GPU (CUDA, Dec 19, 2026, 🤖 ⚙️ one RTX 5070 Ti sm_120)

Reason: the CPU and the CUDA device build apply G differently (CPU: constraint form P_G r = G r - H S^-1 C G r, device: z = P G r without S), so the
CPU repair did not reach the GPU. Built in the same way and tested on the GPU of this machine:
- **Device build** (default): `k_li_clamp_rowsums` (one thread per row, the row sum in the stored ascending-column order, G_ii += max(0, -s_i)) on the device CSR of G.
  Applied once after a guard fired in the solve (rz <= 0 / pAp <= 0 / stall, or the true residual > 2 tol), then the solve is repeated from the same start; a repaired G that fails again
  falls back to Jacobi as before. After the first repair every later device build is clamped at once. A repair is an exact solve: no `reportGpuFallback`, `-gpu_strict true` stays 0.
  `EEQSolverGPU::setLocalInverseClamp`, `LocalInverseDeviceStats::clamps`, trait `has_localinv_device_clamp` (CUDA true; ROCm true since Dec 20, 2026).
- **Host build** (`-gfnff.dev_localinv_host_build 1`, the multi-GPU split, ROCm default for its host path; G, H and the dense S^-1 uploaded, constraint form with S as on the CPU):
  `EEQSolver::buildLocalInverse(..., clamp_mode)` is called with 1, or 2 after one repair; the sparse-Cholesky check of G (`check_definite`) is repaired the same way. This path is shared code, so ROCm gets it (not built).
- **ROCm device build:** clamp ported Dec 20, 2026 (section "ROCm clamp" below). Plugin ABI 36 (layouts of `EEQSolverGPU`, the wrapper and the stats changed; plugins must be rebuilt).
- The machine's NVIDIA userspace libraries were updated during the session (16:39, 620.85 against the kernel module 620.70): `nvidia-smi` then fails with "Driver/library version mismatch",
  CUDA kept running; the GPU test script, which skips on a failing `nvidia-smi` like `cli_gfnff_07`, was therefore run with a stub `nvidia-smi` in `PATH`.

Measured (MD, 10 steps of 0.5 fs, `-gpu cuda`, median of the device solves per step, in brackets the maximum; generated diamond crystals; GPU numbers are warm-started MD solves,
the CPU numbers above are cold single points or 300-step MD, so the columns are not exactly comparable). "without the clamp" is the behaviour before this change.

| CUDA device build | R/R_ext | without the clamp | with the clamp |
|---|---|---|---|
| d6 | 6/8 | 7 (9) | 7 (9) |
| d6 | 8/10 | 6 (6) | 6 (6) |
| d9 | 6/8 | 13 (14) | 13 (14) |
| d9 | 8/10 | 7 (8) | 7 (8) |
| d13 | 6/8 | Jacobi (fallback) | 10 (11) clamp |
| d13 | 8/10 | 10 (12) | 10 (12) |
| d17 | 6/8 | Jacobi (fallback) | 11 (13) clamp |
| d17 | 8/10 | 16 (17) | 16 (17) |
| d22 | 6/8 | Jacobi (fallback) | 12 (14) clamp |
| d22 | 8/10 | Jacobi (fallback) | 12.5 (14) clamp |

| CUDA host build | R/R_ext | without the clamp | with the clamp |
|---|---|---|---|
| d6 | 6/8 | Jacobi (rejected) | 7 (9) clamp |
| d6 | 8/10 | 6 (6) | 6 (6) |
| d9 | 6/8 | Jacobi (rejected) | 8 (9) clamp |
| d9 | 8/10 | 8 (9) | 8 (9) |
| d13 | 6/8 | Jacobi (rejected) | 9 (11) clamp |
| d13 | 8/10 | Jacobi (rejected) | 8 (9) clamp |
| d17 | 6/8 | Jacobi (rejected) | 11 (13) clamp |
| d17 | 8/10 | Jacobi (rejected) | 10 (11) clamp |

- **Without the clamp 4 of the 10 device cases break down** (2035 atoms at 6/8, 4407 at 6/8, 9137 at 6/8 and 8/10): the first solve stops (`converged=0`), the solve is repeated with Jacobi, a counted GPU fallback, all later solves run on Jacobi.
  This set is smaller than on the CPU (8 of 8), as the Python replay of the second analysis had predicted (the CUDA form tolerates more); the device build has no S, so the CPU's "S not positive definite" rejection does not exist there.
- **With the clamp all 10 run on localinv** (10 to 17 iterations per step, one repair in each of the 4 cases), the charges equal the GPU diag run within 3e-11 e (2035 atoms, 10 steps); `-gpu_strict true` exits with 3 without and 0 with the clamp.
- **Host build:** without the clamp it is rejected in all 8 cases of the table (the sparse Cholesky of G is stricter than the device guards: also at 235 and 741 atoms where the device build works), with the clamp all run (7 to 11 iterations, with S as on the CPU).
- **Unaffected systems:** water cube (1536 atoms), PEO chain, urea/water (6200), graphene 22, PEO/water (2910): the 10 device PPCG lines of every run are identical with and without the clamp.
- **Tests:** new ctest `gfnff_gpu_eeq_localinv_clamp` (skipped without plugin and device); `cli_gfnff_07_eeq_localinv` GPU part (hook modes, `-gpu_strict`) passes unchanged; CPU tests as above.
- **Application with S on the GPU (decision of Dec 19, 2026: the faster form stays the default).** The device build applies z = P G r, the CPU G r - H S^-1 C G r; the CPU-equal form on the GPU is the host build (`-gfnff.dev_localinv_host_build 1`, opt-in). Measured on this GPU (MD, 20 steps of 1 fs, 8 threads, one run each, total time includes the start-up):
  urea/water (6200 atoms, 1400 fragments): device build 12 iterations, 14.7 ms per rebuild, 2.0 s; host build with S 10 iterations, 203 ms per rebuild (S^-1 itself 11.6 ms), 2.4 s;
  PEO + 1500 waters (7320 atoms, 1502 fragments): 15 and 15 iterations, 8.8 against 36.6 ms per rebuild (S^-1 4.9 ms), 2.0 s both. The CPU form saves 0 to 2 iterations and costs 4 to 14 times the rebuild (mostly the block build of G on the host, not S^-1);
  the dense S^-1 grows with nfrag^3 (extrapolated, not measured: about 80 ms at 2700 and 300 ms at 4096 fragments, the code limit `kLocalInvMaxNfrag`). A device-built G with H and S assembled on the device and S^-1 from the host would give the CPU form at about +12 ms per rebuild
  (1400 fragments); not built, because the faster form is the default. The paper has to state that CPU and CUDA device apply G differently.
- **Not done:** the device assembly of S described above; wall time with the clamp on the GPU; multi-GPU split; other GPUs.

## Decisions and their reasons

- **Why a clamp at all.** The measurement series showed 8 of 143 solves falling back to Jacobi, all in one class (compact 3D single fragment, R 6 to 8 bohr),
  with a known cause (negative truncated row sum of an interior atom, section "Second analysis"). A fallback is correct but forfeits the whole gain
  (63 against 9 iterations at 2035 atoms), and in an MD it repeats at every rebuild. The default method of the EEQ paper should not fail on a class of systems it can repair.
- **Why this repair (row-sum clamp) and not another.** It removes the cause instead of covering it, needs no global quantity (a shift needs lambda_min by Lanczos), keeps
  the pattern and the dependence radius R + R_ext (FSAI has reach 2R and depends on the atom order), and was predicted by the replay before it was built (8 to 13 iterations, measured the same).
- **Why only after a guard fired, and why sticky.** On systems that work the clamp would change 0 to 25 % of the rows; on demand every validated run stays bit-identical (167 of 175 runs identical, 8 repaired).
  A system that needed it once needs it at every rebuild, so later builds are clamped at once and the failed first attempt is not repeated.
- **Why the guards stay.** The clamp lifts the k = 0 mode of the symbol; other lattices can be indefinite elsewhere. A repair that fails again falls back to Jacobi as before.
- **Why the plugin ABI is raised (35, then 36).** `EEQSolver`, `LocalInversePreconditioner`, `EEQSolverGPU` and the wrapper changed their layouts; a stale plugin would read wrong offsets. The loader refuses a plugin with another number.
- **Why the GPU got a device kernel and a host path.** The device build exists because the host build is 4 to 14 times slower per rebuild; a repair that left the device would lose that. The host build is shared code (ROCm too) and needed the same repair, because its sparse-Cholesky check of G rejected all 8 cases.
- **Why the faster form stays the default on the GPU (Conrad, Dec 19, 2026).** Speed has to win in the default: the device applies z = P G r, the CPU G r - H S^-1 C G r; the CPU form saves 0 to 2 iterations
  and costs 4 to 14 times the rebuild in the host build (table above). Opt-in: `-gfnff.dev_localinv_host_build 1`. The paper states that CPU and CUDA device apply G differently.
- **Why the guard tests were changed.** The clamp repairs the artificial mode 2 of `gfnff_eeq_ppcg_guards` (G_ii negated for every 10th atom); the guards are therefore tested with the clamp off,
  and with it on modes 1, 3, 4 must stay bit-identical to diag while mode 2 must be repaired. The GPU hook modes (G -> -G, forced true-residual failure) the clamp cannot repair; the existing GPU test is unchanged and passes.
- **Why ROCm was not ported on Dec 19 (history; ported Dec 20, see "ROCm clamp").** No HIP compiler on the development machine; a change to HIP code that was never compiled is a risk without a test. The trait `has_localinv_device_clamp` keeps the new calls out of the HIP instantiation; the shared host path clamps.
- **Why the dumps stay outside the repository.** 7 GB of raw matrices; the repository holds the scripts that reproduce them (`real_run.py`) and the evaluated results (`results_cpp/`).

## Not done, caveats

- The first measurement series used a CPU build; the CUDA clamp is measured in its own section (one GPU), ROCm was not built; the full ctest was not run.
- Generated structures are unrelaxed; one geometry per size; single points and short MD only (no long trajectories, no reactive events).
- Elements: H, C, N, O (plus Na/Cl/Pt/Hg in tiny or charged cases); no large metal systems, no periodic cell (the periodic path uses pcg).
- Of the repairs of fact 8 only the row-sum clamp exists in C++ (section above); shift, FSAI and the others are Python only.
- The hook dump is of the first build only; later rebuilds in MD were counted (iterations, builds, fallbacks) but their G was not analysed.
- The charge of the +2 polymer was passed with `-charge 2`; that it took effect was not checked (the iteration counts do not show it).
- Run directories with the dumps (7 GB) are outside the repo (`/home/conrad/src/claude_curcuma/localinv_runs`); the analysis texts name them.

## ROCm clamp (Dec 20, 2026)

Claude Generated. AI-generated, machine-tested on one RX 9060 XT (gfx1200), n = 1 run per case, no repetition.
Port of the CUDA commit `5bffba19` to `rocm/eeq_solver_hip.hiph`: `k_li_clamp_rowsums_hip`, `liClampRowSumsHip`, sticky clamp after the first repair, the acceptance check as a lambda
(`device_true_residual_check`, covers the FP32 and the FP64 branch), one repeated solve from the saved start `d_li_q0`, `EEQSolverHip::setLocalInverseClamp`, trait `has_localinv_device_clamp` true.
`residual_fallbacks` is counted at the fallback site only (as on CUDA), so a repaired first failure is not a fallback.
Test `gfnff_rocm_eeq_localinv_clamp` (`check_eeq_localinv_clamp_gpu.py <binary> rocm`), the two generated diamond crystals, 9 checks, all passed:
2035 atoms at 6/8 bohr without the clamp the device CG breaks down (Jacobi re-solve, `-gpu_strict true` exit 3); with the clamp one repair, no fallback,
device solves 12, 10, 10, 10, 10, 10, 10, 10, 10, 10 iterations, charges equal the diag run within 3.8e-11 e (10 steps), `-gpu_strict true` exit 0;
235 atoms host build: rejected without, repaired with the clamp (iterations 9, 7, ...), charges within 3.7e-11 e.
Not measured: wall time with the clamp on ROCm, other GPUs, multi-GPU, the FP32 branch of the check in a case that needs the repair (the 2035-atom case does not say which branch ran).
