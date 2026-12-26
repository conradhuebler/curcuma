# EEQ local-inverse preconditioner: what can be shown about its locality (Dec 19, 2026)

AI-generated analysis (🤖) and measurement; the measurements are ⚙️ machine-run in a **Python re-implementation**
(`scripts/localinv_locality/`), not in the C++ code. No human review yet. Origin: a referee may ask for proof that the
`localinv` preconditioner (`-eeq_solver.eeq_ppcg_precond localinv`, `EEQSolver::buildLocalInverse`) is local. The first
draft of the argument (Claude, from reading the code) had three errors that a second pass (Fable agent, same session,
checked against the code and the Python model) found; the corrected state is below.

## Verdict on the first draft

| # | Statement of the draft | Verdict |
|---|---|---|
| 1 | G_ij = 0 for r_ij > R; row i of G depends only on A[E_i,E_i] | Pattern: true. Dependence: **wrong for the symmetrised G**; it is R + R_ext (see below) |
| 2 | A = diag(eta) + J is SPD with lambda_min >= min eta, so the local Cholesky never fails | **Wrong as stated**: gam is negative (H -0.448, C -0.026, O -0.031); only the Gaussian part J (diagonal included) is positive semidefinite |
| 3 | A^-1 is short-ranged by Thomas-Fermi screening, length ~1.4 bohr | Derivation correct (kappa^2 = 4 pi n / eta), conclusion **not valid** for the relevant systems (below) |
| 4 | P_G with G = A^-1 is the exact constrained inverse (PAP)^+ on null(C); measure K = (PAP)^+, not A^-1 | True (max deviation 4e-15 to 3e-14 in six runs); K is the right quantity |
| 5 | (A_EE)^-1 = N_EE - N_{E,Ebar} (N_{Ebar,Ebar})^-1 N_{Ebar,E}, N = A^-1 | True; the bound with lambda_max(A) is correct but useless (lambda_max grows with N) |
| 6 | No general decay theorem applies | True (Demko-Moss-Smith needs a sparse matrix, Jaffard needs decay exponent > dimension; 1/r has 1) |
| 7 | kappa <= (1+rho)/(1-rho), rho = ||E|| lambda_max(A) | **Empty**: ||E||_inf lambda_max(A) is 3.4 to 60 for localinv and 200 or more for Jacobi (needs < 1) |
| 8 | P_G as a whole is not local (S^-1 dense) | True: S is 4.4 % filled, S^-1 is full and decays algebraically |

## What can be proven

1. **Sparse pattern.** Every stored entry has r_ij <= R (filter `r2 <= R2` in `buildLocalInverse`), so the number of
   entries per row is bounded at bounded atomic density; storage and one application of G cost O(N).
2. **Finite dependence range R + R_ext.** Row i of the unsymmetrised Gl uses only A elements between atoms within R_ext
   of i. G_ij = (Gl_ij + Gl_ji)/2 with r_ij <= R, and Gl_ji uses atoms within R_ext of j, so every atom involved is
   within R + R_ext of i (triangle inequality; 18 bohr at the defaults 8/10). Moving atoms farther away leaves the row
   bitwise unchanged (measured: 508 of 508 rows, `results/out_d.txt`). The same holds for Gl with R_ext (822 of 822).
3. **Cost of the build** O(N n_ext^3), independent per atom (code reading; the result does not depend on the thread count).
4. **Correctness does not depend on G.** The stopping test is on the projected residual of A itself; a converged result
   is right for any G, G only steers the iteration count.
5. **Constraints cannot hurt.** For SPD G the spectrum of P_G A on null(C) lies inside [lambda_min(GA), lambda_max(GA)]
   (Rayleigh quotient on a subspace). Observed in every measurement.
6. **Ideal limit.** P_G with G = A^-1 equals (PAP)^+ on null(C).

## What cannot be proven (with what is available)

- That G is close to A^-1; that G is positive definite (CPU path does not check, the CG guards fall back to Jacobi,
  `gfnff_eeq_ppcg_guards`); that the iteration count is independent of N for every system class.
- A is not SPD for every geometry: the 2x2 block of an atom pair has a negative eigenvalue below about 1.0 bohr (H-H),
  0.8 bohr (O-H, C-H) (`results/out_spd.txt`). At ordinary distances A was positive definite (lambda_min 0.26 in water of
  1029 atoms and in C340H682); that is a finding, not a theorem. Where A is SPD every principal submatrix is, so the
  local Cholesky can fail only where A itself is not SPD. `eeq_distance_cutoff > 0` removes the Gram structure.

## Decay measurements (Python model, water cube 1029 atoms, 343 molecules, 1 g/cm^3, one geometry)

- A^-1: the **median** of |A^-1_ij| decays exponentially (8.7e-2 at 3.5 bohr, 6.4e-6 at 18.5 bohr, length about
  1.6 bohr); the **maximum** decays only algebraically (1.6e-2 at 12.5 bohr, 7.6e-4 at 42.5 bohr). Cause not separated
  (surface atoms of the finite droplet suspected, not tested).
- K = (PAP)^+ with molecule constraints decays like r^-3 (median 1.3e-3 at 15.5 bohr, 6.4e-5 at 42.5 bohr). The system
  with fixed molecular charge is a dielectric, not a conductor, so the Thomas-Fermi picture (draft item 3) does not apply.
- C340H682 as one fragment: A^-1 decays algebraically too (maximum 1.5e-3 at 42 bohr).
- Diluted water (8 A lattice): A^-1 long-ranged (median 2.2e-2 at 12.5 bohr), K about ten times smaller. All localinv
  settings give the same result there only because every block is one molecule (block 3 atoms) -- a trivial case.
- P_G has entries beyond R (5.9e-2 at 9.5 bohr, 5e-5 at 42.5 bohr) and reproduces the algebraic tail of K;
  S^-1 (fragment centres) 0.18 at 3.5 bohr, 2.2e-4 at 42.5 bohr (`results/out_pg.txt`).

So the preconditioner is not effective because A^-1 is sparse. It is effective because it captures the short-range part,
which the spectrum shows.

## Spectrum of P_G A on null(C), water 1029 atoms (`results/out_w1029*.txt`)

| Preconditioner | 343 molecule fragments: eigenvalues, kappa | One fragment: kappa | nnz per row of G |
|---|---|---|---|
| Jacobi | 0.313-0.733, 2.34 | 49 | 1 |
| localinv 4/6 | 0.877-1.242, 1.42 | 11.0 | 4 |
| localinv 6/8 | 0.943-1.163, 1.23 | 4.8 | 11 |
| localinv 8/10 | 0.980-1.084, 1.11 | 2.24 | 27 |
| localinv 10/12 | 0.990-1.038, 1.05 | 1.61 | 49 |

- C340H682 as one fragment: kappa 41 (Jacobi), 8.0, 2.55, 2.77, 2.17 -- **not monotone in R**.
- lambda_max(A) on null(C) with molecule fragments: 0.659 (375 atoms), 0.653 (1029 atoms); with one fragment 12.7 (1029
  atoms) and growing. Only two sizes; no bound proven.
- G was positive definite in every case, but lambda_min(G) falls with R (0.41 to 0.065, water, one geometry).
- Unconstrained, lambda_max(A) grows with N (25 at 375, 49 at 1029 atoms); this is why the bound of draft item 7 fails.

## CG iterations at constant density (`results/out_c_*.txt`, tolerance 1e-12 (|b|+1), cold start q = 0)

| System (N) | Jacobi | 4/6 | 6/8 | 8/10 | 10/12 |
|---|---|---|---|---|---|
| Water, molecule fragments (192 / 1029 / 5184) | 15 / 15 / 16 | 10 / 11 / 11 | 8 / 9 / 9 | 7 / 7 / 8 | 5 / 6 / 7 |
| Water, one fragment (375 / 1029 / 5184) | 43 / 58 / 90 | 23 / 31 / 48 | 16 / 21 / 33 | 11 / 14 / 20 | 9 / 11 / 15 |
| Alkane, one fragment (152 / 1202 / 4802) | 29 / 51 / 62 | 13 / 23 / 28 | 8 / 12 / 15 | 7 / 12 / 14 | 7 / 10 / 13 |
| Alkane in water (620 / 5129) | 27 / 32 | 14 / 15 | 10 / 12 | 9 / 10 | 7 / 8 |

With molecule fragments the count is practically independent of N (Jacobi is already good there). With one large
fragment it grows slowly for both preconditioners; cause not explained. Charges of Jacobi and localinv agree to 4e-11
or better in every run.

## Wording that the evidence supports

- "G is local by construction: G_ij = 0 for r_ij > R, and row i depends only on matrix elements between atoms within
  R + R_ext of atom i. At bounded density, entries per row and build cost per atom are independent of N. Displacing
  distant atoms leaves the rows bitwise unchanged."
- "G only enters as a preconditioner; the stopping test uses the projected residual of the full matrix A."
- "We do not claim that A^-1 is sparse. With fragment charge constraints the constrained inverse decays algebraically
  (about r^-3 in our tests). The preconditioner works because it captures the short-range part: for [systems] the
  eigenvalues of the preconditioned operator on null(C) lie in [a, b]." (numbers from C++ runs, not from this file)
- Do not write: "A^-1 is short-ranged / exponentially decaying" in general; "A is SPD since lambda_min >= min eta"; "the
  preconditioner is local" without noting that the projection S^-1 is global; "iteration count independent of N" without
  the system class.
- Definiteness: "A was positive definite for all structures examined; this is not guaranteed for arbitrary geometries,
  since the fitted hardness parameters are negative for several elements. A failed local factorisation or a breakdown in
  the CG triggers a fallback to the diagonal preconditioner."

## Not done / open

- **C++ measurement:** done the same day, see [EEQ_LOCALINV_CPP_MEASUREMENTS_2026-12.md](EEQ_LOCALINV_CPP_MEASUREMENTS_2026-12.md) (dump hook `-gfnff.dev_localinv_dump`); it confirms R + R_ext and corrects two points of this document: the symmetrisation is not involved in the fallbacks, and the fallback concerns the default path.
- Parameters: gam/alpha/chi (H, C, O) from `gfnff_par.h`, charge factors from `eeq_solver.cpp` (~1467). Phase-1 charges of
  water (O -0.6, H +0.3) are guesses; right-hand side is -chi only; synthetic, non-equilibrated water lattice, n = 1 per size.
- Not tested: ions, metals, charged fragments, protein/polymer fragments of real size, GPU device builds (CUDA/ROCm),
  periodic path (uses pcg), matrix cache (`m_matrix_rebuild_eps`), reuse of a stale G up to `eeq_localinv_rebuild_bohr`
  (1.0 bohr; pattern then belongs to the build geometry, pairs up to about R + 2 bohr can be occupied), atom order
  (relabelling changes G by 3e-15, not bitwise: block order follows the atom index).
- The expectation that K, not A^-1, is the quantity that matters is confirmed for the diluted case only.
- Literature, from memory of the agent, **not looked up**: Demko, Moss, Smith, Math. Comp. 43 (1984) 491; Benzi and Razouk,
  ETNA 2007; Jaffard (1990); Nistor and Mueser, Phys. Rev. B 79, 104303 (2009); Warren, Davis, Patel, J. Chem. Phys. 128,
  144110 (2008); Kolotilina and Yeremin, SIAM J. Matrix Anal. Appl. 14 (1993) 45; Schaefer, Katzfuss, Owhadi, SIAM J. Sci.
  Comput. (2021); O'Hearn, Alperen, Aktulga, SIAM J. Sci. Comput. 42 (2020). Whether the assumptions of Schaefer et al.
  cover a 3D Coulomb kernel is unchecked. Check every reference before citing.

## Reproduction

`scripts/localinv_locality/`: `li.py` (matrix, local build, projected PCG), `run_ab.py <system>` (decay, spectra),
`run_c.py <mode>` (iterations), `run_d.py` (perturbation test), `run_pg.py`, `run_spd.py`; raw outputs in `results/`.
Re-run at the final location and compared with the stored output: `run_d.py`, `run_pg.py`, `run_ab.py w375` identical,
`run_spd.py` written then. Not re-run there: `run_c.py` and the other `run_ab.py` systems (their outputs are from the
agent's run in the scratch directory).
