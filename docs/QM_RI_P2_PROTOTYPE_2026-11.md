# RI-JK beyond N^4, phase P2: local RI-K with a selection fixed after the first builds (SCF probe, kernel-rate probe, time model) (Nov 21, 2026)

> 🤖 AI-run probes, ⚙️ machine-run only (n per number stated). Nothing here is ✅ TESTED. One machine (Intel Core
> Ultra 9 285K, 8P+16E, AVX2, 24 threads, MKL 2026.0 sequential, 256 GB), shared with other sessions during the whole
> campaign. No product code was changed and nothing was built into curcuma: the SCF is a numpy probe on PySCF
> integrals, the kernels are a throwaway C++ harness on random numbers with measured selections (section 8). No
> literature search (operator decision); "local RI-K" is a working name. Human review is pending.

Phase P2 of the research project "RI-JK beyond N^4" (plan: vault note `Projekte/curcuma RI-JK jenseits N^4`, key
figures K1-K9 there; P0/P1: [QM_RI_P1_ANALYSIS_2026-11.md](QM_RI_P1_ANALYSIS_2026-11.md)). P1 left one candidate, H2:
build K from the blocks of X = B L in local orbitals that are above a threshold tau, with the selection fixed after
the first SCF builds. P1 named two open points: does the SCF then need more iterations (K3; the existing occ-RI-K code
needed 21 instead of 15 on the sugar complex and failed with def2-TZVP), and can a block-sparse kernel run at about
half the rate of the dense one. Gate for P3 (task definition of P2): at two system classes at once (a) iterations <=
dense RI-JK + 1 (K3), (b) |E - E(dense RI-JK)| <= 5e-7 Eh/atom (K4), and (c) a credible time path to
R = t_RI / t_exact <= 0.8 at C64H130/def2-SVP (exact 100.0 s, dense RI-JK 120.1 s, 24 threads, P1 Part A).

**Every statement names its system class**: water = (H2O)40, sugar = aaa-bglc.conf76 (117 atoms, host-guest complex
with a sugar), chain = C16H34, C32H66, C64H130.

## 0. Result in short

- **K3 (iterations): met on all three classes.** With the selection fixed at build 1, 2 or 3 and kept, the probe SCF
  needs exactly the iterations of its dense reference at tau = 1e-6 and 1e-5: 11 (11) on (H2O)40, 15 (15) on
  aaa-bglc, 11 (11) on C16H34/def2-TZVP, 11 (11) on C32H66 (section 2). The orbital gradient follows the dense run
  build by build. The control that re-localises and re-selects at every build does not converge in 40 builds on
  C16H34/def2-TZVP and needs 14 instead of 11 on C32H66: a moving selection reproduces the earlier failures, the
  fixed one does not show them.
- **K4 (energy): met with a margin.** tau = 1e-6: |E - E_dense| <= 8e-10 Eh/atom with the selection from build 2 or 3
  (2.1e-9 from the guess); tau = 1e-5: <= 1e-7 Eh/atom (worst: aaa-bglc, 9.8e-8); tau = 1e-4 fails K4 (7e-7 .. 5e-6
  Eh/atom).
- **Do not truncate the factor.** Dropping factor blocks below the threshold saves nothing at 1e-6 and less than one
  percentage point of the X flops at 1e-5, where it breaks the SCF (C32H66 21 instead of 11 iterations, C16H34/def2-TZVP
  no convergence; section 2).
- **Flop fractions at C64H130 are now measured**, not extrapolated: tau = 1e-6 keeps 19.4 % of the useful X flops and
  5.1 % of the rank-update flops (P1 extrapolation: 21 % and 6.0 %), section 3.
- **The selection has no product structure.** The rows kept for (aux atom, orbital) depend on the aux atom; a kernel
  "per orbital, one row set" would be dense. The kernel works per (aux group, orbital) with 110-130 fit functions
  per group (section 3).
- **Kernel rate (section 4, C++ harness, 24 threads, n = 5).** Local X step 490-600 GF/s, local rank update 360-540
  GF/s at tau = 1e-6 (dense kernels of curcuma: 872 and 817-847 GF/s). In time: (H2O)40 0.67 + 0.76 s against 1.62 +
  1.00 s dense; C64H130 0.73 + 0.57 s against 2.50 + 5.45 s dense. The harness stores both triangles of the pair
  columns: twice the tensor memory of the column-compact tensor (K6 not met as probed).
- **Time model (section 5).** C64H130: R = 0.60 at tau = 1e-6 (0.56 at 1e-5), from the measured baseline, two dense
  builds and nine local builds at the measured kernel times. (H2O)40: R = 0.82 at tau = 1e-6, 0.63 at 1e-5.
  Localisation, tracking and the tensor re-layout are not in these numbers (not measured in a kernel).
- **Gate: (a) met, (b) met, (c) met for C64H130.** Recommendation: P3, with the restrictions of section 6. For
  (H2O)40 the bound R <= 0.8 holds at tau = 1e-5 only.
- Contradictions with P1 and the plan: section 7.

## 1. What was probed

Notation as in P1 (section 2 there): B^Q_mk the fitted tensor, P = L L^T, X^Q = B^Q L, K = sum_Q X^Q X^Q^T,
F = h + J - K/2. Blocks: (aux atom A, AO atom M, orbital i).

    builds 1 .. s-1   dense, canonical orbitals
    build s           dense, but in local orbitals W of its input density (K is the same matrix); it records
                      w[A, M, i] = max |X^Q_mi| (Q on A, m on M) and fixes the selection S = { w > tau }
    builds > s        L(P) = sqrt(2) C~ (C~^T S C~)^-1/2,  C~ = (P/2) S W        (L L^T = P exactly, W frozen)
                      K~ = sum over the blocks in S of X X^T;  J dense;  F = h + J - K~/2;  E with K~

s = "dense builds" in the tables; s = 1 takes the selection from the guess density, s = 2 from the density after one
iteration. The task text calls K~ "a fixed linear operator of P". It is not linear: L(P) contains the inverse square
root of the tracking overlap. It is a smooth map of P without selection events after build s (P1, 4.3); whether that
is enough for DIIS is what the runs test.

Probe SCF (`p2scf.py`, section 8): RHF, idempotent atomic guess, DIIS on F with 8 vectors from the second build on, no
damping, convergence test as curcuma's `scf_convergence auto` with the verified stop (after build n:
|E_n - E_(n-1)| < 1e-8, ||X^T (F P S - S P F) X||_F < 1e-5, ||P_n - P_(n-1)||_F < 1e-4). The dense reference is the same
loop with every build dense. Dense probe against curcuma `-qm.ri jk` (P1, Part A): iterations (H2O)40 11 against 12,
aaa-bglc 15 against 15, C32H66 11 against 11; energies agree to 3e-8 .. 3e-7 Eh (P1, 4.4: the basis data of
the two programs differ in the last digits). **K3 and K4 are judged against the dense run of the same probe.**

## 2. Part A: SCF runs

Base run per system: tau = 1e-6, s = 2, Pipek-Mezey orbitals with Mulliken populations ("pmm"), no factor
truncation. Every other row differs from the base run, or from the row with the same tau, in one setting. "X flops" =
useful flops of the selected X step relative to the dense X step on the non-zero pair columns (atom-pair level,
max |(Q|mk)| > 1e-10, as P1 4.4), "rank flops" relative to naux n^2 r. Orbitals: pmm, pmc = Pipek-Mezey with
coefficient populations (the variant of the existing occ-RI-K code), boys, chol = pivoted Cholesky of the density
without any iteration. "largest dropped |X| / tau" and ||K~ - K||_F are taken at the final density (one extra dense
build; in the rows with factor truncation they describe the X selection alone). "|g| rises" = builds whose orbital
gradient is above that of the build before. All n = 1.

| system | tau | dense builds (sel) | orbitals | variant | iterations (dense) | E - E(dense) Eh | per atom | blocks kept % | X flops % | rank flops % | \|\|K~ - K\|\|_F at the end | largest dropped \|X\| / tau | \|g\| rises |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 / def2-SVP | 1e-4 | 2 | pmm | plain | 11 (11) | -8.77e-05 | -7.3e-07 | 9.6 | 11.0 | 2.1 | 1.733e-02 | 2.73 | 0 |
| (H2O)40 / def2-SVP | 1e-5 | 1 | pmm | plain | 11 (11) | -2.60e-06 | -2.2e-08 | 22.9 | 25.7 | 8.6 | 1.525e-03 | 17.30 | 0 |
| (H2O)40 / def2-SVP | 1e-5 | 2 | pmm | plain | 11 (11) | -1.63e-06 | -1.4e-08 | 24.0 | 27.0 | 9.2 | 1.387e-03 | 2.43 | 0 |
| (H2O)40 / def2-SVP | 1e-5 | 3 | pmm | plain | 11 (11) | -9.46e-07 | -7.9e-09 | 23.5 | 26.6 | 9.0 | 1.478e-03 | 1.85 | 0 |
| (H2O)40 / def2-SVP | 1e-6 | 1 | pmm | plain | 11 (11) | -2.57e-07 | -2.1e-09 | 42.4 | 45.9 | 23.8 | 2.260e-04 | 39.90 | 0 |
| (H2O)40 / def2-SVP | 1e-6 | 2 | pmm | plain | 11 (11) | -4.08e-08 | -3.4e-10 | 47.6 | 51.7 | 28.8 | 1.123e-04 | 4.06 | 0 |
| (H2O)40 / def2-SVP | 1e-6 | 3 | pmm | plain | 11 (11) | -3.60e-08 | -3.0e-10 | 46.9 | 51.0 | 28.3 | 1.157e-04 | 2.47 | 0 |
| (H2O)40 / def2-SVP | 1e-6 | 2 | chol | plain | 11 (11) | -5.29e-08 | -4.4e-10 | 47.8 | 51.9 | 29.0 | 1.140e-04 | 5.09 | 0 |
| (H2O)40 / def2-SVP | 1e-6 | 2 | pmm | factor blocks < 1e-06 dropped, mask from the tracked factor of each build | 11 (11) | -4.08e-08 | -3.4e-10 | 47.6 | 51.6 | 28.8 | 1.123e-04 | 4.06 | 0 |
| (H2O)40 / def2-SVP | 1e-4 | 2 | pmm | corrected | 11 (11) | -2.93e-05 | -2.4e-07 | 9.6 | 11.0 | 2.1 | 4.039e-03 | 2.72 | 0 |
| (H2O)40 / def2-SVP | 1e-5 | 2 | pmm | corrected | 11 (11) | -7.83e-07 | -6.5e-09 | 24.0 | 27.0 | 9.2 | 4.878e-04 | 2.43 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-4 | 2 | pmm | plain | 15 (15) | +6.13e-04 | +5.2e-06 | 11.8 | 17.0 | 5.2 | 2.003e-02 | 4.31 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-5 | 2 | pmm | plain | 15 (15) | +1.15e-05 | +9.8e-08 | 32.0 | 41.8 | 22.1 | 1.208e-03 | 5.82 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-5 | 3 | pmm | plain | 15 (15) | +1.09e-05 | +9.3e-08 | 30.3 | 39.6 | 20.0 | 1.293e-03 | 3.13 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-6 | 1 | pmm | plain | 15 (15) | +7.21e-08 | +6.2e-10 | 64.2 | 73.7 | 57.1 | 8.245e-05 | 23.58 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-6 | 2 | pmm | plain | 15 (15) | +9.10e-08 | +7.8e-10 | 59.7 | 69.8 | 51.3 | 7.404e-05 | 6.35 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-6 | 3 | pmm | plain | 15 (15) | +8.12e-08 | +6.9e-10 | 57.4 | 67.5 | 48.3 | 7.807e-05 | 4.95 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-6 | 2 | chol | plain | 15 (15) | -5.60e-09 | -4.8e-11 | 72.8 | 81.5 | 67.6 | 5.487e-05 | 6.82 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-6 | 2 | pmm | factor blocks < 1e-06 dropped, mask from the tracked factor of each build | 15 (15) | +9.09e-08 | +7.8e-10 | 59.7 | 69.8 | 51.3 | 7.404e-05 | 6.35 | 0 |
| aaa-bglc.conf76 / def2-SVP | 1e-4 | 2 | pmm | corrected | 15 (15) | -8.57e-05 | -7.3e-07 | 11.8 | 17.0 | 5.2 | 4.626e-03 | 4.20 | 0 |
| C16H34 / def2-TZVP | 1e-4 | 2 | pmm | plain | 12 (11) | +3.42e-05 | +6.8e-07 | 23.2 | 38.2 | 20.1 | 9.695e-03 | 1.78 | 0 |
| C16H34 / def2-TZVP | 1e-5 | 1 | pmm | plain | 11 (11) | +1.50e-07 | +3.0e-09 | 55.2 | 70.2 | 54.1 | 3.802e-04 | 5.06 | 0 |
| C16H34 / def2-TZVP | 1e-5 | 2 | pmm | plain | 11 (11) | +1.88e-07 | +3.8e-09 | 44.8 | 61.6 | 43.1 | 6.172e-04 | 2.29 | 0 |
| C16H34 / def2-TZVP | 1e-5 | 3 | pmm | plain | 11 (11) | +8.13e-08 | +1.6e-09 | 43.6 | 59.2 | 39.5 | 6.864e-04 | 1.22 | 0 |
| C16H34 / def2-TZVP | 1e-6 | 1 | pmm | plain | 11 (11) | +1.70e-09 | +3.4e-11 | 78.1 | 87.0 | 77.5 | 6.319e-06 | 2.91 | 0 |
| C16H34 / def2-TZVP | 1e-6 | 2 | pmm | plain | 11 (11) | -2.50e-09 | -5.0e-11 | 66.7 | 79.8 | 66.4 | 2.728e-05 | 3.11 | 0 |
| C16H34 / def2-TZVP | 1e-6 | 3 | pmm | plain | 11 (11) | -7.30e-09 | -1.5e-10 | 64.9 | 77.8 | 63.2 | 3.418e-05 | 1.42 | 0 |
| C16H34 / def2-TZVP | 1e-6 | 2 | pmc | plain | 11 (11) | +3.10e-09 | +6.2e-11 | 76.1 | 87.2 | 76.5 | 8.498e-06 | 2.78 | 0 |
| C16H34 / def2-TZVP | 1e-6 | 2 | boys | plain | 11 (11) | -9.00e-10 | -1.8e-11 | 60.7 | 73.3 | 56.3 | 3.254e-05 | 2.67 | 0 |
| C16H34 / def2-TZVP | 1e-6 | 2 | chol | plain | 11 (11) | +4.60e-09 | +9.2e-11 | 78.6 | 87.2 | 77.2 | 3.975e-05 | 3.36 | 0 |
| C16H34 / def2-TZVP | 1e-5 | 2 | pmm | factor blocks < 1e-05 dropped, mask from the tracked factor of each build | >40 (11) | - | - | 44.8 | 60.8 | 43.1 | 6.172e-04 | 2.29 | 12 |
| C16H34 / def2-TZVP | 1e-6 | 2 | pmm | factor blocks < 1e-06 dropped, mask from the tracked factor of each build | 11 (11) | -2.50e-09 | -5.0e-11 | 66.7 | 79.8 | 66.4 | 2.728e-05 | 3.11 | 0 |
| C16H34 / def2-TZVP | 1e-5 | 2 | pmm | factor blocks < 1e-05 dropped, mask frozen at build s | >40 (11) | - | - | 44.8 | 60.8 | 43.1 | 6.171e-04 | 2.29 | 12 |
| C16H34 / def2-TZVP | 1e-4 | 2 | pmm | corrected | 11 (11) | +5.37e-06 | +1.1e-07 | 23.2 | 38.2 | 20.1 | 2.529e-03 | 1.77 | 0 |
| C16H34 / def2-TZVP | 1e-6 | - | pmm | relocalised and reselected every build | >40 (11) | - | - | 62.0 | 75.1 | 59.2 | - | - | 14 |
| C32H66 / def2-SVP | 1e-4 | 2 | pmm | plain | 11 (11) | +1.25e-04 | +1.3e-06 | 8.1 | 13.9 | 3.6 | 9.764e-03 | 1.41 | 0 |
| C32H66 / def2-SVP | 1e-5 | 1 | pmm | plain | 11 (11) | +1.49e-06 | +1.5e-08 | 22.4 | 33.5 | 15.0 | 7.805e-04 | 3.25 | 0 |
| C32H66 / def2-SVP | 1e-5 | 2 | pmm | plain | 11 (11) | +7.37e-07 | +7.5e-09 | 18.1 | 26.8 | 9.6 | 9.680e-04 | 1.56 | 0 |
| C32H66 / def2-SVP | 1e-5 | 3 | pmm | plain | 11 (11) | +1.15e-06 | +1.2e-08 | 17.3 | 25.0 | 8.2 | 9.471e-04 | 1.26 | 0 |
| C32H66 / def2-SVP | 1e-6 | 1 | pmm | plain | 11 (11) | +1.30e-09 | +1.3e-11 | 40.6 | 53.6 | 33.0 | 5.038e-05 | 3.01 | 0 |
| C32H66 / def2-SVP | 1e-6 | 2 | pmm | plain | 11 (11) | +3.10e-09 | +3.2e-11 | 32.2 | 43.3 | 21.7 | 9.753e-05 | 2.15 | 0 |
| C32H66 / def2-SVP | 1e-6 | 3 | pmm | plain | 11 (11) | +2.48e-08 | +2.5e-10 | 30.3 | 40.4 | 18.8 | 1.023e-04 | 1.56 | 0 |
| C32H66 / def2-SVP | 1e-6 | 2 | pmc | plain | 11 (11) | +2.04e-08 | +2.1e-10 | 34.3 | 45.6 | 23.2 | 1.131e-04 | 1.87 | 0 |
| C32H66 / def2-SVP | 1e-6 | 2 | boys | plain | 11 (11) | +1.86e-08 | +1.9e-10 | 28.0 | 36.3 | 15.4 | 5.929e-05 | 2.09 | 0 |
| C32H66 / def2-SVP | 1e-6 | 2 | chol | plain | 11 (11) | +8.80e-09 | +9.0e-11 | 42.9 | 53.9 | 33.6 | 7.900e-05 | 2.04 | 0 |
| C32H66 / def2-SVP | 1e-5 | 2 | pmm | factor blocks < 1e-05 dropped, mask from the tracked factor of each build | 21 (11) | +7.40e-07 | +7.5e-09 | 18.1 | 26.4 | 9.6 | 9.680e-04 | 1.56 | 4 |
| C32H66 / def2-SVP | 1e-6 | 2 | pmm | factor blocks < 1e-06 dropped, mask from the tracked factor of each build | 11 (11) | +3.00e-09 | +3.1e-11 | 32.2 | 42.9 | 21.7 | 9.753e-05 | 2.15 | 0 |
| C32H66 / def2-SVP | 1e-5 | 2 | pmm | factor blocks < 1e-05 dropped, mask frozen at build s | 11 (11) | +7.36e-07 | +7.5e-09 | 18.1 | 26.4 | 9.6 | 9.680e-04 | 1.56 | 0 |
| C32H66 / def2-SVP | 1e-4 | 2 | pmm | corrected | 11 (11) | +4.73e-06 | +4.8e-08 | 8.1 | 13.9 | 3.6 | 2.295e-03 | 1.41 | 0 |
| C32H66 / def2-SVP | 1e-6 | - | pmm | relocalised and reselected every build | 14 (11) | +2.08e-08 | +2.1e-10 | 29.8 | 39.8 | 18.1 | - | - | 1 |

Reading:

- **K3.** tau = 1e-6 and 1e-5, s = 1, 2, 3, all four localisations: the iteration count is that of the dense run on
  every system, and the orbital gradient per build agrees with the dense run to the two digits written to the table
  file (largest deviation 3 % in one build, aaa-bglc, tau = 1e-5, s = 3). tau = 1e-4: +1 on C16H34/def2-TZVP, +0 on
  the other three systems.
- **K4.** The error of the converged energy has the size of the first-order estimate dE1 = -1/4 Tr(P dK) of P1 4.4
  (aaa-bglc, 1e-6: +9.1e-8 Eh against dE1 = +8.4e-8; (H2O)40, 1e-5: -1.6e-6 against -2.2e-6): <= 8e-10 Eh/atom at 1e-6
  with s = 2 or 3, <= 1e-7 at 1e-5, above the limit at 1e-4 (7e-7 .. 5e-6).
- **Point of the selection.** s = 1 (guess density) converges like s = 2 and 3 on all systems, although blocks up to
  40 tau ((H2O)40) and 24 tau (aaa-bglc) are dropped at the final density, as P1 4.6 predicted; its energy error is
  six times that of s = 2 on (H2O)40 at 1e-6 (2.1e-9 against 3.4e-10 Eh/atom) and equal or smaller on the other
  systems, where the guess selection keeps more blocks (aaa-bglc 64 % against 60 %, C16H34/def2-TZVP 78 % against
  67 %); at 1e-5 it is up to twice that of s = 2 (C32H66 1.5e-8 against 7.5e-9). s = 2 is the safe choice; s = 3
  changes nothing measurable.
- **Localisation.** All four kinds converge like the dense run at tau = 1e-6 (pmm, pmc, boys, chol on the two
  chains; pmm and chol on (H2O)40 and aaa-bglc), with energy errors <= 8e-10 Eh/atom. They differ in flops (rank
  flops kept, C32H66: boys 15.4 %, pmm 21.7 %, pmc 23.2 %, chol 33.6 %; aaa-bglc: pmm 51.3 %, chol 67.6 %; (H2O)40: pmm
  28.8 %, chol 29.0 %). The pivoted Cholesky factor, which needs no iteration, is as good as Pipek-Mezey on the water
  cluster and keeps a third (aaa-bglc) to a half (C32H66) more rank flops elsewhere. The localisation is not a convergence
  question.
- **Factor truncation** (blocks (AO atom K, orbital i) with max |L| below the threshold left out of X = B L).
  At 1e-6 it changes neither the flops (X flops 42.9 against 43.3 % on C32H66, less on the other three systems) nor
  the result. At 1e-5 it saves 0.2-0.8 percentage points of the X flops and breaks the SCF: C32H66 21 instead of 11
  iterations and C16H34/def2-TZVP no convergence in 40 builds when the mask is re-evaluated from the tracked factor at
  every build. With the mask frozen at build s C32H66 converges in 11, C16H34/def2-TZVP still does
  not (|g| stays at 2e-4, the energy 1e-6 Eh below the dense one; not analysed further). The X-block selection at the
  same threshold is harmless on both: a dropped factor block enters every X element of its orbital, a dropped X
  block only itself. Consequence: select on X only.
- **Control: moving selection.** Re-localising (from the pivoted-Cholesky start) and re-selecting at every build, tau
  = 1e-6: no convergence in 40 builds on C16H34/def2-TZVP (energy converged to 1e-10 Eh, |g| stays at 6e-5 .. 1e-4,
  14 builds with a rising |g|), 14 instead of 11 iterations on C32H66 (K3 violated by 3). Not run on (H2O)40 and
  aaa-bglc (the numpy localisation of aaa-bglc takes 2-4 minutes per build). This is the behaviour reported for the
  occ-RI-K prototype ([QM_RI_OCCK_2026-11.md](QM_RI_OCCK_2026-11.md)) and for the INACTIVE `-qm.ri_occ_threshold` code,
  whose selection moves until max |dP| < 1e-2 (P1 4.7: 21 instead of 15 iterations on aaa-bglc at 1e-6, no convergence
  with def2-TZVP). With the selection fixed at build 2 the probe needs 15 on aaa-bglc and 11 on C16H34/def2-TZVP. That
  the existing code fails for this reason is an inference: it was not changed or re-run.
- **Corrected variant** K~(P) + [K - K~](P_ref), P_ref = the input density of build s: not needed for K3 at tau <=
  1e-5. The correction is a by-product of build s (K and K~ come from the same X) and costs no build. Run at tau =
  1e-4, where the plain variant fails K4: the iteration count is that of the dense run on all four systems (the +1
  of C16H34/def2-TZVP is gone), the error falls by a factor 3 to 27 and still fails K4 on aaa-bglc (-7.3e-7 Eh/atom;
  (H2O)40 -2.4e-7, C16H34/def2-TZVP +1.1e-7, C32H66 +4.8e-8). At 1e-5 on (H2O)40 it halves the error (-6.5e-9
  against -1.4e-8 Eh/atom). It does not make 1e-4 usable, and section 4 shows that 1e-4 buys no time.

## 3. Flop fractions and the structure of the selection

**C64H130/def2-SVP, measured** (`bigsel.py`: the protocol of s = 2 with one RI-JK build from the guess (PySCF density
fitting), Pipek-Mezey (Mulliken) orbitals of the resulting density, block maxima computed one AO atom at a time; the
script reproduces the selection of `p2scf.py` on C8H18 to all printed digits, and C32H66 as well):

| system | tau | blocks kept % | (A, i) pairs kept % | X flops % | rank flops % | P1 value (X / rank %) |
|---|---|---|---|---|---|---|
| C64H130 | 1e-4 | 2.9 | 47.7 | 5.2 | 0.6 | 4.5 / 0.6 (extrapolated) |
| C64H130 | 1e-5 | 6.7 | 79.7 | 10.7 | 1.9 | 11.1 / 2.0 (extrapolated) |
| C64H130 | 1e-6 | 13.6 | 96.4 | 19.4 | 5.1 | 21 / 6.0 (extrapolated) |
| C64H130 | 1e-7 | 22.7 | 100.0 | 30.2 | 10.9 | 35 / 14 (extrapolated) |
| C32H66 | 1e-6 | 32.2 | 99.4 | 43.3 | 21.7 | 39.4 / 18.2 (selection at the converged density) |
| (H2O)40 | 1e-6 | 47.6 | 99.9 | 51.7 | 28.8 | 50.9 / 28.3 (converged density) |
| (H2O)40 | 1e-5 | 24.0 | 97.0 | 27.0 | 9.2 | 26.0 / 9.0 |
| aaa-bglc | 1e-6 | 59.7 | 100.0 | 69.8 | 51.3 | 67.1 / 47.7 |
| aaa-bglc | 1e-5 | 32.0 | 97.3 | 41.8 | 22.1 | 39.0 / 19.6 |

The extrapolation of P1 for C64H130 holds; a selection from the density after one iteration keeps 0.5-4 percentage
points more than one from the converged density. On aaa-bglc (117 atoms, compact) the local build saves half of the
rank update and 30 % of the X step at 1e-6: this class gains little, and its dense RI-JK is already at R = 0.51.

**No product structure** (`selstruct.py`, selections of s = 2). Rows = basis functions of the kept AO atoms of one
(aux atom, orbital) pair:

| system | tau | rows per (A, i), mean | rows kept for more than 90 % of the fit functions | rows kept for at least one aux atom | n | rank flops %: selection / "core x core" only |
|---|---|---|---|---|---|---|
| (H2O)40 | 1e-6 | 450 | 219 | 919 | 960 | 28.8 / 6.1 |
| (H2O)40 | 1e-5 | 225 | 73 | 698 | 960 | 9.2 / 0.9 |
| aaa-bglc | 1e-6 | 665 | 454 | 1070 | 1080 | 51.3 / 20.7 |
| C64H130 | 1e-6 | 218 | 88 | 778 | 1546 | 5.1 / 0.5 |
| C64H130 | 1e-5 | 109 | 17 | 562 | 1546 | 1.9 / 0.0 |

The union of the kept rows of an orbital over all aux atoms is most of the basis (rank update "per orbital with its
union rows": 92 % of dense on (H2O)40 at 1e-6), and the rows common to nearly all aux atoms carry a small part of
the flops. X^Q_mi is large when m is near the orbital, with a slow decay in the distance of Q (P1 4.4), and also when
m is far out in the orbital tail but close to Q; the selection is a genuine three-index pattern. A kernel therefore
has one row list per (aux block, orbital block).

**Coarser blocks cost flops.** The kernel wants more than 18-77 fit functions per block (the atoms). Selection at
tau = 1e-6 after merging (a block is kept when any member is kept):

| system | aux atoms, single orbitals (X / rank %) | aux groups = heavy atom with its hydrogens (110-130 functions) | + orbital pairs with the most similar row sets | + orbital blocks per heavy-atom group (3-5 orbitals) | + AO blocks per heavy-atom group |
|---|---|---|---|---|---|
| (H2O)40 | 52.5 / 28.8 | 56.7 / 33.2 | 61.6 / 38.4 | 68.2 / 46.1 | - / 43.1 (single orbitals) |
| C64H130 | 19.3 / 5.1 | 24.1 / 7.0 | 25.0 / 7.4 | 29.7 / 10.0 | - |

(X here against the dense X on the shell-level pair columns, see below.) The orbitals of one water molecule do not
have similar row sets (lone pairs and bonds point in different directions); along the alkane chain neighbouring
orbitals are similar and pairs are nearly free. The SCF runs of section 2 used atom blocks; a coarser selection keeps
a superset of those blocks, so its error is not larger, but its flops are those of this table.

**Pair columns: a correction to the P1 cost model.** P1 4.8 divided the X flop fraction (counted against a dense X on
atom pairs with max |(Q|mk)| > 1e-10) by the "executed / useful" ratio of curcuma's dense X step (1.88 on (H2O)40).
The two "useful" are not the same quantity: on (H2O)40 the atom-pair rule keeps 79 % of the pair columns, curcuma's
column-compact tensor stores 42.5 % of the packed columns (its own screening; a shell-level rule
max |(Q|mk)| > 1e-12 gives 40.4 %, C64H130 16.0 % against 16.2 %, C32H66 30.3 % against 30.6 %). P1's "27 % of the
executed dense X" for (H2O)40 at 1e-6 is reached only by a local kernel that screens its pair columns at shell level
as well; the harness of section 4 does that (pair columns per AO shell, shells of one atom with similar column counts
merged into one GEMM).

## 4. Part B: kernel rate

`kern.cpp` (section 8): the tensor as one slab per AO sub-block, `[aux group][m][q][k in the pair columns]`, both
triangles; X step: one GEMM per (aux group G, AO atom M, sub-block) over the orbitals kept for (G, M), the result
copied in runs of naux_G into `Zr(G, i) = [kept rows][q]`; rank update: one SYRK per (G, i) with k = naux_G (or
naux_G x block size for orbital blocks), the upper triangle added to an n x n accumulator per thread. Random numbers
in B and L; selections from the SCF probe ((H2O)40) and from `bigsel.py` (C32H66, C64H130), both for s = 2, with aux
groups = heavy atom with its hydrogens, AO atoms and single orbitals unless stated. OpenMP dynamic over the tasks,
MKL sequential, 24 threads, 5 repetitions in one process, median (spread min-max 2-12 %). The SCF queue was stopped
(SIGSTOP) during each timing; 1-minute load average at the start of a timing 13-25 (the tail of the stopped queue),
processes of other sessions above 50 % CPU at the start: 0-2, noted per campaign in the raw logs. Dense reference of
curcuma from the P1 profile (section 2 there): share of the build time, n = 1.

| system | selection | X flops executed (% of dense, shell-level columns) | rank flops (% of dense) | local X step s (GF/s) | local rank update s (GF/s) | X + rank local s | curcuma dense X + rank s (GF/s executed) |
|---|---|---|---|---|---|---|---|
| (H2O)40 | tau 1e-6 | 4.00e11 (56.7) | 2.77e11 (33.2) | 0.67 (596) | 0.76 (362) | 1.43 | 1.62 + 1.00 (872, 847) |
| (H2O)40 | tau 1e-6, orbital pairs | 4.34e11 (61.6) | 3.20e11 (38.4) | 0.74 (591) | 0.68 (470) | 1.41 | |
| (H2O)40 | tau 1e-6, orbital blocks of 5 | 4.81e11 (68.1) | 3.84e11 (46.1) | 0.90 (533) | 0.71 (537) | 1.62 | |
| (H2O)40 | tau 1e-5 | 2.17e11 (30.8) | 9.28e10 (11.1) | 0.47 (460) | 0.19 (487) | 0.66 | |
| C64H130 | tau 1e-6 | 3.57e11 (24.1) | 3.05e11 (7.0) | 0.73 (489) | 0.57 (539) | 1.30 | 2.50 + 5.45 (860, 817) |
| C64H130 | tau 1e-6, orbital pairs | 3.70e11 (25.0) | 3.23e11 (7.4) | 0.73 (506) | 0.56 (578) | 1.29 | |
| C64H130 | tau 1e-5 | 2.08e11 (14.0) | 1.18e11 (2.7) | 0.64 (327) | 0.17 (711) | 0.80 | |
| C64H130 | tau 1e-7 | 5.33e11 (35.9) | 6.31e11 (14.4) | 0.91 (582) | 1.70 (372) | 2.61 | |
| C32H66 | tau 1e-6 | 9.25e10 (51.7) | 8.04e10 (28.7) | 0.18 (501) | 0.14 (559) | 0.33 | 0.29 + 0.31 (905, 892) |
| C32H66 | tau 1e-5 | 6.02e10 (33.6) | 3.68e10 (13.1) | 0.16 (372) | 0.05 (747) | 0.21 | |

Dense kernels in the same harness (same slabs, all orbitals): X step 720-810 GF/s ((H2O)40 0.87-0.93 s for 7.05e11
flops; curcuma's dense X step needs 1.62 s because it executes 1.88 flops per useful one on the band), rank update
in large panels (SYRK n x naux_G r / 4 into the thread accumulator) 600-630 GF/s on (H2O)40 and 717 on C32H66
(curcuma: 847 and 892), rank update per (G, i) with k = 113: 305-332 GF/s.

Reading:

- **The question of P1** (is 46 % of the dense rate reachable on (H2O)40?): the local X step runs at 68 % of the
  executed rate of curcuma's dense X step and does no band padding; the local rank update runs at 43 % (single
  orbitals) to 55 % (orbital pairs, with 16 % more flops) of the dense rate at tau = 1e-6. In time the local X and
  rank parts take 1.43 s against 2.62 s. P1's "half rate" case assumed 1.42 s. So the assumption of P1 is met
  within 1 %, not beaten.
- **What limits the rank update** (measured): with the scatter of each SYRK result into the thread's n x n
  accumulator switched off, the SYRKs alone run at 846 GF/s on (H2O)40 at tau = 1e-6 (0.33 s instead of 0.76 s). The
  scatter moves sum rows^2 / 2 doubles per build (1.2e9 on (H2O)40: 10 GB read and 10 GB written, in 0.43 s) and is
  bound by memory bandwidth: 24 accumulators of n^2 do not fit the caches. It shrinks with the rows (tau = 1e-5:
  487-747 GF/s) and with more fit functions per task (aux atoms as groups, 18-77 functions: 183 GF/s in the first
  version). A scheme that keeps the accumulation in cache was not built; candidates not tried: output tiles owned by
  one thread, larger aux groups where their row sets agree.
- **The X step has a floor**: nearly every (G, M) pair keeps at least one orbital, so the whole tensor is read once
  per build (23 GB at C64H130); at tau = 1e-5 the X step is not faster in proportion to its flops (327 GF/s). At
  tau = 1e-4 (indicative only: load 48-50, 3-4 busy processes of other sessions) it takes 0.51 s on (H2O)40 and 0.66 s
  on C64H130, as at 1e-5: thresholds looser than 1e-5 buy no time with this X step.
- First version of the harness (`kern_v1.cpp`: `Zt = [q][rows]`, output written element by element, aux atoms as
  groups): X 1.18 s, rank 0.90-1.31 s on (H2O)40 at 1e-6. The layout of the kept X decides a factor 1.6 in the X
  step.
- **Measured exponent (K2)** of X + rank between C32H66 and C64H130: 0.33 -> 1.30 s at tau = 1e-6, p = 2.0; 0.21 ->
  0.80 s at 1e-5, p = 1.9 (dense build of curcuma 0.68 -> 8.32 s, p = 3.6). Two points only.
- **Memory (K6).** The slabs hold both triangles of the non-zero pair columns: 14.1 GB on (H2O)40, 23.1 GB on
  C64H130, 5.5 GB on C32H66, against 7.1, 11.0 and 2.7 GB of curcuma's column-compact tensor. The kept X adds 3.8 GB
  ((H2O)40, 1e-6) and 5.4 GB (C64H130). K6 (not more than the compact tensor) is not met by this layout; a kernel on
  the packed tensor was not tried.

## 5. Part C: time model

    wall = other + setup + s * t_dense + (N - s) * (t_X + t_R + t_J)

other, setup, N, t_dense and t_J (J pass and the rest of a build: 0.37 s at C64H130, 0.20 s at (H2O)40) are the
measured values of P1 Part A and of the P1 profile; t_X and t_R are the medians of section 4; N is the dense
iteration count (section 2: no extra iteration); s = 2 dense builds (the second one in local orbitals costs a dense
build). Exact walls: 100.0 s and 40.0 s.

| system | variant | t_X s | t_R s | local build s (with J) | dense builds | wall s | R | local build time allowed for R = 0.8 |
|---|---|---|---|---|---|---|---|---|
| C64H130 | dense RI-JK today (measured, P1) | 2.50 | 5.45 | 8.32 | 11 | 120.1 | **1.20** | |
| C64H130 | tau 1e-6, s = 2 | 0.73 | 0.57 | 1.67 | 2 | 60.3 | **0.60** | 3.86 |
| C64H130 | tau 1e-6, s = 2, one extra iteration | 0.73 | 0.57 | 1.67 | 2 | 62.0 | **0.62** | 3.48 |
| C64H130 | tau 1e-5, s = 2 | 0.64 | 0.17 | 1.18 | 2 | 55.8 | **0.56** | 3.86 |
| C64H130 | tau 1e-7, s = 2 | 0.92 | 1.70 | 2.99 | 2 | 72.1 | **0.72** | 3.86 |
| C64H130 | tau 1e-6, s = 2, kernels at half the measured rate | 1.46 | 1.13 | 2.97 | 2 | 72.0 | **0.72** | 3.86 |
| (H2O)40 | dense RI-JK today (measured, P1) | 1.62 | 1.00 | 2.82 | 12 | 44.5 | **1.11** | |
| (H2O)40 | tau 1e-6, s = 2 | 0.67 | 0.76 | 1.63 | 2 | 32.9 | **0.82** | 1.54 |
| (H2O)40 | tau 1e-6, s = 2, orbital pairs | 0.73 | 0.68 | 1.61 | 2 | 32.7 | **0.82** | 1.54 |
| (H2O)40 | tau 1e-6, s = 2, rank update without the scatter (diagnostic of section 4, not a kernel) | 0.67 | 0.33 | 1.19 | 2 | 28.5 | **0.71** | 1.54 |
| (H2O)40 | tau 1e-6, s = 1 (kernel times of the s = 2 selection) | 0.67 | 0.76 | 1.63 | 1 | 31.7 | **0.79** | 1.66 |
| (H2O)40 | tau 1e-5, s = 2 | 0.47 | 0.19 | 0.86 | 2 | 25.2 | **0.63** | 1.54 |

- **C64H130: R = 0.60 at tau = 1e-6.** Of the 60 s, 18.4 s are the setup, 16.6 s the two dense builds, 10.2 s the
  rest of the SCF (eigensolver 5.3 s) and 15.0 s the nine local builds. The margin to 0.8 is 20 s: the local builds
  could be 2.3 times slower, or the unmeasured parts could cost 20 s.
- **(H2O)40: R = 0.82 at tau = 1e-6, 0.63 at 1e-5.** At 1e-6 the local build would have to take 1.54 s and takes
  1.63 s; the two dense builds (5.6 s), which the P1 model did not have, are the difference to P1's 0.76. tau = 1e-5
  meets K3 and K4 on this system (11 iterations, 1.4e-8 Eh/atom).
- **Not in the model, not measured in a kernel:** the localisation at build s (Jacobi sweeps: about nat r^3 flops per
  sweep, 10-50 sweeps in the probe; pivoted Cholesky needs none and kept K3 on the systems of section 2 at the price
  of more blocks), the tracking per build (n^2 r and one r x r eigenproblem), the recording of the block maxima, the
  re-layout of the tensor into slabs at setup, and any loss of a real kernel against the harness on random numbers.
  One second per SCF moves R by 0.010 (C64H130) and 0.025 ((H2O)40).
- The setup is now the largest single item at C64H130 (18.4 of 60 s): the H4 findings of P1 (parallel Cholesky,
  local-fit solve) weigh more after H2 than before.

## 6. Gate

| criterion | result | basis |
|---|---|---|
| (a) K3: iterations <= dense + 1, two classes | **met**, three classes: +0 on (H2O)40 (water), aaa-bglc (sugar), C16H34/def2-TZVP and C32H66/def2-SVP (chain) at tau = 1e-6 and 1e-5, s = 1, 2, 3 | numpy probe SCF, n = 1 per run, own DIIS loop; not a curcuma run |
| (b) K4: \|E - E_dense\| <= 5e-7 Eh/atom, two classes | **met**: <= 8e-10 Eh/atom at 1e-6 (s = 2, 3; 2.1e-9 with s = 1), <= 9.8e-8 at 1e-5 on the same systems | same runs |
| (c) credible time path to R <= 0.8 at C64H130/def2-SVP | **met in the model**: R = 0.60 (tau 1e-6), 0.72 with kernels at half the measured rate | measured baseline (P1) + measured flop fractions of C64H130 + kernel times of a harness on random numbers; no SCF of C64H130 with the local build was run in P2 (the existing occ-RI-K code needs 11 = 11 iterations there at 1e-6, P1 4.7) |

By the abort rule (refuted only if it fails on two classes) H2 is not refuted on any class. What the verdict does
not cover:

- (H2O)40 reaches R <= 0.8 only at tau = 1e-5 (0.63); at 1e-6 the model gives 0.82 before the unmeasured overheads.
  K1 asks for 0.8 at both systems; a P3 would have to carry tau = 1e-5 as the default or improve the rank update.
- The sugar class gains little (51 % of the rank flops kept at 1e-6, 22 % at 1e-5); it was a test of K3 and K4, and
  its dense RI-JK is already at R = 0.51.
- K5 (gradient), K6 (memory, not met by the probed layout), K8 beyond four systems, K9 (reproducibility of a
  kernel with a dynamic schedule and per-thread accumulators) and Kohn-Sham are untouched.

**Recommendation: P3** (opt-in implementation), in this order of risk: (1) the kernel on a layout that does not
double the tensor, with the rank-update accumulation in cache; (2) the selection build, localisation and tracking as
real code, timed; (3) curcuma's own SCF loop (ADIIS/DIIS, verified stop, incremental logic) with the fixed selection
on the P1 test set, def2-TZVP and one hybrid functional before any default changes. The decision is the operator's.

## 7. Where the numbers contradict P1 or the plan

1. P1 0 and 8: "K3 is the risk; not known whether the method or the implementation fails". Measured: the method does
   not fail on any of the four systems; the moving selection does (control run).
2. P1 4.8 / 7: the X flop fraction "of the executed dense X" mixes two definitions of the useful pair columns
   (section 3). With shell-level columns in the local kernel the fraction of P1 is reached; without them the local X
   step on (H2O)40 would do 1.9 times the flops assumed.
3. P1 7: "H2 pure, every build local" has no dense build. The scheme needs s >= 1 dense builds, s = 2 for the safe
   selection; at (H2O)40 this moves R from 0.76 (P1, half rate) to 0.82.
4. P1 4.4 said that every fit atom keeps a block for every orbital and that "the selection saves through the AO rows
   only". Measured in addition: those AO rows depend on the fit atom; there is no row set per orbital (section 3).
   The per-orbital kernel that this sentence suggests would be dense.
5. Plan, entry H2: "the last iterations dense". Not needed: the truncated fixed point is inside K4 by a factor 5
   (tau 1e-5) to 600 (1e-6). A dense last build would cost 8.3 s at C64H130 (R 0.60 -> 0.67).
6. Plan and P1: "a better kernel brings nothing, only fewer flops" (C64H130). In the harness the dense X step on
   slabs without band padding takes 0.87-0.93 s on (H2O)40 where curcuma's takes 1.62 s (random numbers, both
   triangles stored, the staging for the dense rank update not included): the X step of the water and sugar class
   may have kernel headroom at the price of memory. Not verified in curcuma.
7. P1 8, item 9: "thresholds that meet K4 by a factor 10-20 (1e-5) already break K3". That was the existing code.
   With the fixed selection tau = 1e-5 converges like the dense run on every system; K4 (1e-4 fails it) is the
   binding figure again, K3 is not.

## 8. Probes, raw data, not tested

**Probes (none in the repository).** Session scratchpad
`/tmp/claude-1000/-home-conrad-src-curcuma/77a9e55e-8cea-4709-a90b-ddfccc524d20/scratchpad/p2/`:

- `p2scf.py` (numpy / PySCF 2.14, venv `/home/conrad/.venvs/qmref`; builds in a thread pool with sequential MKL through
  `mklb.py`): the SCF probe; run lists `runs_*.txt`, results `runs.tsv` (one line per run, with the |g| history), logs
  `logs/w40.log`, `logs/w40b.log`, `logs/w40c.log`, `logs/aaa1.log`, `logs/aaa2.log`, `logs/aaa3.log`, `logs/c16t.log`,
  `logs/c16t_b.log`, `logs/c32.log`, `logs/c32_b.log`; tables by `tab_runs.py`, `gdev.py`. Localisation and the dense
  RI-JK model are those of P1's `ana.py`. `p2scf_slow.py` is the first version (same numbers, slower builds).
- `bigsel.py`: selection statistics without storing the tensor (C64H130, check on C32H66 and C8H18), logs
  `logs/c64.log`, `logs/c32big.log`; `selstruct.py`: structure of a selection; `ncolf.py`: function-level pair maxima;
  `sel2bin.py`: selection dump to the harness input, with the block merging of section 3.
- `kern.cpp` (v2, the numbers of section 4), `kern_v1.cpp`; built with
  `g++ -O3 -march=native -fopenmp ... -lmkl_intel_lp64 -lmkl_sequential -lmkl_core`; raw output with load notes
  `logs/kern_campaign_*.txt`, per selection `logs/kern_*.log`.
- `p2model.py` with `cases_c64.json`, `cases_w40.json`: the table of section 5.
- Geometries: P1's copies (`../p1/geo/`: `water40.xyz`, `alkane16/32/64.xyz` from `scripts/qm_timing/geometries.py`,
  `aaa-bglc.conf76.xyz` from `test_cases/structures/clusters/`). The scratchpad is not durable.

**Not tested / not done.**

- No local build ran inside curcuma. Iteration counts are those of a numpy DIIS loop (no ADIIS, no damping, no
  incremental builds); the dense probe needs 11 iterations on (H2O)40 where curcuma needs 12.
- C64H130: no SCF with the local build (the unpacked tensor is 136 GB); its selection comes from one iteration,
  its K3/K4 from the shorter chains and from the existing occ-RI-K code (P1 4.7).
- Kernel times are from random numbers in a layout that curcuma does not have; no kernel computed a K matrix that
  was compared with a reference. The SCF probe and the kernel harness share the selection, not the code.
- Coarser blocks (aux groups, orbital pairs) were not run in the SCF probe; their selections are supersets of the
  atom-block selections that were run.
- Localisation, tracking, selection recording and tensor re-layout: not timed as kernels (the numpy localisation
  took 11-250 s and says nothing about a real one).
- Classes not run: urea-water cluster (197 atoms), trisaccharide, acenes or any conjugated system, (H2O)20; basis
  def2-TZVP only on C16H34; no Kohn-Sham run (P1 saw the dense RI-JK itself fail to converge with B3LYP on the
  urea-water cluster); no open shell.
- K5 (gradient of the truncated K, finite-difference gate), K9 (bitwise reproducibility across thread counts) and
  K7 for a real kernel.
- All SCF runs n = 1. Kernel timings n = 5 inside one process, one campaign per selection, on a shared machine with
  the own queue stopped; no repetition on another day.
- The corrected variant K~(P) + [K - K~](P_ref) was run only where listed in section 2.
- Thread counts other than 24; E-core/P-core split of the harness.
