# RI-JK beyond N^4: reduced baseline (P0) and upper bounds from mathematics and measurements (P1) (Nov 20, 2026)

> 🤖 AI-run measurements and derivations, ⚙️ machine-run only (n per cell stated). Nothing here is ✅ TESTED. One machine
> (Intel Core Ultra 9 285K, 8P+16E, AVX2, 24 threads, MKL 2026.0 sequential, 256 GB, shared; the load before each timed
> run is in the tables). No literature search was done (operator decision): the names of the candidates are working
> names, nothing here is a citation. No product code was changed; every instrument is a throwaway probe (section 9).
> Human review of the derivations and of the gate decisions is pending.

Phases P0 (reduced) and P1 of the research project "RI-JK beyond N^4" (plan: vault note `Projekte/curcuma RI-JK
jenseits N^4`; key figures K1-K9 and hypotheses H1-H6 are defined there). Question of P1: for each of H1 (multi-stage
SCF), H2 (local RI-K with fixed selections), H3 (pair-atomic fit), H4 (cheaper setup solve), what is the error
structure, the cost model and the best ratio R = wall(RI variant) / wall(exact, integral-direct) that could be reached
at C64H130/def2-SVP and (H2O)40/def2-SVP, before anything is implemented? Abort rule of the plan: a candidate whose
best case is R > 0.8 at C64H130/def2-SVP ends.

Baseline: `feature/qm` at 3d7a6e42; binary built at 1efd393b (same code apart from documents), CPU only,
`-DUSE_BLAS=ON -DBLA_VENDOR=Intel10_64lp_seq -DUSE_MARCH_NATIVE=ON -DUSE_AVX2=ON`. All runs `-threads 24 -verbosity 2
-no_bmt`, HF unless stated, closed shell, default SCF thresholds. Structures: `scripts/qm_timing/geometries.py`
(`alkaneN`, `waterN`) and copies of `test_cases/structures/large/trisaccharide-c18h32o16.xyz`,
`clusters/aaa-bglc.conf76.xyz`, `clusters/urea-water-cluster197.unrelaxed.xyz`.

**Every statement below names its system class.** A number from the alkane chains says nothing about water clusters
or the sugar systems and the other way round.

## 0. Result in short

- **Baseline (measured, section 1).** R = 1.20 at C64H130/def2-SVP (120.1 s RI-JK against 100.0 s exact, n = 2) and 1.11 at
  (H2O)40 (44.5 against 40.0 s, n = 3); 0.61 at C32H66, 0.43 at the trisaccharide, 0.51 at aaa-bglc.conf76 (n = 3 each).
  Dense RI-JK already beats the exact path by 2x on the two sugar systems; it loses on the long chain and on water.
- **H1 (multi-stage SCF): stop as a candidate of its own.** The tolerance rule derived from first-order perturbation
  (Fock error image <= 0.1 |g|) is confirmed by runs, and corrected loose builds K~(P) + [K - K~](P_ref) reach the dense
  energy to 1e-10 Eh with three dense builds. But the scheme costs at least one extra build, fails K3 where the loose
  error is 1e-3 relative (and at 1e-4 on the sugar complex and with def2-TZVP), needs a dense J, and the only loose
  operator in the tree (the sparse tensor) is slower than the dense kernel. Best case R = 0.83 (C64H130), 0.92 ((H2O)40),
  and that with a component whose error was not measured.
- **H2 (local RI-K): the only candidate with a bound below 0.8; continue to P2.** Best case R = 0.40-0.48 at C64H130
  (extrapolated flop fractions) and 0.55-0.76 at (H2O)40 (measured flop fractions) for tau = 1e-6, where the energy error
  is below 1e-9 Eh/atom. Open: the convergence (the existing code needs 21 instead of 15 iterations on the sugar
  complex at 1e-6 and fails with def2-TZVP) and the kernel (the existing code is 1.3-2.1x slower per build than the dense
  kernel). The selection must be fixed after one or two iterations, not at the guess. Boys or overlap-based
  Pipek-Mezey orbitals do not have shorter AO tails than the coefficient variant.
- **H3 (pair-atomic fit): stop.** The robust form is second order as derived, but it needs fit domains of 3 A (alkanes)
  to more than 4 A (water) for K4, and its third term, the Coulomb interaction of the local fits, costs 3.5 dense rank
  updates at C64H130 and 13 at the water cluster.
- **H4 (setup): stop as a candidate of its own.** L and L^-1 are numerically dense under both orderings; solving only
  the significant rows of a column is numerically unstable (errors up to 1e19). Upper bound of the whole setup:
  R 1.20 -> 1.07 (C64H130), 1.11 -> 0.99 ((H2O)40). The Cholesky factorisation runs single-threaded (1.9 s at C64H130).
- **Stacking.** H1 on H2 does not add (three dense builds cost more than the looser threshold saves); H4 adds to
  pure H2 only. Ceiling H2 + H4: 0.27 (C64H130), 0.42 ((H2O)40) flop ideal; 0.38 and 0.75 with realistic assumptions.
- Gate table and the points where the numbers contradict the plan: section 8.

## 1. Part A: reduced baseline (P0), exact against dense RI-JK

Baseline binary, exact (`-qm.ri off`) and `-qm.ri jk` alternating per repetition, one system after the other,
`/proc/loadavg` before each run (the 1-minute value is mostly the tail of the previous run of the campaign; no other
job ran during the timed campaigns). Wall = the whole `curcuma -sp` call; peak RSS from `wait4`. The exact path counts
one J/K build per iteration; RI-JK ends with the verified stop, so builds = iterations. R = mean RI wall / mean exact
wall.

| system | method / basis | n runs | load before (min-max) | exact wall s (runs) | RI-JK wall s (runs) | R | iterations exact / RI | RI builds: total s (ms each) | RI setup s | eigensolver s exact / RI | peak RSS GB exact / RI | E_RI - E_exact (Eh; per atom) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C32H66 | hf / def2-SVP | 3 | 2.8-23.4 | 19.8 (18.0, 20.7, 20.6) | 12.0 (12.0, 12.0, 12.0) | 0.61 | 11 / 11 | 7.5 (683) | 2.9 | 0.7 / 0.7 | 0.78 / 3.58 | +3.71e-04; +3.8e-06 |
| trisaccharide | hf / def2-SVP | 3 | 11.2-23.3 | 25.6 (25.4, 25.8, 25.8) | 11.1 (11.1, 11.1, 11.1) | 0.43 | 13 / 13 | 7.2 (556) | 2.9 | 0.5 / 0.5 | 0.56 / 3.80 | +1.46e-03; +2.2e-05 |
| (H2O)40 | hf / def2-SVP | 3 | 15.4-23.4 | 40.0 (40.1, 39.9, 40.1) | 44.5 (44.6, 44.5, 44.3) | 1.11 | 12 / 12 | 33.5 (2794) | 8.1 | 1.5 / 1.4 | 1.25 / 8.39 | +2.79e-03; +2.3e-05 |
| aaa-bglc.conf76 | hf / def2-SVP | 3 | 21.0-23.7 | 171.5 (171.7, 171.4, 171.4) | 87.2 (87.5, 87.3, 87.0) | 0.51 | 15 / 15 | 66.0 (4400) | 16.7 | 2.5 / 2.5 | 1.58 / 14.86 | +1.35e-03; +1.2e-05 |
| C64H130 | hf / def2-SVP | 2 | 20.0-23.1 | 100.0 (99.9, 100.1) | 120.1 (120.2, 120.0) | 1.20 | 11 / 11 | 91.5 (8318) | 18.4 | 5.4 / 5.3 | 2.46 / 13.71 | +7.57e-04; +3.9e-06 |
| urea-water cluster (197) | hf / def2-SVP | 1 | 21.6-25.3 | 400.1 (400.1) | 1275.3 (1275.3) | 3.19 | 18 / 23 | 1182.5 (51413) | 64.6 | 13.6 / 18.1 | 3.34 / 36.25 | +4.91e-03; +2.5e-05 |
| C32H66 | hf / def2-TZVP | 1 | 31.9-32.3 | 337.4 (337.4) | 63.7 (63.7) | 0.19 | 11 / 12 | 40.7 (3395) | 12.1 | 5.8 / 5.8 | 2.16 / 10.53 | +3.81e-04; +3.9e-06 |
| trisaccharide | hf / def2-TZVP | 1 | 30.3-32.0 | 622.6 (622.6) | 69.9 (69.9) | 0.11 | 13 / 14 | 47.0 (3361) | 13.9 | 5.0 / 4.9 | 1.98 / 12.26 | +7.65e-04; +1.2e-05 |
| (H2O)40 | hf / def2-TZVP | 1 | 28.4-29.1 | 548.3 (548.3) | 234.9 (234.9) | 0.43 | 14 / 13 | 183.7 (14133) | 29.5 | 12.7 / 11.7 | 3.11 / 22.63 | +8.76e-04; +7.3e-06 |
| aaa-bglc.conf76 | b3lyp / def2-SVP | 1 | 31.7-32.0 | 384.9 (384.9) | 408.8 (408.8) | 1.06 | 15 / 26 | 176.4 (6786) | 24.1 | 3.4 / 6.1 | 2.82 / 15.61 | -4.68e-04; -4.0e-06 |
| urea-water cluster (197) | b3lyp / def2-SVP | 1 | 23.5-31.3 | 1065.8 (1065.8) | 6009.8 (6009.8) | 5.64 (RI not converged) | 26 / not converged in 100 | 4748.0 (47010) | 58.5 | 24.4 / nan | 4.65 / 36.61 | - |

Reading:

- **P0 gate (repeat scatter below 5 %)**: met for every RI cell (largest spread 0.6 %) and every exact cell except
  C32H66, where the first run (machine idle before, load 2.8) took 18.0 s and the two later ones 20.6-20.7 s (14 %):
  the exact path runs faster on a cool machine (package power limit, QM_RI_WHY_SLOWER section 5). R of C32H66 is
  0.58 with the later two runs and 0.66 with the first.
- **R depends on the class more than on the size** (HF/def2-SVP rows with n = 3). At 636-1080 basis functions the dense RI-JK is already 2x faster
  than the exact path on the two sugar systems (R 0.43 and 0.51), 1.6x on the C32 chain, and slower on the water
  cluster (1.11) and the C64 chain (1.20). The exact path is cheap where the pair list is short (chain: 1D screening)
  or the basis functions are few per volume (water: H and O only); it is dear on the compact covalent systems (the
  trisaccharide needs 25.6 s for 636 functions, C32H66 19.8 s for 778).
- The RI error against exact is 3.8e-6 .. 2.3e-5 Eh/atom, which is the K4 scale (limit 5e-7 Eh/atom = 2-13 % of it).
- Memory (K6): RI-JK 3.6-14.9 GB against 0.6-2.5 GB exact.
- **The rows urea-water cluster, def2-TZVP and B3LYP are n = 1 and were NOT measured on a quiet machine**: from about
  23:55 on Nov 20 other sessions ran up to eight single-threaded curcuma jobs beside the queue (load before the runs
  21-32 instead of the campaign's own tail). A dense RI-JK control in the same queue took 121.7 s on aaa-bglc (87.2 s in
  the quiet campaign) and 125.4 s on C64H130 (120.1 s). R of these rows is indicative; walls are upper values.
- Urea-water cluster (197 atoms, n 1768, naux 8647, compact 3D, unrelaxed): R = 3.2 for HF. One RI build takes 51 s
  (band / stored elements 2.61, 30.7 % of the columns non-zero), the RI SCF needs 23 iterations against 18, the setup
  64.6 s (solve 45.7 s). The third system on the losing side, and by far the worst.
- def2-TZVP (K1: R <= 1): 0.19 (C32H66), 0.11 (trisaccharide), 0.43 ((H2O)40). K1 is met for def2-TZVP on all three.
- **B3LYP: dense RI-JK changes the convergence.** aaa-bglc: 26 iterations with RI-JK against 15 exact, R = 1.06
  (HF: 0.51). Urea-water cluster: the exact SCF converges in 26 iterations (1066 s), **the RI-JK SCF does not converge
  in 100 iterations (6010 s; a K8 failure of the baseline, not of a P1 candidate)**. Not analysed here; the first
  iterations of the aaa-bglc RI run and all 100 of the urea RI run show energy changes of 1e+3 Eh with either sign,
  the exact runs do not: this looks like a defect of RI-JK with a hybrid functional on large systems and needs its
  own investigation. Both are single runs.

## 2. Notation and the cost of the dense build

n basis functions, r = nocc occupied orbitals, naux fit functions, N atoms. P = 2 C C^T (closed shell), V = sqrt(2) C,
F = h + J - K/2, E = Tr(P h) + 1/2 Tr(P J) - 1/4 Tr(P K).

    B^Q_mk = sum_P (L^-1)_QP (P|mk),   (P|Q) = L L^T          (setup: 3-index integrals, Cholesky, solve)
    g_Q = Tr(B^Q P),  J = sum_Q g_Q B^Q                        (2 streams over the stored columns)
    X^Q = B^Q V  (n x r),  K = sum_Q X^Q X^Q^T                 (X step: GEMMs on the band; rank update: SYRK/GEMM panels)

Useful flops per build: X step 2 naux nnz r (nnz = non-zero packed columns), rank update naux n^2 r. The rank update is
dense for canonical orbitals (0 exact zeros in X, [QM_RI_RANKUPDATE_2026-11.md](QM_RI_RANKUPDATE_2026-11.md)).

Measured split of one dense build (`CURCUMA_QM_RI_PROFILE=1`, baseline binary, last build of the SCF, n = 1, load before
the run 11-18; shares of the build wall time, thread time of the batch region split by phase):

| system | n / naux / r | build ms | X step (staging + GEMMs) | rank update | J pass and output | slots, g_Q | X flops executed / useful | GF/s: X executed, rank update |
|---|---|---|---|---|---|---|---|---|
| C32H66 | 778 / 3588 / 129 | 686 | 42 % | 46 % | 8 % | 3 % | 1.38 | 905, 892 |
| trisaccharide | 636 / 3158 / 134 | 566 | 53 % | 34 % | 11 % | 2 % | 1.27 | 889, 905 |
| (H2O)40 | 960 / 4520 / 200 | 2790 | 58 % | 36 % | 5 % | 1 % | 1.88 | 872, 847 |
| aaa-bglc.conf76 | 1080 / 5265 / 205 | 4412 | 58 % | 35 % | 6 % | 2 % | 1.50 | 853, 828 |
| C64H130 | 1546 / 7140 / 257 | 8302 | 30 % | 65 % | 3 % | 2 % | 1.45 | 860, 817 |

**Only on the long chain is the rank update the larger part.** On the compact systems (water cluster, both sugar
systems) the X step is 53-58 % of a build: many pair columns are non-zero and the band is wide. The statement of the
plan "the rank update is the bottleneck" is a statement about C64H130.

Whole run at the two gate systems (Part A): C64H130 120.1 s = builds 91.5 (11 x 8.32) + setup 18.4 + eigensolver 5.3 +
rest 4.9; (H2O)40 44.5 s = builds 33.5 (12 x 2.79) + setup 8.1 + eigensolver 1.4 + rest 1.5.

## 3. H1: multi-stage SCF, loose exchange early, dense last

### 3.1 What an error of K does in iteration k (derivation)

Let the build of iteration k return K~ = K + dK_k, so F~_k = F_k + dF_k with dF_k = dJ_k - dK_k / 2.

1. Fixed point. The converged density P* is defined by [F(P*), P*] = 0 for the operator used in the builds that pass
   the convergence test. If these are dense, P* is the dense fixed point whatever happened before: early errors change
   the path, not the result. (The DIIS history is the one place where old Fock matrices re-enter; item 4.)
2. Step error. The new density is P_k+1 = D(F~_k). First order in dF: the occupied-virtual rotation x_ia =
   dF_ia / (e_i - e_a) is added, so || dP_k+1 ||_F = 2 sqrt(2) || x ||_F <= 2 sqrt(2) || dF_ov ||_F / gap.
   The DIIS error vector of the code is e = X^T (F P S - S P F) X (X = S^-1/2), with || e ||_F = 2 sqrt(2) || F_ov ||_F =: |g|.
   The same map applied to dF, g_img(dF) = || X^T (dF P S - S P dF) X ||_F = 2 sqrt(2) || dF_ov ||_F, is therefore the
   quantity to compare with |g_k|: the loose build changes the step by the relative amount g_img(dF_k) / |g_k|.
   **Tolerance rule: g_img(dF_k) <= eta |g_k|, eta about 0.1.** It keeps the contraction of the dense SCF
   (|g_k+1| <~ (rho + eta) |g_k|, rho = 0.2 .. 0.4 per DIIS iteration in the runs below).
3. Energy. E[P] with the dense operator is stationary at P*: an SCF that ends with dense builds and |g| below the
   threshold has the dense energy up to O(|g|^2 / gap), independent of the loose phase. A loose phase followed by ONE
   dense build (no dense iteration) gives E_dense[P~*] = E* + O(|| P~* - P* ||^2), second order in the loose error, but
   the density is then not stationary for the dense operator and a gradient carries a first-order error: K5 needs
   dense iterations down to the usual |g| threshold, K4 alone would not.
4. DIIS. The extrapolated Fock matrix sum_j c_j F~_j carries sum_j c_j dF_j. Either the loose entries are dropped at the
   switch (the code does this for FP32 builds, `dropIncrementalEntries`), or every loose entry satisfies the
   tolerance rule at the time it is used.

### 3.2 Three ways to use a loose operator

Let K~[P] be LINEAR in P (a truncation of B, or of the X blocks with a selection that does not depend on P).

(a) Plain switch: loose builds, then dense builds. The loose fixed point is G_t = g_img(dK~[P*] / 2) away from the dense
    one (measured in units of |g|), so loose builds are useful while |g_k| > G_t / eta; the rest is dense.
(b) Corrected loose builds: K(P) ~ K~[P] + (K[P_ref] - K~[P_ref]). The error is dK~[P - P_ref], linear in the distance to
    the reference: g_img <= c_t || P - P_ref ||_F with a constant c_t of the truncation. With || P_k - P_ref ||_F ~
    || dP_ref || (the density change at the reference iteration) one refresh covers the iterations down to
        |g_k| >= c_t || dP_ref || / eta.
    A refresh costs one dense and one loose build at the same density. The verification of convergence is a refresh.
    Cost in dense builds: N f + n_ref (f = cost of a loose build, n_ref = number of dense builds).
(c) P_ref = 0 is case (b) without a correction: (b) contains the first phase of (a).

The exact path uses the same idea (incremental builds on dP). For RI the incremental build on dP does not pay (rank of
dP is about 2 nocc, [QM_RI_EXPERIMENTS_2026-11.md](QM_RI_EXPERIMENTS_2026-11.md) #1); form (b) avoids the rank doubling
because the loose build runs on the full P with r = nocc columns.

### 3.3 What a loose build must cut

A build is X step + rank update + J pass. J must stay dense: its truncation error is 10-100x that of K
([QM_RI_SPARSE_2026-11.md](QM_RI_SPARSE_2026-11.md)) and an SCF on a truncated J collapses (3.4). The J pass is
3-11 % of a build (section 2). So f >= J share + what remains of X and of the rank update:

- X step: sparse B (kept tiles), or kept X blocks.
- rank update: needs a truncation of X. With canonical orbitals X^Q_mi is small for m far from Q (B^Q is local in the
  pair, the orbital is not): per (Q, i) only the rows near Q, N^3 instead of N^4 at a fixed threshold. With local
  orbitals (H2) the orbital index is restricted as well.

### 3.4 Measurements

**Instrument.** Probe patch on 3d7a6e42 (not committed, section 9): a second RI-JK setup with `-qm.ri_sparse_threshold t`
serves as the loose operator for K (J always from the dense tensor), and the SCF loop of `qm_scf.cpp` is told through
the existing mixed-precision hooks (`riLowPrecision`, `riEndLowPrecision`, `riRequestExactBuild`) that a build was loose,
so convergence is only accepted on a dense build. Without the probe environment the binary gives the baseline energy
and 686 ms per build at C32H66 (baseline 683). The sparse tensor is the only linear loose operator that exists in the
tree; its error level is set by t, which is what the convergence behaviour depends on.

**Per-iteration protocol of the dense RI-JK SCF** (|g| = DIIS error norm, dP = || P_k+1 - P_k ||_F; n = 1 per system,
identical in repeated runs to the printed digits):

| iteration | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C32H66 \|g\| | 1.0e+1 | 3.2 | 1.3 | 1.4e-1 | 2.3e-2 | 7.4e-3 | 1.2e-3 | 3.2e-4 | 8.2e-5 | 1.8e-5 | (stop) | |
| C32H66 dP | 8.0 | 3.8 | 1.2 | 2.0e-1 | 3.1e-2 | 1.0e-2 | 2.4e-3 | 4.5e-4 | 1.6e-4 | 3.9e-5 | | |
| C32H66 dE (Eh) | - | -1.0e+1 | -1.1 | -2.3e-1 | -4.3e-3 | -9.4e-5 | -1.0e-5 | -3.8e-7 | -1.8e-8 | -1.6e-9 | | |
| C64H130 \|g\| | 1.4e+1 | 4.5 | 1.8 | 2.0e-1 | 2.7e-2 | 9.7e-3 | 1.6e-3 | 3.6e-4 | 1.0e-4 | 2.0e-5 | (stop) | |
| C64H130 dP | 1.1e+1 | 5.4 | 1.6 | 2.8e-1 | 4.0e-2 | 1.2e-2 | 3.0e-3 | 5.0e-4 | 1.7e-4 | 4.2e-5 | | |
| (H2O)40 \|g\| | 1.5e+1 | 1.9 | 4.5e-1 | 2.0e-1 | 4.5e-2 | 6.4e-3 | 2.2e-3 | 8.7e-4 | 2.0e-4 | 4.0e-5 | 1.6e-5 | (stop) |
| (H2O)40 dP | 6.8 | 1.1 | 3.6e-1 | 1.2e-1 | 3.2e-2 | 6.9e-3 | 2.3e-3 | 9.5e-4 | 2.8e-4 | 5.5e-5 | 2.0e-5 | |
| trisaccharide \|g\| | 1.2e+1 | 5.1 | 3.3 | 2.5e-1 | 9.2e-2 | 1.9e-2 | 7.4e-3 | 1.9e-3 | 5.5e-4 | 1.8e-4 | 5.7e-5 | 1.8e-5 |
| trisaccharide dP | 1.0e+1 | 7.1 | 2.4 | 3.5e-1 | 1.1e-1 | 3.2e-2 | 1.0e-2 | 3.7e-3 | 9.3e-4 | 2.7e-4 | 9.1e-5 | 2.7e-5 |

dP / |g| is 0.8-1.9 after the first three iterations; the contraction per iteration is 0.15-0.35 (alkanes, water) and
0.25-0.4 (trisaccharide). aaa-bglc needs 15 iterations (not listed).

**Error of the loose operator along the dense trajectory** (probe mode `dense` with `KCHECK`; g_img of dF = -dK/2 at
every build; it varies by less than 3 % between build 2 and the last, the value of the last build is given), and of
the corrected build with the reference taken at build 5 (value at build 10; it is reached one build after the
reference and stays): 

| system | t | stored % of the packed tensor | \|\|dK\|\|_F | g_img, uncorrected (G_t) | g_img, corrected, ref build 5 | c_t = corrected / dP_ref |
|---|---|---|---|---|---|---|
| C32H66 | 1e-3 | 12.4 | 1.4e-2 | 8.8e-2 | 2.1e-4 | 6.8e-3 |
| C32H66 | 1e-4 | 20.3 | 1.1e-3 | 5.5e-3 | 2.0e-5 | 6.4e-4 |
| C32H66 | 1e-5 | 27.3 | 8.4e-5 | 2.9e-4 | not extracted | |
| C32H66 | 1e-6 | 31.6 | 9.1e-6 | 5.1e-5 | not extracted | |
| C32H66 | 1e-7 | 35.6 | 2.9e-7 | 1.3e-6 | not extracted | |
| (H2O)40 | 1e-3 | 14.0 | 9.6e-2 | 1.7e-1 | 1.8e-4 | 5.7e-3 |
| (H2O)40 | 1e-4 | 29.1 | 4.6e-3 | 1.1e-2 | 1.8e-5 | 5.7e-4 |
| (H2O)40 | 1e-5 | 45.4 | 3.3e-4 | 8.0e-4 | 1.6e-6 | 4.9e-5 |
| trisaccharide | 1e-3 | 34.9 | 5.4e-2 | 2.2e-1 | 9.9e-4 | 8.7e-3 |
| trisaccharide | 1e-4 | 62.7 | 2.2e-3 | 9.4e-3 | 9.1e-5 | 8.0e-4 |
| trisaccharide | 1e-5 | 80.7 | 9.5e-5 | 6.2e-4 | 3.4e-6 | 3.0e-5 |

(the column-compact dense tensor stores 30.6 % at C32H66, 42.5 % at (H2O)40 and 54.4 % at the trisaccharide.)
The corrected error is linear in the distance to the reference, as derived: for (H2O)40, t = 1e-4, references at
builds 4 / 5 / 6 / 7 / 8 (dP 1.2e-1 / 3.2e-2 / 6.9e-3 / 2.3e-3 / 9.5e-4) give 6.0e-5 / 1.8e-5 / 5.4e-6 / 1.8e-6 / 6.1e-7,
i.e. c_t = 5.0e-4 .. 7.8e-4 throughout. c_t is the same within 40 % for the three classes at equal t.

**Prediction of the tolerance rule** (eta = 0.1) for t = 1e-4: uncorrected loose builds are harmless while
|g| >= 10 G_t = 0.06 (C32H66), 0.11 ((H2O)40), 0.09 (trisaccharide), that is for the first 4 builds; a refresh at dP_ref
covers |g| down to 10 c_t dP_ref = 6e-3 .. 8e-3 dP_ref, about two decades; from |g| = 0.1 to the stop at 1e-5 that is two
refreshes plus the dense build that verifies convergence: **3 dense builds, the rest loose**. For t = 1e-3 the same
count gives one decade per refresh (5 refreshes), for t = 1e-5 three decades (2 refreshes).

**Runs** (probe binary, `-threads 24`, n = 1, the machine was shared with the analysis jobs: iteration and build
counts only, no timings). "builds" = all J/K builds of the run, of which "dense"; the dense SCF needs 11 (C32H66,
C64H130), 12 ((H2O)40), 13 (trisaccharide), 15 (aaa-bglc) builds. All runs that converged gave the dense E_elec to the
10 printed decimals (|dE| < 1e-9 Eh; the test asked for in the task).

| system / basis | mode | t | switch or refresh at dP below | DIIS entries of loose builds | builds (dense SCF) | dense builds | sequence (l loose, c corrected, R refresh, D dense) | E = dense |
|---|---|---|---|---|---|---|---|---|
| C32H66 / def2-SVP | corrected | 1e-3 | 5e-2, 5e-4 | dropped | 47 (11) | 7 | lllllRcccccRcccccccccRcccccc... | yes |
| C32H66 / def2-SVP | corrected | 1e-3 | 5e-2 | dropped | 55 (11) | 7 | lllllRcccccccRcccccccccRcccc... | yes |
| C32H66 / def2-SVP | corrected | 1e-3 | 3e-1, 1e-2, 3e-4 | dropped | 47 (11) | 7 | llllRcccRcccccRcccccccccRccc... | yes |
| C32H66 / def2-SVP | corrected, loose J | 1e-3 | 5e-2, 5e-4 | dropped | 101 (11) | 1 | llllllllllllllllllllllllllll... | not converged in 100 |
| C32H66 / def2-SVP | corrected | 1e-4 | 5e-2, 5e-4 | dropped | 14 (11) | 3 | lllllRccccRccR | yes |
| C32H66 / def2-SVP | corrected | 1e-4 | 5e-2 | dropped | 18 (11) | 3 | lllllRccccccRccccR | yes |
| C32H66 / def2-SVP | corrected | 1e-4 | 5e-2, 5e-4 | kept | 14 (11) | 3 | lllllRccccRccR | yes |
| C32H66 / def2-SVP | corrected | 1e-4 | 2e-1, 5e-3, 1e-4 | dropped | 12 (11) | 3 | llllRcccRccR | yes |
| C32H66 / def2-SVP | corrected | 1e-4 | 1e-2, 1e-4 | dropped | 15 (11) | 3 | lllllllRcccRccR | yes |
| C32H66 / def2-SVP | corrected | 1e-5 | 5e-2, 5e-4 | dropped | 12 (11) | 3 | lllllRcccRcR | yes |
| C32H66 / def2-SVP | corrected | 1e-5 | 5e-2 | dropped | 14 (11) | 3 | lllllRcccccRcR | yes |
| C32H66 / def2-SVP | corrected | 1e-5 | 1e-2 | dropped | 15 (11) | 3 | lllllllRccccRcR | yes |
| C32H66 / def2-SVP | corrected | 1e-6 | 5e-2 | dropped | 12 (11) | 2 | lllllRcccccR | yes |
| C32H66 / def2-SVP | corrected | 1e-6 | none (only the verification) | dropped | 20 (11) | 2 | lllllllllllRcccccccR | yes |
| C32H66 / def2-SVP | switch | 1e-3 | 0 (after the loose SCF has converged) | dropped | 27 (11) | 16 | lllllllllllDDDDDDDDDDDDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-3 | 1e-1 | dropped | 12 (11) | 7 | lllllDDDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-3 | 1e-2 | dropped | 14 (11) | 7 | lllllllDDDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-4 | 0 (after the loose SCF has converged) | dropped | 24 (11) | 13 | lllllllllllDDDDDDDDDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-4 | 1e-1 | dropped | 12 (11) | 7 | lllllDDDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-4 | 1e-2 | dropped | 13 (11) | 6 | lllllllDDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-4 | 1e-2 | kept | 14 (11) | 7 | lllllllDDDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-4 | 1e-3 | dropped | 13 (11) | 5 | llllllllDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-6 | 0 (after the loose SCF has converged) | dropped | 20 (11) | 9 | lllllllllllDDDDDDDDD | yes |
| C32H66 / def2-SVP | switch | 1e-6 | 1e-3 | dropped | 12 (11) | 4 | llllllllDDDD | yes |
| C64H130 / def2-SVP | corrected | 1e-4 | 2e-1, 5e-3, 1e-4 | dropped | 12 (11) | 3 | lllllRccRccR | yes |
| (H2O)40 / def2-SVP | corrected | 1e-4 | 2e-1, 5e-3, 1e-4 | dropped | 14 (12) | 4 | llllRcccRccRcR | yes |
| (H2O)40 / def2-SVP | corrected | 1e-5 | 5e-2, 5e-4 | dropped | 13 (12) | 3 | lllllRcccRccR | yes |
| (H2O)40 / def2-SVP | switch | 1e-4 | 1e-1 | dropped | 12 (12) | 7 | lllllDDDDDDD | yes |
| (H2O)40 / def2-SVP | switch | 1e-4 | 1e-2 | dropped | 13 (12) | 7 | llllllDDDDDDD | yes |
| trisaccharide / def2-SVP | corrected | 1e-3 | 5e-2, 5e-4 | dropped | 67 (13) | 8 | llllllRcccccRcccccccccRccccc... | yes |
| trisaccharide / def2-SVP | corrected | 1e-3 | 5e-2 | dropped | 75 (13) | 8 | llllllRccccccccRcccccccccRcc... | yes |
| trisaccharide / def2-SVP | corrected | 1e-3 | 3e-1, 1e-2, 3e-4 | dropped | 68 (13) | 9 | lllllRccccRccccccRcccccccccR... | yes |
| trisaccharide / def2-SVP | corrected, loose J | 1e-3 | 5e-2, 5e-4 | dropped | 101 (13) | 2 | llllllllllllllllllllllllllll... | not converged in 100 |
| trisaccharide / def2-SVP | corrected | 1e-4 | 5e-2, 5e-4 | dropped | 16 (13) | 3 | llllllRccccRcccR | yes |
| trisaccharide / def2-SVP | corrected | 1e-4 | 5e-2 | dropped | 23 (13) | 3 | llllllRcccccccRcccccccR | yes |
| trisaccharide / def2-SVP | corrected | 1e-4 | 5e-2, 5e-4 | kept | 15 (13) | 3 | llllllRccccRccR | yes |
| trisaccharide / def2-SVP | corrected | 1e-4 | 2e-1, 5e-3, 1e-4 | dropped | 15 (13) | 4 | lllllRcccRccRcR | yes |
| trisaccharide / def2-SVP | corrected | 1e-5 | 5e-2, 5e-4 | dropped | 14 (13) | 3 | llllllRcccRccR | yes |
| trisaccharide / def2-SVP | switch | 1e-3 | 0 (after the loose SCF has converged) | dropped | 30 (13) | 17 | lllllllllllllDDDDDDDDDDDDDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-3 | 1e-1 | dropped | 14 (13) | 8 | llllllDDDDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-3 | 1e-2 | dropped | 16 (13) | 8 | llllllllDDDDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-4 | 0 (after the loose SCF has converged) | dropped | 26 (13) | 13 | lllllllllllllDDDDDDDDDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-4 | 1e-1 | dropped | 14 (13) | 8 | llllllDDDDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-4 | 1e-2 | dropped | 14 (13) | 6 | llllllllDDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-4 | 1e-2 | kept | 16 (13) | 8 | llllllllDDDDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-4 | 1e-3 | dropped | 14 (13) | 5 | lllllllllDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-6 | 0 (after the loose SCF has converged) | dropped | 22 (13) | 9 | lllllllllllllDDDDDDDDD | yes |
| trisaccharide / def2-SVP | switch | 1e-6 | 1e-3 | dropped | 13 (13) | 4 | lllllllllDDDD | yes |
| aaa-bglc / def2-SVP | corrected | 1e-4 | 2e-1, 5e-3, 1e-4 | dropped | 26 (15) | 5 | llllllRcccRccccccRcccccRcR | yes |
| aaa-bglc / def2-SVP | corrected | 1e-5 | 5e-2, 5e-4 | dropped | 16 (15) | 3 | lllllllRccccRccR | yes |
| aaa-bglc / def2-SVP | corrected | 1e-6 | 5e-2 | dropped | 16 (15) | 2 | lllllllRcccccccR | yes |
| C16H34 / def2-TZVP | corrected | 1e-4 | 2e-1, 5e-3, 1e-4 | dropped | 57 (11) | 8 | lllllRccccRccccccRcccccccccR... | yes |
| C16H34 / def2-TZVP | corrected | 1e-5 | 5e-2, 5e-4 | dropped | 13 (11) | 3 | lllllRcccRccR | yes |
| C16H34 / def2-TZVP | corrected | 1e-6 | 5e-2 | dropped | 13 (11) | 2 | lllllRccccccR | yes |

Reading (system classes as named in the rows):

- The derived rule holds where it was tested: with t = 1e-4 or 1e-5 and refreshes placed two to three decades
  apart, the corrected scheme needs 3 dense builds and one build more than the dense SCF at C32H66, C64H130
  (alkanes) and (H2O)40 (t = 1e-5), two more at (H2O)40 with t = 1e-4 and at the trisaccharide. With t = 1e-3
  (one decade per refresh, error at the level of |g| most of the time) it does not: 47-75 builds.
- **K3 is violated by one build in the best case and by 11 builds on aaa-bglc (t = 1e-4, 26 instead of 15 builds)**:
  the sugar complex converges more slowly, more corrected Fock matrices enter the DIIS subspace between two
  refreshes and the fixed refresh thresholds chosen on the alkane do not fit. t = 1e-5 and a refresh rule tied to
  the measured c_t were not run on aaa-bglc (section 9).
- The plain switch needs 5-8 dense builds after the loose phase and one to three builds more in total, however
  early or late the switch is; switching after the loose SCF has converged costs a second SCF (20-30 builds), with
  or without the DIIS history. The corrected form is the better one.
- A loose J does not work: with J also from the truncated tensor (t = 1e-3, corrected) the SCF did not converge in
  100 builds on both systems tried (C32H66, trisaccharide); the plain `-qm.ri_sparse_threshold` runs of the baseline
  binary at t = 1e-4 do not converge in 40 iterations on C32H66, the trisaccharide and (H2O)40 (table below).

**Cost of a loose build with the sparse tensor that exists** (baseline binary, `-qm.ri_sparse_threshold t`, whole SCF on
the truncated tensor, n = 2 at C32H66, else 1, load 16-22; "dE" = E(t) - E(dense RI-JK)):

| system | variant | load | iterations | ms per build | setup s | wall s | dE (Eh) | dE per atom |
|---|---|---|---|---|---|---|---|---|
| C32H66 | dense (column-compact) | 22.11, 17.32 | 11 | 679, 677 | 2.9, 3.0 | 11.91, 11.94 | +0.0e+00 | +0.0e+00 |
| C32H66 | sparse t = 1e-8 | 22.40, 16.96 | 11 | 811, 821 | 4.9, 4.9 | 15.45, 15.57 | -7.9e-08 | -8.1e-10 |
| C32H66 | sparse t = 1e-7 | 21.12, 17.96 | 11 | 808, 791 | 4.9, 4.9 | 15.36, 15.17 | +6.7e-07 | +6.9e-09 |
| C32H66 | sparse t = 1e-6 | 20.28, 18.44 | 11 | 763, 768 | 4.9, 4.9 | 14.87, 14.93 | +2.7e-05 | +2.8e-07 |
| C32H66 | sparse t = 1e-5 | 19.41, 19.45 | 11 | 740, 743 | 4.9, 4.9 | 14.56, 14.60 | -1.4e-03 | -1.4e-05 |
| C32H66 | sparse t = 1e-4 | 20.43, 18.77 | not converged in 40 | 694, 697 | 4.8, 4.8 | 37.68, 37.82 | - | - |
| C32H66 | aux def2-universal-JFIT | 18.13, 18.34 | 11 | 442, 442 | 1.6, 1.6 | 7.96, 7.96 | +1.1e-02 | +1.2e-04 |
| trisaccharide | dense (column-compact) | 19.21 | 13 | 553 | 2.8 | 11.05 | +0.0e+00 | +0.0e+00 |
| trisaccharide | sparse t = 1e-8 | 19.95 | 13 | 775 | 4.2 | 15.41 | -1.4e-08 | -2.1e-10 |
| trisaccharide | sparse t = 1e-7 | 20.71 | 13 | 769 | 4.2 | 15.35 | -9.7e-08 | -1.5e-09 |
| trisaccharide | sparse t = 1e-6 | 19.81 | 13 | 754 | 4.2 | 15.12 | +1.6e-06 | +2.4e-08 |
| trisaccharide | sparse t = 1e-5 | 19.18 | 13 | 718 | 4.2 | 14.64 | -8.1e-05 | -1.2e-06 |
| trisaccharide | sparse t = 1e-4 | 18.58 | not converged in 40 | 639 | 4.2 | 33.02 | - | - |
| (H2O)40 | dense (column-compact) | 19.05 | 12 | 2777 | 8.1 | 44.22 | +0.0e+00 | +0.0e+00 |
| (H2O)40 | sparse t = 1e-8 | 20.45 | 12 | 3290 | 12.7 | 55.22 | +2.3e-08 | +1.9e-10 |
| (H2O)40 | sparse t = 1e-7 | 21.92 | 12 | 3161 | 12.6 | 53.50 | -4.8e-07 | -4.0e-09 |
| (H2O)40 | sparse t = 1e-6 | 21.30 | 12 | 2940 | 12.4 | 50.71 | -2.1e-05 | -1.7e-07 |
| (H2O)40 | sparse t = 1e-5 | 16.20 | 12 | 2743 | 12.4 | 48.22 | -1.5e-03 | -1.2e-05 |
| (H2O)40 | sparse t = 1e-4 | 17.55 | not converged in 40 | 2513 | 12.1 | 122.94 | - | - |
| C64H130 | sparse t = 1e-8 | 19.41 | 11 | 10776 | 36.6 | 165.47 | -2.0e-07 | -1.0e-09 |
| C64H130 | sparse t = 1e-7 | 19.64 | 11 | 10654 | 36.5 | 163.95 | +1.1e-05 | +5.5e-08 |
| C64H130 | sparse t = 1e-6 | 21.09 | 11 | 10479 | 36.4 | 161.91 | +4.9e-05 | +2.5e-07 |

The sparse-tensor path is SLOWER per build than the column-compact dense kernel on every system (it keeps the old
tile kernel, a packed setup and a single SYRK), and its rank update is dense by construction. Its error at 1e-7 is
small enough for K4 on these systems, but it buys nothing. **As it stands the tree has no loose build that is cheaper
than the dense one**; H1 needs a new loose operator.

### 3.5 Cost model and bound for H1 alone

Cost of the corrected scheme in dense builds: N f + n_dense, with n_dense = 3 (measured best case) and no extra
iteration (best case; measured +1). A linear loose operator can cut the X step with a sparse B (f_X = stored tiles /
executed band elements) and has to leave the rank update dense, unless the OUTPUT is masked: K_mn only for the atom
pairs where K is significant, which is linear in P and runs as dense GEMMs on blocks. The share of atom pairs with
max |K| above 1e-4 / 1e-6 is measured in section 4.4 (C16H34 60 / 88 %, C32H66 34 / 55 %, (H2O)20 70 / 100 %, (H2O)40
48 / 93 %; C64H130 estimated 19 / 33 % from the halving along the chain); the error of such a mask as an operator was
NOT measured, so the numbers that use it are bounds, not estimates. With f = w_X f_X + w_R f_R + 2 w_J (the J pass twice,
since g_Q no longer falls out of a complete X) and f_X = stored tiles / executed band elements (C64H130 0.35 at t = 1e-4,
0.55 at 1e-5; (H2O)40 0.36 and 0.57) the model of section 7 gives R = 0.83 at C64H130 and 0.92 at (H2O)40 with the
mask at the level t = 1e-4 (where K3 already fails on the sugar complex and with def2-TZVP), 0.97 and 1.15 at the
level 1e-5, and no gain with the dense rank update (C64H130: 11 x 0.85 + 3 = 12.3 dense builds instead of 11).

## 4. H2: local RI-K with fixed selections

### 4.1 Structure (derivation)

K = sum_Q B^Q P B^Q does not depend on the factor of P = L L^T. With local occupied orbitals L the half-transformed
tensor X^Q_mi = sum_k B^Q_mk L_ki is small unless the fit function Q, the basis function m and the orbital i are close.
Blocks (aux atom A, AO atom M, orbital i); selection S = { (A, M, i) : max |X| > tau }.

    X step:      for (A, M, i) in S:  X[A, M, i] = sum_K B[A, M, K] L[K, i]      (K over the factor blocks of orbital i)
    rank update: K[M, M'] += sum_{A, i} X[A, M, i] X[A, M', i]^T                    (M, M' in the rows of (A, i))
    flops:       X: 2 sum_S naux_A n_M k_i(M),    rank: sum_{A, i} naux_A rows(A, i)^2

For a system larger than the reach of an orbital, rows(A, i) and the number of (A, i) pairs per orbital are constants:
the K build is O(N) flops (O(N^2) with the J pass, O(N^3) with a small prefactor for the localisation). For a system
smaller than the reach nothing is dropped.

### 4.2 Error

K~ - K = - sum (kept x dropped + dropped x kept + dropped x dropped) over the X blocks: first order in the dropped
blocks, || dK || <~ 2 || X_kept || || X_dropped ||. First-order energy change at a stationary density: dE1 = -1/4 Tr(P dK).

### 4.3 The non-linearity, and a bound

L depends on P, so K~(P) is not linear in P even with a fixed selection. Take frozen local orbitals W (from the density
P0 that fixed the selection) and track the current density by the projection

    L(P) = sqrt(2) C~ (C~^T S C~)^-1/2,   C~ = (P/2) S W       (L L^T = P exactly; L(P0) = sqrt(2) W)

To first order in dP = P - P0 the columns change by dL_i = (dP/2) S w_i sqrt(2) (plus a rotation inside the occupied
space). The dropped part of X for the current density is

    X_dropped(P) = X_dropped(P0) + (B dL) restricted to the dropped blocks,   | X_dropped(P0) | <= tau by construction.

Bound: | X_dropped(P) | <= tau + || dP ||_2 max over dropped blocks of | B (S w_i tail of the density matrix) |. The second
term is not controlled by tau: it is the tail of dP S w_i, which decays with the decay length of the density matrix
and has the amplitude || dP ||, O(1) between the guess and the converged density. A selection fixed at the guess is
therefore only as good as the similarity of the guess orbitals and the margin of the selection; section 4.6 measures
it. K~(P) with a fixed selection and tracked orbitals is a smooth map (no selection noise for DIIS), but its fixed
point is not the dense one: either tau is small enough for K4 on its own ("pure H2"), or the local build is the loose
operator of H1 (3.2 b), whose corrected error e(P) - e(P_ref), e = K~ - K, is Lipschitz in P - P_ref with a constant of
the order of the relative truncation error as long as the orbitals stay inside their blocks.

### 4.4 Measured: locality of K, of the occupied space and of the half-transformed tensor

numpy probe on PySCF integrals (section 9): HF/def2-SVP with the same RI-JK model (def2-universal-JKFIT, Cholesky
fit), own DIIS loop to |g| < 1e-8; E_elec agrees with curcuma's `-qm.ri jk` to 3e-8 Eh (C16H34), 7e-8 ((H2O)20),
8e-8 (C32H66), 1.3e-7 (trisaccharide), 2.4e-7 ((H2O)40), 2.9e-7 (aaa-bglc): the basis data of the two programs
differ in the last digits, the model is the same. Distances are between atoms, in Angstrom; "max" = largest element
of the atom-pair block.

| system | max \|K\| at d >= 4 A | 6 | 8 | 10 | 12 | 15 | 20 | atom pairs with max \|K\| > 1e-4 / 1e-6 / 1e-8 | max \|P\| at d >= 8 / 15 A | pmm max \|X\|, AO atom at d >= 4 / 6 / 8 / 10 A from the orbital | pmm max \|X\|, aux atom at d >= 4 / 8 / 10 / 15 A |
|---|---|---|---|---|---|---|---|---|---|---|---|
| C16H34 | 6.7e-02 | 1.5e-03 | 1.6e-04 | 3.5e-05 | 1.6e-05 | 1.8e-06 | 1.5e-07 | 60.4 / 87.7 / 100.0 % | 5.2e-03 / 5.2e-04 | 1.4e-02 / 2.3e-03 / 4.2e-04 / 1.9e-04 | 3.2e-01 / 9.8e-02 / 7.6e-02 / 5.3e-02 |
| C32H66 | 6.7e-02 | 1.5e-03 | 1.6e-04 | 3.5e-05 | 1.6e-05 | 1.8e-06 | 1.3e-07 | 34.2 / 55.3 / 78.4 % | 5.2e-03 / 6.3e-04 | 1.4e-02 / 2.3e-03 / 4.0e-04 / 1.9e-04 | 3.3e-01 / 9.9e-02 / 7.6e-02 / 5.3e-02 |
| (H2O)20 | 2.6e-02 | 4.7e-04 | 3.2e-05 | 9.7e-07 | 0.0e+00 | 0.0e+00 | 0.0e+00 | 70.4 / 99.7 / 100.0 % | 2.1e-03 / 0.0e+00 | 4.1e-03 / 4.1e-04 / 9.7e-05 / 3.5e-06 | 3.3e-01 / 9.9e-02 / 1.3e-02 / 0.0e+00 |
| (H2O)40 | 2.4e-02 | 4.7e-04 | 1.1e-04 | 1.2e-05 | 1.1e-06 | 0.0e+00 | 0.0e+00 | 47.7 / 93.3 / 100.0 % | 2.8e-03 / 0.0e+00 | 5.5e-03 / 5.8e-04 / 1.5e-04 / 2.9e-05 | 3.6e-01 / 1.0e-01 / 7.9e-02 / 0.0e+00 |
| trisaccharide | 9.6e-02 | 1.5e-03 | 1.3e-04 | 2.8e-05 | 4.8e-06 | 1.9e-07 | 0.0e+00 | 62.2 / 91.5 / 100.0 % | 1.6e-02 / 8.6e-06 | 9.4e-03 / 1.6e-03 / 6.0e-04 / 8.6e-05 | 2.9e-01 / 9.8e-02 / 3.2e-02 / 1.4e-04 |
| aaa-bglc | 1.1e-01 | 2.1e-03 | 2.2e-04 | 7.8e-05 | 7.4e-06 | 4.2e-07 | 0.0e+00 | 58.0 / 95.6 / 100.0 % | 2.3e-02 / 4.2e-05 | 2.1e-02 / 4.5e-03 / 8.1e-04 / 3.4e-04 | 4.2e-01 / 1.0e-01 / 4.0e-02 / 2.8e-03 |

- K decays by about one decade per 2 A up to 10 A and more slowly after that on the alkanes (1.8e-6 at 15 A, 1.3e-7 at
  20 A); the density matrix decays more slowly (5e-4 at 15 A on the alkanes). The share of atom pairs with a
  significant K block halves from C16H34 to C32H66 (chain), and is 70 % at 1e-4 and 100 % at 1e-6 for (H2O)20.
- X^Q_mi in local orbitals decays fast in the AO index (one decade per 2 A from the orbital centre) and SLOWLY in the
  fit index: 0.3 at 4 A, 0.1 at 8 A, 0.05 at 15 A on the alkanes, more slowly than 1 / distance^2. Interpretation (not
  verified): the fit function sees the charge of the pair density (m i), and the Cholesky orthogonalisation removes
  the charge only from the later functions of an atom. Consequence:
  at any practical threshold every fit atom keeps a block for every orbital (column "(A, i) pairs" below), the
  selection saves through the AO rows only, and the local K build is O(N^2) at these sizes, not O(N).

**AO-coefficient tails of the localised orbitals** (reach = largest distance from the orbital's centre atom at which an
atom still carries a coefficient above the threshold):

| system | orbitals | reach (A, median / max) at 1e-2 | 1e-3 | 1e-4 | 1e-5 | 1e-6 | AO coefficients above 1e-4 / 1e-6 |
|---|---|---|---|---|---|---|---|
| C16H34 | PM (Mulliken) | 5.1/6.3 | 10.1/11.4 | 12.5/17.5 | 14.7/19.6 | 14.7/19.6 | 47 % / 85 % |
| C16H34 | Boys | 4.1/6.3 | 10.1/11.4 | 12.5/17.5 | 14.7/19.6 | 14.7/19.6 | 45 % / 84 % |
| C16H34 | PM (coefficients) | 4.1/6.3 | 10.1/11.3 | 12.5/17.5 | 14.6/19.6 | 14.6/19.6 | 50 % / 87 % |
| C32H66 | PM (Mulliken) | 5.1/6.3 | 11.3/11.4 | 17.5/18.8 | 23.8/25.0 | 26.2/31.3 | 27 % / 61 % |
| C32H66 | Boys | 4.1/6.3 | 11.3/11.4 | 17.5/18.8 | 23.8/25.0 | 26.2/31.2 | 26 % / 59 % |
| C32H66 | PM (coefficients) | 4.1/6.3 | 11.3/11.4 | 17.5/18.8 | 23.8/25.0 | 26.3/31.2 | 29 % / 63 % |
| (H2O)20 | PM (Mulliken) | 3.1/5.3 | 6.5/8.2 | 8.0/9.2 | 8.8/10.2 | 9.1/10.2 | 42 % / 93 % |
| (H2O)20 | Boys | 3.1/5.3 | 6.5/8.2 | 7.9/9.2 | 8.7/10.2 | 9.1/10.2 | 41 % / 92 % |
| (H2O)20 | PM (coefficients) | 3.1/5.6 | 6.3/8.2 | 8.0/9.2 | 9.1/10.2 | 9.1/10.2 | 45 % / 94 % |
| (H2O)40 | PM (Mulliken) | 3.7/5.5 | 6.6/8.8 | 9.4/11.9 | 11.0/13.7 | 11.6/14.3 | 29 % / 85 % |
| (H2O)40 | Boys | 3.2/5.5 | 6.6/9.2 | 9.4/12.3 | 10.9/13.7 | 11.5/14.3 | 28 % / 83 % |
| trisaccharide | PM (Mulliken) | 4.2/8.1 | 7.4/10.7 | 9.8/13.8 | 11.6/14.6 | 12.2/15.3 | 48 % / 91 % |
| trisaccharide | Boys | 4.2/8.1 | 7.3/10.2 | 9.8/13.8 | 11.2/14.6 | 12.2/15.3 | 46 % / 89 % |
| trisaccharide | PM (coefficients) | 4.3/8.1 | 7.4/10.7 | 10.1/13.8 | 11.6/14.6 | 12.2/15.3 | 52 % / 93 % |
| aaa-bglc | PM (Mulliken) | 4.3/8.2 | 7.8/10.5 | 10.1/13.2 | 11.5/15.3 | 11.8/16.1 | 43 % / 92 % |

(canonical orbitals reach the whole molecule at every threshold; pivoted Cholesky: raw logs.)

The earlier finding (coefficient Pipek-Mezey keeps AO coefficients above 1e-6 over about 15 A) is confirmed and is
NOT a weakness of that localisation: Boys and Pipek-Mezey with Mulliken (overlap) populations have the same reach
within 1 A at every threshold on every system. In rank-update flops Boys needs 10-30 % less than Pipek-Mezey
(Mulliken), the coefficient variant 5-10 % more and the pivoted-Cholesky factor without any iteration 6-50 % more
(table below and raw logs). The tail is a property of the occupied space in a non-orthogonal AO basis (orthogonality tails), not of the
localisation functional; "orbitals with faster decaying AO tails" is not an open lever.

**Kept blocks, flops and error of the truncated K at the converged density** (selection taken at the converged
density itself; X flops relative to the useful flops of the dense X step on the non-zero pair columns, rank flops
relative to naux n^2 r; dE1 = -1/4 Tr(P dK); K4 limit 5e-7 Eh/atom):

| system | orbitals | tau | blocks kept % | (A, i) pairs kept % | X flops % | rank flops % | \|\|dK\|\|_F | dE1 (Eh) | dE1 per atom |
|---|---|---|---|---|---|---|---|---|---|
| C16H34 | PM (Mulliken) | 1e-3 | 8.1 | 48.8 | 11.7 | 4.8 | 6.02e-02 | +2.36e-03 | +4.7e-05 |
| C16H34 | PM (Mulliken) | 1e-4 | 20.6 | 81.0 | 29.8 | 14.0 | 5.64e-03 | +2.82e-05 | +5.6e-07 |
| C16H34 | PM (Mulliken) | 1e-5 | 40.2 | 97.8 | 52.7 | 31.9 | 5.62e-04 | +9.24e-08 | +1.8e-09 |
| C16H34 | PM (Mulliken) | 1e-6 | 61.4 | 100.0 | 73.3 | 55.9 | 3.68e-05 | +2.15e-09 | +4.3e-11 |
| C16H34 | PM (Mulliken) | 1e-7 | 80.4 | 100.0 | 87.9 | 77.4 | 6.77e-07 | -1.01e-10 | -2.0e-12 |
| C32H66 | PM (Mulliken) | 1e-3 | 3.1 | 34.2 | 4.6 | 1.0 | 9.39e-02 | +6.41e-03 | +6.5e-05 |
| C32H66 | PM (Mulliken) | 1e-4 | 7.5 | 63.9 | 11.6 | 2.9 | 1.00e-02 | +7.26e-05 | +7.4e-07 |
| C32H66 | PM (Mulliken) | 1e-5 | 17.0 | 91.6 | 24.2 | 8.0 | 1.06e-03 | +1.34e-06 | +1.4e-08 |
| C32H66 | PM (Mulliken) | 1e-6 | 29.8 | 99.4 | 39.4 | 18.2 | 1.17e-04 | +2.14e-08 | +2.2e-10 |
| C32H66 | PM (Mulliken) | 1e-7 | 44.9 | 100.0 | 55.4 | 32.7 | 9.54e-06 | -5.42e-11 | -5.5e-13 |
| (H2O)20 | PM (Mulliken) | 1e-3 | 7.0 | 61.9 | 4.7 | 1.5 | 1.50e-01 | +2.68e-04 | +4.5e-06 |
| (H2O)20 | PM (Mulliken) | 1e-4 | 20.7 | 89.1 | 20.8 | 7.7 | 9.32e-03 | +1.04e-05 | +1.7e-07 |
| (H2O)20 | PM (Mulliken) | 1e-5 | 45.3 | 99.2 | 47.6 | 27.0 | 6.15e-04 | +1.52e-07 | +2.5e-09 |
| (H2O)20 | PM (Mulliken) | 1e-6 | 74.1 | 100.0 | 75.9 | 60.7 | 3.06e-05 | +1.62e-09 | +2.7e-11 |
| (H2O)20 | PM (Mulliken) | 1e-7 | 93.6 | 100.0 | 94.3 | 89.6 | 1.55e-06 | -1.11e-10 | -1.9e-12 |
| (H2O)40 | PM (Mulliken) | 1e-3 | 3.0 | 55.1 | 1.7 | 0.3 | 2.82e-01 | +4.63e-04 | +3.9e-06 |
| (H2O)40 | PM (Mulliken) | 1e-4 | 9.3 | 78.7 | 9.0 | 2.0 | 1.90e-02 | -5.42e-05 | -4.5e-07 |
| (H2O)40 | PM (Mulliken) | 1e-5 | 23.5 | 96.4 | 26.0 | 9.0 | 1.54e-03 | -5.46e-07 | -4.6e-09 |
| (H2O)40 | PM (Mulliken) | 1e-6 | 46.8 | 99.9 | 50.9 | 28.3 | 1.17e-04 | -2.73e-08 | -2.3e-10 |
| (H2O)40 | PM (Mulliken) | 1e-7 | 73.3 | 100.0 | 76.6 | 59.2 | 7.38e-06 | -8.18e-10 | -6.8e-12 |
| trisaccharide | PM (Mulliken) | 1e-3 | 5.4 | 49.2 | 6.1 | 1.8 | 1.39e-01 | +7.12e-03 | +1.1e-04 |
| trisaccharide | PM (Mulliken) | 1e-4 | 16.5 | 81.4 | 21.5 | 8.1 | 8.29e-03 | +1.54e-04 | +2.3e-06 |
| trisaccharide | PM (Mulliken) | 1e-5 | 36.3 | 97.4 | 45.0 | 24.4 | 5.71e-04 | +1.60e-06 | +2.4e-08 |
| trisaccharide | PM (Mulliken) | 1e-6 | 60.6 | 99.9 | 70.0 | 51.2 | 4.91e-05 | +8.42e-09 | +1.3e-10 |
| trisaccharide | PM (Mulliken) | 1e-7 | 81.8 | 100.0 | 88.5 | 78.1 | 3.80e-06 | -6.84e-11 | -1.0e-12 |
| aaa-bglc | PM (Mulliken) | 1e-3 | 3.3 | 50.3 | 3.4 | 0.7 | 3.18e-01 | +1.94e-02 | +1.7e-04 |
| aaa-bglc | PM (Mulliken) | 1e-4 | 11.1 | 82.3 | 14.8 | 4.5 | 2.18e-02 | +6.08e-04 | +5.2e-06 |
| aaa-bglc | PM (Mulliken) | 1e-5 | 30.1 | 97.3 | 39.0 | 19.6 | 1.35e-03 | +1.13e-05 | +9.7e-08 |
| aaa-bglc | PM (Mulliken) | 1e-6 | 57.0 | 100.0 | 67.1 | 47.7 | 8.26e-05 | +1.00e-07 | +8.5e-10 |
| aaa-bglc | PM (Mulliken) | 1e-7 | 80.7 | 100.0 | 87.6 | 76.6 | 5.03e-06 | +1.01e-09 | +8.7e-12 |

Boys and canonical orbitals at tau = 1e-5 and 1e-6:

| system | orbitals | tau | blocks kept % | (A, i) pairs kept % | X flops % | rank flops % | \|\|dK\|\|_F | dE1 (Eh) | dE1 per atom |
|---|---|---|---|---|---|---|---|---|---|
| C16H34 | canonical | 1e-5 | 77.1 | 97.0 | 85.0 | 79.0 | 1.35e-04 | +1.18e-07 | +2.4e-09 |
| C16H34 | canonical | 1e-6 | 89.5 | 100.0 | 93.2 | 89.2 | 1.28e-05 | +4.80e-09 | +9.6e-11 |
| C16H34 | Boys | 1e-5 | 37.0 | 95.5 | 47.0 | 25.5 | 6.34e-04 | -9.05e-07 | -1.8e-08 |
| C16H34 | Boys | 1e-6 | 57.1 | 100.0 | 67.7 | 47.0 | 4.41e-05 | +1.60e-08 | +3.2e-10 |
| C32H66 | canonical | 1e-5 | 59.7 | 93.7 | 71.9 | 60.9 | 2.86e-04 | +1.17e-06 | +1.2e-08 |
| C32H66 | canonical | 1e-6 | 81.9 | 99.7 | 87.1 | 81.6 | 2.87e-05 | +1.69e-08 | +1.7e-10 |
| C32H66 | Boys | 1e-5 | 15.5 | 87.5 | 21.2 | 6.1 | 1.16e-03 | -1.83e-06 | -1.9e-08 |
| C32H66 | Boys | 1e-6 | 26.3 | 99.1 | 33.3 | 12.6 | 1.11e-04 | +1.11e-07 | +1.1e-09 |
| (H2O)20 | canonical | 1e-5 | 70.8 | 99.3 | 72.4 | 61.3 | 4.17e-04 | +2.20e-07 | +3.7e-09 |
| (H2O)20 | canonical | 1e-6 | 86.0 | 100.0 | 87.2 | 81.6 | 2.74e-05 | -2.32e-10 | -3.9e-12 |
| (H2O)20 | Boys | 1e-5 | 42.3 | 98.2 | 44.2 | 24.1 | 6.67e-04 | -9.50e-08 | -1.6e-09 |
| (H2O)20 | Boys | 1e-6 | 70.4 | 100.0 | 72.1 | 56.0 | 3.82e-05 | +4.92e-09 | +8.2e-11 |
| (H2O)40 | canonical | 1e-5 | 50.4 | 97.9 | 53.3 | 36.6 | 1.05e-03 | +3.15e-06 | +2.6e-08 |
| (H2O)40 | canonical | 1e-6 | 72.1 | 99.9 | 74.5 | 62.4 | 7.29e-05 | -5.69e-10 | -4.7e-12 |
| (H2O)40 | Boys | 1e-5 | 21.6 | 95.9 | 23.6 | 7.6 | 1.63e-03 | -2.40e-06 | -2.0e-08 |
| (H2O)40 | Boys | 1e-6 | 43.2 | 99.8 | 46.7 | 24.4 | 1.34e-04 | -8.15e-08 | -6.8e-10 |
| trisaccharide | canonical | 1e-5 | 68.0 | 95.6 | 74.2 | 66.8 | 4.99e-04 | +7.03e-07 | +1.1e-08 |
| trisaccharide | canonical | 1e-6 | 81.0 | 99.9 | 84.1 | 78.2 | 3.24e-05 | -8.65e-09 | -1.3e-10 |
| trisaccharide | Boys | 1e-5 | 33.1 | 95.8 | 40.6 | 20.3 | 6.43e-04 | +1.52e-06 | +2.3e-08 |
| trisaccharide | Boys | 1e-6 | 55.9 | 99.9 | 64.2 | 43.7 | 4.65e-05 | +9.67e-09 | +1.5e-10 |
| aaa-bglc | canonical | 1e-5 | 61.8 | 94.0 | 68.2 | 59.0 | 1.58e-03 | -6.62e-07 | -5.7e-09 |
| aaa-bglc | canonical | 1e-6 | 76.6 | 99.6 | 80.3 | 74.0 | 9.16e-05 | +2.06e-07 | +1.8e-09 |

(coefficient Pipek-Mezey, pivoted Cholesky and the other thresholds of Boys and canonical: raw logs.) Canonical
orbitals with the same block rule are listed for comparison: they need 2-3 times the X flops and 4-8 times the rank flops of local orbitals at equal threshold.

### 4.5 Screening the rank update of canonical orbitals by block norms (the cheap alternative)

Per fit row, row blocks of 48 basis functions, block pair (I, J) skipped when || X_I ||_F || X_J ||_F < eps max|K| (the rule
whose flop share was counted in QM_RI_RANKUPDATE_2026-11.md; invariant under orbital rotations, so there is no
"local" version of it):

| system | eps | rank-update flops kept % | \|\|dK\|\|_F | dE1 per atom |
|---|---|---|---|---|
| C16H34 | 1e-6 | 63.1 | 7.03e-04 | +6.1e-06 |
| C16H34 | 1e-7 | 80.2 | 6.20e-05 | +3.8e-07 |
| C16H34 | 1e-8 | 90.9 | 5.03e-06 | +2.5e-08 |
| C32H66 | 1e-6 | 33.9 | 1.79e-03 | +1.9e-05 |
| C32H66 | 1e-7 | 51.5 | 1.83e-04 | +1.4e-06 |
| C32H66 | 1e-8 | 68.3 | 1.68e-05 | +9.5e-08 |
| (H2O)20 | 1e-6 | 60.0 | 2.15e-03 | +1.9e-05 |
| (H2O)20 | 1e-7 | 78.0 | 1.69e-04 | +1.0e-06 |
| (H2O)20 | 1e-8 | 90.7 | 9.90e-06 | +3.8e-08 |
| (H2O)40 | 1e-6 | 41.0 | 5.26e-03 | +5.7e-05 |
| (H2O)40 | 1e-7 | 60.3 | 4.87e-04 | +3.5e-06 |
| (H2O)40 | 1e-8 | 77.4 | 3.97e-05 | +1.7e-07 |
| trisaccharide | 1e-6 | 77.7 | 2.72e-03 | +2.2e-05 |
| trisaccharide | 1e-7 | 93.6 | 1.56e-04 | +9.3e-07 |
| trisaccharide | 1e-8 | 99.0 | 6.82e-06 | +2.5e-08 |

The skipped contributions have the same sign and add up over the fit rows: the error is orders of magnitude
above that of the local-orbital selection (C32H66: 1.9e-5 Eh/atom at 34 % of the rank flops against 2.2e-10 at 18 %). At the K4 limit (5e-7 Eh/atom, eps = 1e-8) the rule saves 1 % (trisaccharide),
9 % (C16H34, (H2O)20), 23 % ((H2O)40) and 32 % (C32H66) of the rank update, and nothing of the X step. Not a route.

### 4.6 Selection fixed from an earlier density (the non-linearity, measured)

Frozen Pipek-Mezey (Mulliken) orbitals W and the selection { max |X| > tau } from the density of iteration s (0 = the
idempotent atomic guess); the converged density is tracked by the projection of 4.3 and K is built with the frozen
selection. "own" = selection taken from the tracked orbitals themselves.

| system | selection from | \|\|P_src - P*\|\|_F | tau | kept % (own selection %) | largest dropped \|X\| / tau | \|\|dK\|\|_F fixed selection | \|\|dK\|\|_F own selection | dE1 per atom, fixed |
|---|---|---|---|---|---|---|---|---|
| C16H34 | guess (idempotent atomic) | 4.10e+00 | 1e-4 | 25.1 (21.4) | 3.0 | 4.08e-03 | 6.18e-03 | +9.0e-07 |
| C16H34 | guess (idempotent atomic) | 4.10e+00 | 1e-6 | 72.3 (64.6) | 3.1 | 6.04e-06 | 2.99e-05 | -1.5e-11 |
| C16H34 | iteration 2 | 4.51e-01 | 1e-4 | 20.9 (20.6) | 1.1 | 5.26e-03 | 5.55e-03 | +5.5e-07 |
| C16H34 | iteration 2 | 4.51e-01 | 1e-6 | 62.1 (61.3) | 1.4 | 3.61e-05 | 3.39e-05 | -1.0e-11 |
| C32H66 | guess (idempotent atomic) | 5.85e+00 | 1e-4 | 9.7 (7.9) | 3.0 | 7.10e-03 | 1.03e-02 | +1.4e-06 |
| C32H66 | guess (idempotent atomic) | 5.85e+00 | 1e-6 | 40.6 (33.2) | 3.0 | 5.06e-05 | 1.12e-04 | +1.4e-11 |
| C32H66 | iteration 2 | 6.16e-01 | 1e-4 | 7.6 (7.5) | 1.1 | 8.99e-03 | 9.83e-03 | +7.3e-07 |
| C32H66 | iteration 2 | 6.16e-01 | 1e-6 | 30.3 (29.7) | 1.6 | 1.03e-04 | 1.14e-04 | +2.5e-10 |
| (H2O)20 | guess (idempotent atomic) | 4.57e+00 | 1e-4 | 20.9 (19.6) | 3.9 | 8.25e-03 | 9.42e-03 | +1.2e-08 |
| (H2O)20 | guess (idempotent atomic) | 4.57e+00 | 1e-6 | 66.9 (69.9) | 46.0 | 1.12e-04 | 4.10e-05 | -1.0e-09 |
| (H2O)20 | iteration 2 | 2.28e-01 | 1e-4 | 20.8 (20.7) | 1.3 | 9.09e-03 | 9.35e-03 | +1.3e-07 |
| (H2O)20 | iteration 2 | 2.28e-01 | 1e-6 | 74.2 (74.2) | 1.4 | 3.08e-05 | 3.10e-05 | +1.7e-11 |
| (H2O)40 | guess (idempotent atomic) | 6.62e+00 | 1e-4 | 9.6 (8.9) | 5.4 | 1.58e-02 | 1.90e-02 | -1.0e-07 |
| (H2O)40 | guess (idempotent atomic) | 6.62e+00 | 1e-6 | 42.4 (43.2) | 40.0 | 2.32e-04 | 1.37e-04 | -2.2e-09 |
| (H2O)40 | iteration 2 | 3.45e-01 | 1e-4 | 9.4 (9.4) | 1.3 | 1.89e-02 | 1.92e-02 | -6.2e-07 |
| (H2O)40 | iteration 2 | 3.45e-01 | 1e-6 | 46.9 (46.9) | 2.5 | 1.17e-04 | 1.17e-04 | -3.0e-10 |
| trisaccharide | guess (idempotent atomic) | 7.02e+00 | 1e-4 | 18.7 (17.1) | 5.5 | 7.23e-03 | 7.79e-03 | +2.5e-06 |
| trisaccharide | guess (idempotent atomic) | 7.02e+00 | 1e-6 | 64.6 (61.5) | 17.0 | 4.24e-05 | 4.94e-05 | +5.0e-10 |
| trisaccharide | iteration 2 | 1.24e+00 | 1e-4 | 16.6 (16.5) | 1.6 | 8.02e-03 | 8.24e-03 | +2.1e-06 |
| trisaccharide | iteration 2 | 1.24e+00 | 1e-6 | 60.6 (60.5) | 2.2 | 4.68e-05 | 4.92e-05 | +7.6e-11 |

(iteration 1 and tau = 1e-5: raw logs; they lie between the rows shown.)

- A selection from iteration 1 or 2 (|| P - P* ||_F = 0.2 .. 5) is as good as the own selection on every system: || dK ||
  within 15 %, largest dropped block 1.1-2.5 tau (iteration 2) and 1.4-5.5 tau (iteration 1).
- A selection from the GUESS is as good on the alkanes (largest dropped block 3 tau) and worse on the water clusters
  and the trisaccharide at tight thresholds (largest dropped block 19-46 tau on (H2O)20 and 17-40 tau on (H2O)40 at tau = 1e-5 .. 1e-6, 11-17 tau on the trisaccharide; || dK || up to 2.7 times that of the own selection at tau = 1e-6 on the water clusters): the second term of the bound in 4.3 (the tail of dP S w_i, not
  controlled by tau) is visible there. On the alkanes the guess selection keeps up to 25 % more blocks than needed.
- So "fixed from the guess" is the wrong point in time; "fixed after the first one or two iterations" costs one or two
  dense builds and has no measurable non-linearity error at the converged density.

**The local build as a loose operator with correction (H1 + H2).** e(P) = K~(P) - K(P) for the tracked orbitals and the
selection of the reference iteration; g_img of e / 2 without correction and of (e(P_k) - e(P_ref)) / 2 with it, five
iterations after the reference (the corrected value is reached after one iteration and stays), in the probe's own SCF:

| system | reference iteration (\|\|P_ref - P*\|\|_F from the table above where listed) | tau | X / rank flops % | g_img uncorrected | g_img corrected (5 iterations after the reference) | \|g\| of the SCF at the reference / 5 iterations later |
|---|---|---|---|---|---|---|
| C16H34 | 2 | 1e-4 | 30 / 14 | 1.1e-02 | 1.5e-03 | 4.8e-01 / 2.1e-04 |
| C16H34 | 2 | 1e-5 | 53 / 32 | 1.2e-03 | 2.4e-04 | 4.8e-01 / 2.1e-04 |
| C16H34 | 4 | 1e-4 | 30 / 14 | 1.2e-02 | 6.9e-05 | 1.8e-02 / 1.3e-05 |
| C16H34 | 4 | 1e-5 | 53 / 32 | 1.1e-03 | 8.0e-06 | 1.8e-02 / 1.3e-05 |
| C32H66 | 2 | 1e-4 | 12 / 3 | 1.7e-02 | 2.5e-03 | 6.7e-01 / 2.6e-04 |
| C32H66 | 2 | 1e-5 | 25 / 8 | 2.1e-03 | 4.4e-04 | 6.7e-01 / 2.6e-04 |
| C32H66 | 4 | 1e-4 | 12 / 3 | 1.9e-02 | 1.0e-04 | 2.1e-02 / 1.6e-05 |
| C32H66 | 4 | 1e-5 | 24 / 8 | 2.1e-03 | 1.3e-05 | 2.1e-02 / 1.6e-05 |
| (H2O)20 | 2 | 1e-4 | 21 / 8 | 1.6e-02 | 1.1e-03 | 2.4e-01 / 2.8e-04 |
| (H2O)20 | 2 | 1e-5 | 48 / 27 | 1.0e-03 | 1.2e-04 | 2.4e-01 / 2.8e-04 |
| (H2O)20 | 4 | 1e-4 | 21 / 8 | 1.6e-02 | 7.0e-05 | 2.7e-02 / 1.4e-05 |
| (H2O)20 | 4 | 1e-5 | 48 / 27 | 1.0e-03 | 8.7e-06 | 2.7e-02 / 1.4e-05 |
| (H2O)40 | 2 | 1e-4 | 9 / 2 | 3.0e-02 | 2.2e-03 | 3.6e-01 / 4.9e-04 |
| (H2O)40 | 4 | 1e-4 | 9 / 2 | 3.0e-02 | 2.1e-04 | 4.0e-02 / 2.6e-05 |

(reference iteration 1 and tau = 1e-3: raw logs.)

The tracked local operator is smooth: the correction removes 90-99.7 % of its error, and the rest scales with the
distance of the reference from the converged density, as for a linear operator. In units of |g| at the reference the
corrected error is 3e-3 .. 5e-3 at tau = 1e-4 and 3e-4 .. 7e-4 at tau = 1e-5 (alkanes and water clusters; the sugar
systems were not run). The sparse-tensor operator of section 3.4
has 9e-3 at t = 1e-3 (K3 failed: 47-75 builds), 4e-4 .. 9e-4 at t = 1e-4 (+1 to +2 builds on the alkanes, (H2O)40 and
the trisaccharide, +11 on aaa-bglc, no convergence in 57 builds with def2-TZVP) and about 1e-4 at t = 1e-5 (+1, +2 with
def2-TZVP). By this measure a local loose operator needs tau = 1e-5 to behave like the sparse tensor at 1e-4, and
tau = 1e-6 to behave like it at 1e-5. This equivalence is an inference from the error level, not a run.

### 4.7 The existing occ-RI-K code at loose thresholds (run, baseline binary)

`-qm.ri_occ_threshold t` (INACTIVE option: coefficient Pipek-Mezey, selection frozen at max |dP| < 1e-2, tracked factor,
on the tile tensor) is the nearest thing to "pure H2" that can be run today. Whole SCF with it, n = 1:

| system | t | iterations (dense RI-JK) | E - E(dense RI-JK) (Eh) | per atom | X flops / K flops of dense, as counted by the code |
|---|---|---|---|---|---|
| C32H66 | 1e-3 | not converged in 40 (11) | - | - | 71 / 1.9 % |
| C32H66 | 1e-4 | not converged in 40 (11) | - | - | 80 / 5.0 % |
| C32H66 | 1e-5 | 19 (11) | -7.6e-7 | -7.7e-9 | 89 / 13 % |
| C32H66 | 1e-6 | 11 (11) | +1.6e-8 | +1.7e-10 | 94 / 27 % |
| C64H130 | 1e-5 | 22 (11) | -2.1e-6 | -1.1e-8 | 72 / 2.7 % |
| C64H130 | 1e-6 | 11 (11) | +9.6e-8 | +5.0e-10 | 78 / 6.9 % |
| (H2O)40 | 1e-4 | 12 (12) | +1.7e-4 | +1.4e-6 | 95 / 7.1 % |
| (H2O)40 | 1e-5 | 12 (12) | +3.0e-6 | +2.5e-8 | 100 / 23 % |
| (H2O)40 | 1e-6 | 12 (12) | +5.1e-9 | +4.3e-11 | 100 / 53 % |
| trisaccharide | 1e-3, 1e-4 | not converged in 40 (13) | - | - | 99 / 13 %, 99 / 37 % |
| trisaccharide | 1e-5 | 15 (13) | +2.0e-6 | +3.0e-8 | 100 / 70 % |
| trisaccharide | 1e-6 | 13 (13) | +1.1e-8 | +1.6e-10 | 100 / 91 % |
| aaa-bglc | 1e-5 | not converged in 40 (15) | - | - | 100 / 51 % |
| aaa-bglc | 1e-6 | 21 (15) | +1.6e-8 | +1.3e-10 | 100 / 80 % |

- **K4 is not the binding figure, K3 is.** At t = 1e-5 the energy error is 8e-9 .. 3e-8 Eh/atom on every system (K4
  limit 5e-7), at t = 1e-6 below 5e-10; even t = 1e-4 misses K4 only by a factor 3 on (H2O)40. But the SCF needs 19
  instead of 11 iterations (C32H66) and 22 instead of 11 (C64H130) at 1e-5, and does not converge at all at 1e-4
  (alkane, trisaccharide) or at 1e-5 (aaa-bglc).
- At t = 1e-6 the iteration count is that of the dense SCF on the alkanes, the water cluster and the trisaccharide
  (K3 met), and **21 instead of 15 on aaa-bglc (K3 violated by 6)**. The earlier documents add: no convergence with
  def2-TZVP on C16H34. So "pure H2 at 1e-6 meets K3" holds for four of five systems with THIS implementation
  (coefficient Pipek-Mezey, 16-function tiles, selection frozen at max |dP| < 1e-2, tracked factor); whether the
  failures belong to the method or to these choices is the open point of H2.
- This code is not the kernel of the cost model: it restricts X by the factor blocks only (X flops 72-100 % of
  dense) and runs on the packed tile tensor without column compaction. Per build on the machine otherwise idle:
  (H2O)40 5171 ms (t = 1e-6) and 3693 ms (1e-5) against 2860 ms dense in the same queue; C64H130 18.7 s and 15.6 s
  against 8.8 s dense, peak RSS 71 GB against 14 GB. **With the code that exists, occ-RI-K is 1.3-2.1 times SLOWER per
  build than the column-compact dense kernel**; the gain of the Nov 6 document was against the old packed kernel.
  Its counted K flops at C64H130 (6.9 % at 1e-6, 2.7 % at 1e-5) agree with the extrapolation used below (6 %, 2 %).
- Flop counts per system at t = 1e-6: the code's tile selection keeps 27-91 % of the rank update where the atom-block
  selection of 4.4 with overlap-based orbitals keeps 18-51 %.

### 4.8 Cost model and bound for H2

Per build f = w_X f_X + w_R f_R + w_J (+ the tracking, n^2 r, below 1 % of a build). Flop fractions at the gate
systems:

| system | tau | X flops (of the useful dense X) | X flops (of the executed dense X) | rank flops | source |
|---|---|---|---|---|---|
| (H2O)40 | 1e-4 / 1e-5 / 1e-6 / 1e-7 | 9.0 / 26.0 / 50.9 / 76.6 % | 4.8 / 13.8 / 27 / 41 % | 2.0 / 9.0 / 28.3 / 59.2 % | measured (4.4) |
| C32H66 | 1e-4 / 1e-5 / 1e-6 / 1e-7 | 11.6 / 24.2 / 39.4 / 55.4 % | 8.4 / 17.5 / 29 / 40 % | 2.9 / 8.0 / 18.2 / 32.7 % | measured |
| C64H130 | 1e-4 / 1e-5 / 1e-6 / 1e-7 | 4.5 / 11.1 / 21 / 35 % | 3.1 / 7.7 / 14.5 / 24 % | 0.6 / 2.0 / 6.0 / 14 % | EXTRAPOLATED: C32H66 value times the C16H34 -> C32H66 factor of the same threshold |

The C64H130 row is not a measurement. The extrapolation is conservative in the sense that the fraction falls
faster once the chain is longer than the reach (asymptotically 1/N for X and 1/N^2 for the rank update at fixed
(A, i) pair count per orbital); the occ-RI-K prototype of Nov 6 counted 12-14 % (X, with the sparse tensor) and 4-10 %
(rank) at C64H130 for t = 1e-6 .. 1e-7 (QM_RI_OCCK_2026-11.md), the same range.

Measured exponent of the local build between C16H34 and C32H66 (flops): X step N^1.75 (tau 1e-4) to N^2.2 (1e-6), rank
update N^1.7 to N^2.3; the dense build has N^3.1 and N^3.9 on the same pair. Because the fit index does not localise
(4.4), the expected exponent for larger chains is p = 2, not 1; for the 3D cluster (H2O)20 -> (H2O)40 the measured
flop exponents at tau = 1e-6 are X N^2.9 and rank N^2.9 (dense: N^3.5 and N^4.0).

Bounds (section 7): pure H2 at tau = 1e-6, every build local, at the rates of the dense kernels: R = 0.40 at C64H130
and 0.55 at (H2O)40; with block kernels at half the dense rate 0.48 and 0.76. As the loose operator of H1 with
tau = 1e-5 and three dense builds: 0.65 and 0.69.

## 5. H3: pair-atomic fit

### 5.1 The fit and its error (derivation)

Global fit: the pair density rho_mk = phi_m phi_k is replaced by rho~_mk = sum_Q c^Q_mk Q with c = V^-1 (Q|mk),
V = (P|Q); (mk|nl) ~ (rho~_mk | rho~_nl). Galerkin condition: (Q | rho_mk - rho~_mk) = 0 for every fit function Q.

Pair-atomic fit: for m on atom A and k on atom B only the fit functions of the domain D(A, B) = { Q on atoms within r
of A or of B } are used, c_loc = V_DD^-1 (D|mk), zero outside D. Let d = c_loc - c (per pair).

Robust form of the integral, with the unfitted 3-index integrals T = (Q|mk):

    (mk|nl) ~ c_loc,mk . T_nl + T_mk . c_loc,nl - c_loc,mk^T V c_loc,nl

c_loc lies in the fit space, so c_loc,mk . T_nl = c_loc,mk^T V c_nl (Galerkin condition of the global fit), and

    robust local value = c_mk^T V c_nl - d_mk^T V d_nl       (exactly)

The error against the DENSE RI integral is - d_mk^T V d_nl: second order in the fit difference, and

    dK_mn = - sum_kl P_kl d_mk^T V d_nl = - sum_i (D_mi | D_ni),   D_mi = sum_k d_mk V_ki

is negative semidefinite: the robust pair-atomic exchange energy lies ABOVE the dense RI-K energy,
dE1 = +1/4 sum_Q || (L^T d)^Q V ||_F^2 >= 0. The non-robust form c_loc^T V c_loc has the first-order error
c^T V d + d^T V c + d^T V d.

### 5.2 Cost with canonical orbitals (derivation)

    X_c[Q, m, i] = sum_k c_loc^Q_mk V_ki       non-zero only for m in loc(Q): rows with a pair partner whose domain holds Q
    X_T[Q, m, i] = sum_k T^Q_mk V_ki           dense in m (unfitted integrals: the X step of today, on T instead of B)
    K = sum_Q [ X_c X_T^T + X_T X_c^T ] - sum_QQ' X_c[Q] V_QQ' X_c[Q']^T

    flops:  X_T          2 naux nnz r                              (as the X step now)
            cross term   2 sum_Q n_loc(Q) n r                      (one GEMM per Q, symmetrised)
            Y = V X_c    2 naux sum_m naux_loc(m) r                 (the Coulomb interaction of the local fits is long-ranged)
            X_c Y^T      2 sum_Q n_loc(Q) n r

against naux n^2 r of the dense rank update. With n_loc and naux_loc independent of N this is O(N^3) (p = 3). Setup: no
global solve B = L^-1 T, only the Cholesky factor for J and local factorisations of V_DD. J needs the global fit and no
fitted tensor: g' = T P (one stream), c = V^-1 g', J = T^T c (second stream).

### 5.3 Measured: error of the domain-restricted fit against the dense RI-K (converged density)

numpy probe on PySCF integrals (section 9), def2-SVP, def2-universal-JKFIT. dE1 = -1/4 Tr(P dK) per atom (first-order
energy error against dense RI-K; K4 limit 5e-7 Eh/atom); "domain" = mean number of fit functions per atom pair.

| system | r (A) | domain (of naux) | robust: \|\|dK\|\|_F | robust: dE1 per atom | non-robust: dE1 per atom |
|---|---|---|---|---|---|
| C16H34 | 0 (A and B only) | 71 of 1812 | 4.6e-2 | +4.9e-5 | +5.6e-4 |
| C16H34 | 2 | 296 | 4.1e-3 | +2.7e-6 | +9.2e-6 |
| C16H34 | 3 | 781 | 5.5e-4 | +2.9e-7 | +5.7e-7 |
| C16H34 | 4 | 896 | 2.9e-4 | +1.6e-7 | +1.9e-7 |
| C16H34 | 6 | not extracted | 7.4e-5 | +3.5e-8 | +3.6e-8 |
| C32H66 | 3 | 830 of 3588 | 8.5e-4 | +3.4e-7 | +6.3e-7 |
| (H2O)20 | 0 | 73 of 2260 | 1.9e-2 | +4.2e-5 | +4.3e-4 |
| (H2O)20 | 2 | 237 | 3.3e-3 | +5.7e-6 | +5.4e-6 |
| (H2O)20 | 3 | 575 | 1.1e-3 | +1.7e-6 | +1.6e-6 |
| (H2O)20 | 4 | 1117 | 4.2e-4 | +5.9e-7 | +6.1e-7 |
| trisaccharide | 3 | 1124 of 3158 | 1.4e-3 | +1.7e-6 | +1.9e-6 |

- The sign is as derived: the robust energy is above the dense RI-K energy in every row.
- The second-order form helps by a factor 10 at r = 0 and by less than 2 from r = 3 A on: with a domain of several
  hundred functions the fit difference d is small and structured, and the non-robust cross terms nearly cancel.
- **K4 (5e-7 Eh/atom) needs r >= 3 A on the alkanes (domain about 800 functions, 22 atoms) and r > 4 A on (H2O)20
  (domain above 1100 functions, half the cluster).** The strict pair-atomic fit (r = 0) is 100 times off.

### 5.4 Cost counts and bound (canonical orbitals)

Counted on the same systems: n_loc(Q) = rows m that carry a fit coefficient on Q (m within r of Q's atom, or a pair
partner of such an atom; pairs with max |(Q|mk)| > 1e-6), naux_loc(m) = fit functions that occur in a fit of row m.
Cost of the three robust terms in units of the dense rank update (cross + V X_c + X_c Y):

| system | r (A) | n_loc of n | naux_loc of naux | cross + V X_c + X_c Y = total |
|---|---|---|---|---|
| C16H34 | 3 | 303 of 394 | 1396 of 1812 | 1.54 + 7.08 + 1.54 = 10.2 |
| C32H66 | 3 | 355 of 778 | 1638 of 3588 | 0.91 + 4.21 + 0.91 = 6.0 |
| (H2O)20 | 3 | 466 of 480 | 2192 of 2260 | 1.94 + 9.13 + 1.94 = 13.0 |
| (H2O)20 | 4 | 480 of 480 | 2259 of 2260 | 2.00 + 9.41 + 2.00 = 13.4 |

n_loc and naux_loc still grow from C16H34 to C32H66 (the reach of a pair plus the domain radius is about 15 A on each
side); taking 400 rows and 1900 fit functions as the chain limit (estimate), C64H130 (n 1546) gives
0.52 + 2.46 + 0.52 = 3.5 dense rank updates, and the three terms equal ONE dense rank update only at n about 5400
(C220H442). The dominating term is Y = V X_c: the Coulomb interaction between local fit densities is long-ranged and
has no local form.

Bound at C64H130/def2-SVP: build = X_T (as the X step now, 0.30) + 3.5 x 0.655 + J = 2.6 dense builds; the setup saves
the solve (11.2 s). R = (120.1 - 11.2 + 11 x 8.32 x 1.6) / 100 = 2.6. (H2O)40: every row is local to every fit function,
the three terms cost about 13 rank updates. **H3 with canonical orbitals is slower than the dense build at every size
of the test set; best R >> 1 at both gate systems.** Exponent: p = 3 (derived), but with a constant that pays only
beyond n about 5400 on a chain and later in 3D. With local orbitals the X_c and X_T factors shrink as in H2, but then
H2 alone does the same work without the three-term form and without the fit error.

What survives of H3 is its fit as a cheaper SETUP (non-robust local fit instead of the global solve), section 6.

## 6. H4: the setup solve and the Cholesky factorisation

### 6.1 Flops (measured times, counted flops)

| | C64H130/def2-SVP | (H2O)40/def2-SVP |
|---|---|---|
| naux, solved (non-zero) columns | 7140, 193400 of 1195831 | 4520, 195852 of 461280 |
| solve B = L^-1 T: time, flops naux^2 per column, rate | 11.18 s, 9.86e12, 882 GF/s | 4.56 s, 4.00e12, 877 GF/s |
| Cholesky: time, flops naux^3 / 3, rate | 1.88 s, 1.21e11, 64 GF/s | 0.51 s, 3.08e10, 61 GF/s |
| 3-index integrals | 4.61 s | 2.55 s |
| setup total (share of the RI wall) | 18.4 s (15 %) | 8.1 s (18 %) |

The solve runs at the dgemm rate of the machine (about 0.8-0.9 TF/s on 24 threads): only fewer flops help. The
Cholesky factorisation runs at the rate of ONE core (a P-core alone gives 75 GF/s in an L2-resident dgemm): it is a
single sequential LAPACK call. A blocked factorisation under OpenMP at the solve's rate would take about 0.15 s at
C64H130; that is an exact saving of about 1.7 s (1.4 % of the wall) and 0.45 s at (H2O)40 (estimate from the rates, not
built).

### 6.2 Is L sparse? (derivation)

(P|Q) is a Coulomb matrix: the charge-carrying functions couple as 1/R, so V has no zero and its Cholesky factor has no
structural zero under any ordering; fill-in is not the question. The numerical question is how many elements of L and
L^-1 are above a threshold, and whether the columns of B can be solved on a subset of the rows.

### 6.3 Solving only the significant rows of a column (derivation)

Column c of B: b = L^-1 t, b_Q = (t_Q - sum_{P < Q} L_QP b_P) / L_QQ. Let Dom be the rows with |b_Q| > tau. Forward
substitution on the principal submatrix L[Dom, Dom] gives b' with

    L[Dom, Dom] (b' - b_Dom) = L[Dom, not Dom] b_notDom,    | b_P | <= tau outside Dom

so the error of a kept element is bounded by tau || L[Dom, Dom]^-1 || || L[Dom, not Dom] ||. Flops |Dom|^2 instead of naux^2
per column. Two catches: (1) Dom must be known BEFORE the solve; (2) L[Dom, Dom] is a submatrix of a triangular factor,
not the factor of V[Dom, Dom], and its inverse is not bounded by the condition of V.

### 6.4 Measured (numpy probe, def2-SVP, unit-diagonal metric; natural order = input atom order, RCM = aux atoms in reverse Cuthill-McKee order of the bond graph)

Share of the elements of L and of L^-1 above a threshold, and condition number of the normalised metric:

| system, order | L > 1e-2 | L > 1e-4 | L > 1e-6 | L > 1e-8 | L^-1 > 1e-2 | L^-1 > 1e-4 | L^-1 > 1e-6 | cond |
|---|---|---|---|---|---|---|---|---|
| C16H34, natural | 14 % | 56 % | 75 % | 78 % | 48 % | 76 % | 79 % | 6.5e8 |
| C16H34, RCM | 15 % | 52 % | 74 % | 79 % | 44 % | 73 % | 79 % | 6.5e8 |
| C32H66, natural | 7 % | 38 % | 67 % | 77 % | 37 % | 69 % | 79 % | 9.8e8 |
| C32H66, RCM | 8 % | 35 % | 63 % | 76 % | 32 % | 62 % | 77 % | 9.8e8 |
| (H2O)20, natural | 10 % | 67 % | 93 % | 95 % | 43 % | 91 % | 99 % | 2.5e8 |
| (H2O)20, RCM | 10 % | 70 % | 97 % | 99 % | 42 % | 90 % | 100 % | 2.5e8 |
| (H2O)40, natural | 6 % | 58 % | 93 % | 97 % | 37 % | 88 % | 100 % | 7.2e8 |
| (H2O)40, RCM | 6 % | 62 % | 96 % | 99 % | 38 % | 88 % | 100 % | 7.2e8 |
| trisaccharide, natural | 12 % | 76 % | 99 % | 100 % | 52 % | 93 % | 100 % | 2.2e9 |

(about 21 % of the triangle stays below 1e-10 on the chains; not analysed, the all-trans chain has a mirror plane.)
L and L^-1 are numerically dense; the ordering changes the counts by a few per cent. From C16H34 to C32H66 the share
above 1e-4 falls from 56 to 38 %, not by half: the factor is not banded. Dropping elements of L below 1e-6 would
remove a third of the flops at C32H66 at most; its error was not measured, because the next test failed first.

Forward substitution on the significant rows only (rows with |b_Q| > tau taken from the exact column, 400 random
non-zero columns per system; "rows" = mean share of the rows kept, "flops" = mean |Dom|^2 / naux^2):

| system (natural order) | tau | rows | flops | largest error of a kept element |
|---|---|---|---|---|
| C16H34 | 1e-4 / 1e-6 / 1e-8 / 1e-10 | 11 / 38 / 60 / 71 % | 3.6 / 27 / 52 / 63 % | 2.5e7 / 1.3e5 / 1.0e1 / 4.1e-1 |
| C32H66 | 1e-4 / 1e-6 / 1e-8 / 1e-10 | 5.9 / 26 / 53 / 68 % | 1.1 / 14 / 42 / 59 % | 2.0e17 / 2.9e19 / 4.0e12 / 1.9e11 |
| (H2O)20 | 1e-4 / 1e-6 / 1e-8 / 1e-10 | 4.5 / 21 / 43 / 68 % | 1.6 / 15 / 36 / 62 % | 1.6e6 / 1.5e5 / 2.4e1 / 8.9e-1 |
| (H2O)40 | 1e-4 / 1e-6 / 1e-8 / 1e-10 | 3.6 / 16 / 36 / 60 % | 1.2 / 11 / 30 / 53 % | 6.3e11 / 1.2e12 / 7.1e7 / 9.2e6 |
| trisaccharide | 1e-4 / 1e-6 / 1e-8 | 7.1 / 29 / 53 % | 2.5 / 22 / 47 % | 1.1e6 / 1.7e4 / 7.6e1 |

**The restricted substitution is unstable** on every system: the error is not of the order tau but 1e4 .. 1e19 at
tau = 1e-6. L[Dom, Dom] is not the factor of V[Dom, Dom], and its inverse is not bounded by the condition of V (1e8 .. 1e9 here). Interpretation, not
verified: functions on one atom are strongly coupled, and leaving out one row of such a group breaks a cancellation
that the full substitution relies on. The RCM order does not change this (largest errors 5e1 .. 4e6 at C16H34, 7e9 .. 2e15 at C32H66). The probe was not cross-checked by a
second implementation; its trivial limit (all rows kept) is the dense solve. A stable restriction to a row subset is
the fit on V[Dom, Dom], which is the local fit of H3.

### 6.5 Bound

- Exact: parallel Cholesky, about 1.7 s at C64H130 and 0.45 s at (H2O)40 (estimate, 6.1).
- Approximate: the non-robust local fit (section 5.3) as the setup, B_loc = L^T c_loc on the non-zero columns: per
  column |D|^2 for the local solve plus naux |D| for the back-transformation instead of naux^2; with r = 4 A on a chain
  (|D| about 1000 of 7140 at C64H130) the solve falls from 11.2 s to roughly 2-3 s including the local factorisations
  (estimate from flop counts, not built, not timed). Its energy error is first order: +1.9e-7 Eh/atom at r = 4 A
  (C16H34), +6.3e-7 at r = 3 A (C32H66, above K4), +6.1e-7 at r = 4 A on (H2O)20 (above K4). For the water cluster
  the domain that meets K4 is more than half of the cluster and nothing is saved.
- Upper bound of H4 on its own: the whole solve and nine tenths of the Cholesky, 12.9 s of 120.1 s at C64H130
  (R 1.20 -> 1.07) and 5.0 s of 44.5 s at (H2O)40 (R 1.11 -> 0.99). Realistic at K4: about 9-10 s at C64H130 (R 1.11),
  about 0.5 s at (H2O)40. H4 does not pass the gate alone and matters only on top of cheaper builds (section 7).
- The existing `-qm.ri_fit_radius` (local fit in batched builds) is a different code path and was not re-measured.

## 7. Cost model and combined ceilings

Model: wall = (wall today - builds - setup) + setup' + (build time today) x (dense-equivalent builds). A build that
does a fraction f_X of the executed X flops and f_R of the rank-update flops costs w_X f_X + w_R f_R + w_J of a dense
build (shares w from section 2; loose builds of the corrected scheme pay the J pass twice, because g_Q no longer
falls out of a complete X). Corrected scheme: N f + 3 dense builds, no extra iteration (the measured +1 is not
charged: best case). "Flop ideal" = the truncated kernels run at the GF/s of the dense ones, which no block-sparse
kernel in this tree has reached (the Nov 6 prototype needed 38 % of the time for about 11 % of the flops at C64H130, the sparse tensor
is slower than the band kernel at equal work, 3.4); "half rate" doubles the X and rank parts. Every R is against the
exact wall of Part A (100.0 s and 40.0 s).

| variant | assumptions | C64H130: builds (dense equiv.), wall s, R | (H2O)40: builds (dense equiv.), wall s, R |
|---|---|---|---|
| dense RI-JK today (measured) | Part A | 11.0, 120, **1.20** | 12.0, 44, **1.11** |
| H1, sparse B t = 1e-4, dense rank update | corrected, 3 dense builds, no extra iteration; f_X = stored tiles / executed band | 12.3, 131, **1.31** | 11.4, 43, **1.07** |
| H1, sparse B t = 1e-4 + output mask of K at 1e-4 | as above; mask error NOT measured; K3 fails on aaa-bglc and def2-TZVP at this t | 6.5, 83, **0.83** | 9.2, 37, **0.92** |
| H1, sparse B t = 1e-5 + output mask of K at 1e-6 | as above at the K3-safe level (+1 build measured, not charged) | 8.2, 97, **0.97** | 12.6, 46, **1.15** |
| H2 pure, tau = 1e-6, flop ideal | every build local, dense kernel rates, no extra iteration | 1.4, 40, **0.40** | 3.9, 22, **0.55** |
| H2 pure, tau = 1e-6, block kernels at half the dense rate | as above, X and rank parts cost twice their flops | 2.3, 48, **0.48** | 7.0, 30, **0.76** |
| H2 pure, tau = 1e-7, flop ideal | tighter threshold | 2.3, 48, **0.48** | 6.2, 28, **0.71** |
| H1 + H2, local loose build tau = 1e-5, corrected | 3 dense builds, flop ideal, no extra iteration | 4.4, 65, **0.65** | 6.0, 28, **0.69** |
| H1 + H2, local loose build tau = 1e-4, corrected | 3 dense builds, flop ideal; error level at which K3 failed for the sparse tensor | 4.1, 63, **0.63** | 5.1, 25, **0.63** |
| H4 alone, upper bound | whole solve and 90 % of the Cholesky removed | 11.0, 107, **1.07** | 12.0, 39, **0.99** |
| H2 pure tau = 1e-6 (flop ideal) + H4 upper bound | stacked ceiling | 1.4, 27, **0.27** | 3.9, 17, **0.42** |
| H2 pure tau = 1e-6 (half rate) + H4 at K4 | stacked, realistic assumptions: local fit r = 4 A on the chain (75 % of the solve), nothing on water, parallel Cholesky | 2.3, 38, **0.38** | 7.0, 30, **0.75** |
| H1 + H2 (tau = 1e-5) + H4 | stacked ceiling of the corrected scheme; the dense builds need the dense B, so only the Cholesky part of H4 applies | 4.4, 63, **0.63** | 6.0, 27, **0.68** |

- H1 with the operators that are linear in P does not reach 0.8 at either system, even with an output mask whose
  error was not measured, and gives nothing with the dense rank update.
- Everything below 0.8 contains the local-orbital build of H2.
- Stacking: H1 on top of H2 does NOT add: pure H2 at tau = 1e-6 (no dense build at all) is below the corrected scheme
  at tau = 1e-5 (three dense builds) at C64H130 (0.40 against 0.65), because three dense builds are 25 s there, and
  equal within the uncertainty of the kernel rate at (H2O)40 (0.55-0.76 against 0.69). H1 is the fallback if pure H2
  fails K3 at a class, not an addition.
- H4 adds to pure H2 only: without dense builds the dense B is not needed and the solve can be replaced (ceiling
  0.27 at C64H130, 0.42 at (H2O)40); with the K4-compatible local fit about 0.10 at C64H130 and nothing at (H2O)40.
  With the corrected scheme only the Cholesky part applies.

**Expected exponent K2 per variant** (builds per iteration ~ N^p; reasoning in the sections named):

| variant | p | why |
|---|---|---|
| dense RI-JK | 4 (rank update), X step 3 on a chain | naux n^2 r; measured 3.9-4.0 between C32H66 and C64H130 |
| H1, linear loose operator | 4 with a constant 3 / N_it + f | the dense refresh builds stay; the loose builds are N^3 (sparse B, masked output) |
| H2 pure | 2 at the sizes of the test set (measured 1.7-2.3 C16H34 -> C32H66, 2.9 (H2O)20 -> (H2O)40), 1 only beyond the reach of the 1/R tail in the fit index | 4.4, 4.8; J pass N^2, tracking N^3 with a small constant |
| H1 + H2 | 4 with the constant 3 / N_it (three dense builds), local part as H2 | 3.2 |
| H3, canonical orbitals | 3, constant 3.5 dense rank updates at C64H130 | 5.2, 5.4 |
| H4 | setup solve N^3 on a chain today (naux^2 x non-zero columns); local fit N^1 .. N^2 | 6.5 |

## 8. Gate

Best case R = wall(variant) / wall(exact) from section 7; "measured" and "estimate" are marked. Abort rule of the plan: best
R > 0.8 at C64H130/def2-SVP ends a candidate. The gate decision is the operator's; the last column is a recommendation.

| | H1 multi-stage SCF | H2 local RI-K | H1 + H2 (local loose build, corrected) | H3 pair-atomic fit | H4 setup |
|---|---|---|---|---|---|
| best R, C64H130/SVP (today 1.20, measured) | 0.83 with an output mask of K whose error was not measured; 1.31 (no gain) with the dense rank update; the sparse tensor that exists is slower than the dense kernel (measured) | 0.40 flop ideal, 0.48 at half the dense kernel rate (flop fractions EXTRAPOLATED from C16H34 and C32H66; the existing occ-RI-K code is 2.1x slower than dense, measured) | 0.65 (three dense builds are 25 s) | 2.6 (three robust terms = 3.5 dense rank updates, estimate from counted domains) | 1.07 if the whole solve and 90 % of the Cholesky vanished |
| best R, (H2O)40/SVP (today 1.11, measured) | 0.92 with the unmeasured mask; 1.07 without | 0.55 flop ideal, 0.76 at half rate (flop fractions measured); below 0.8 only if the block kernel reaches 46 % of the dense rate | 0.69 | far above 1 (every row local to every fit function: about 13 dense rank updates) | 0.99 |
| energy error (K4: 5e-7 Eh/atom) | none at the fixed point: the last builds are dense. Measured: 52 converged probe runs on five systems agree with the dense E_elec to 1e-10 Eh | truncation of X blocks, first order in the dropped blocks. tau = 1e-6: \|dE1\| <= 9e-10 Eh/atom on six systems (probe), SCF with the existing code <= 5e-10; tau = 1e-5: <= 1e-7 (probe), 3e-8 (SCF) | none at the fixed point (as H1) | restricted fit, second order with the robust form, energy above dense RI-K (derived, confirmed). r = 3 A: 3.4e-7 (C32H66), 1.7e-6 (trisaccharide, (H2O)20); r = 4 A on (H2O)20 5.9e-7: K4 fails on the compact systems | parallel Cholesky: exact. Local-fit setup: first order, 1.9e-7 (C16H34, r = 4 A), above K4 on water at r <= 4 A. Solving only the significant rows: unstable, errors up to 1e19 (measured) |
| convergence (K3: at most +1) | corrected scheme, measured: +1 build with t <= 1e-5 on C32H66, (H2O)40, trisaccharide, aaa-bglc, +2 with def2-TZVP (C16H34); t = 1e-4: +1 (C32H66, C64H130), +2 ((H2O)40, trisaccharide), +11 (aaa-bglc), no convergence in 57 builds (def2-TZVP); t = 1e-3 and any loose J: fails | THE risk. Existing code at t = 1e-6: +0 on C32H66, C64H130, (H2O)40, trisaccharide, **+6 on aaa-bglc**; at 1e-5: +8, +11, 0, +2, no convergence; def2-TZVP no convergence (Nov 6 document). Not known whether the method or the implementation (coefficient PM, tiles, freeze rule) fails | inferred from the error level only (tau = 1e-5 like the sparse tensor at 1e-4, tau = 1e-6 like 1e-5); not run | not tested | not applicable |
| memory (K6: at most the compact tensor) | a second, loose tensor: +5.6 GB (t = 1e-4) to +8.8 GB (1e-5) on 11 GB at C64H130: K6 violated unless the loose operator is a mask on the dense tensor | the dense compact tensor plus selection tables; the kept X blocks are smaller than the dense X: K6 met (estimate). The existing code holds the packed tile tensor (71 GB at C64H130): not acceptable | as H2 | unfitted integrals only (same size), plus local fit coefficients | smaller |
| cheapest next falsification | error of the output mask as an operator (numpy, minutes); would move R from "bound" to "estimate", not below 0.8 | (1) numpy SCF with atom blocks, overlap-based orbitals, selection fixed after iteration 2, tau = 1e-6 on aaa-bglc and on C16H34/def2-TZVP: does K3 hold? (2) throwaway block kernel for the selected X and rank update on (H2O)40 and C32H66: is 46 % of the dense rate reachable? | only if (1) fails: the same numpy SCF with the correction | none | none |
| recommendation | **stop** as a candidate of its own (0.83 > 0.8, and only with an unmeasured component); keep the corrected-build scheme as the fallback of H2 | **continue to P2** for C64H130 (alkane chains); for (H2O)40 the bound passes only with an efficient kernel, so P2 must measure the kernel rate before anything else | no candidate of its own; fallback inside the P2 of H2 | **stop** | **stop** as a candidate of its own; note the single-threaded Cholesky (about 1.7 s at C64H130, exact) as a small item; local-fit setup only if H2 reaches P3 |

Combined ceilings (section 7): H2 + H4 0.27 (C64H130) and 0.42 ((H2O)40) flop ideal with the whole solve gone; 0.38 and
0.75 with kernels at half rate and the K4-compatible setup. H1 + H2 + H4: 0.63 and 0.68. H1 + H3 and H2 + H3 were not
evaluated further: H3 fails on cost before it is stacked.

**By the abort rule of the plan the project does not end at P1**: one candidate (H2) has a bound below 0.8 at
C64H130/def2-SVP. What the bound rests on, in order of weakness: the C64H130 flop fractions are extrapolated; no
block-sparse kernel in this tree has run at half the dense rate; K3 of a local SCF failed on the sugar complex and on
def2-TZVP with the one implementation that exists. For (H2O)40 the margin is thin (0.76 at half rate).

**Where the numbers contradict the plan** (vault note, state of Nov 20):

1. Starting point: the plan has 119 s RI against 109.6 s exact at C64H130 ("level"). Measured alternating in one session:
   120.1 s against 100.0 s, R = 1.20. The exact path was 9 % faster than the number carried over from an earlier session.
2. Test set: the trisaccharide is called "exactly in the RI/exact crossover region". Measured R = 0.43; aaa-bglc 0.51.
   The crossover is a property of chains and water, not of the size (section 1).
3. "A better kernel brings nothing, only fewer flops" and "the rank update is the bottleneck" hold at C64H130. On the
   water cluster and the sugar systems the X step is 53-58 % of a build and executes 1.3-1.9 flops per useful one.
4. H1 estimate "5 of 11 builds at 30 % of the cost save 24 %": no build at 30 % exists (the sparse tensor is slower than
   dense), and the corrected scheme needs three dense builds; H1 alone does not pass.
5. H2 entry "selections fixed from the start density": the guess is the wrong point (water, trisaccharide: dropped
   blocks up to 46 tau); a selection from iteration 1-2 shows no such error.
6. Earlier findings quoted in the plan, "X = B L stays dense" and "compact systems gain nothing" ((H2O)20): true for the
   factor-block rule of the prototype at 1e-6. With a selection on the X blocks themselves (H2O)40 keeps 51 % of the X
   flops and 28 % of the rank flops at 1e-6, 26 % and 9 % at 1e-5.
7. "Boys or Pipek-Mezey with overlap might have shorter AO tails": they do not (same reach within 1 A); the gain of
   Boys is 10-30 % of the rank flops.
8. H4 entry "the solve runs at the dgemm rate": yes, but the Cholesky factorisation runs on one core (64 GF/s), and the
   idea of exploiting the structure of L fails numerically.
9. K4 (5e-7 Eh/atom) does not constrain H2: thresholds that meet it by a factor 10-20 (1e-5) already break K3. K3 is
   the figure that decides.

## 9. Probes, raw data, not tested

**Probes (none in the repository).** Session scratchpad
`/tmp/claude-1000/-home-conrad-src-curcuma/77a9e55e-8cea-4709-a90b-ddfccc524d20/scratchpad/p1/`:

- `parta.py`, `q1.sh`, `q5.sh`, `tab_a.py`: timed runs of the baseline binary (`bin/curcuma_base`, md5 4963179e..., a copy of
  `curcuma_1efd393b`); results `parta.tsv`, `parta_x.tsv`, `prof.tsv`, `h1sparse.tsv`, `occ.tsv`, `occq.tsv`; logs `logs/`.
- `probe_patch.py` (with `edit1.py`, `edit2.py` already applied): the H1 instrument patch on an exported tree of 3d7a6e42
  (`qm_ri.cpp`, one line in `qm_scf.cpp`), environment `CURCUMA_P1_*`; binary `bin/curcuma_p1`; driver `h1runs.py`, `q3.sh`,
  `q3b.sh`; results `h1.tsv`, `h1b.tsv`, logs `logs/h1_*`. The patch is a measuring instrument (two RI setups, error
  prints); it is not a prototype of a method and was not committed to any branch.
- `ana.py` (numpy / PySCF 2.14, venv `/home/conrad/.venvs/qmref`): integrals, own RI-JK SCF, localisation by Jacobi
  sweeps (Boys, Pipek-Mezey with Mulliken or coefficient populations, pivoted Cholesky), X-block statistics, fixed
  selections, tracked corrected error, rank screening, pair-atomic fit, Cholesky statistics; outputs `ana/*.txt`;
  table scripts `sumana.py`, `tab_x.py`, `tab_h1.py`; cost model `model.py` with `model.json`.
- The instrument build directory was deleted at the end; the patched sources are kept as `qm_ri.probe.cpp` and
  `qm_scf.probe.cpp`, the patch script reproduces them from 3d7a6e42.

**Not tested / not done.**

- C64H130 was not analysed with the numpy probe (the unpacked tensor is 136 GB): its local flop fractions are
  extrapolated from C16H34 and C32H66. The urea-water cluster (197 atoms) was not analysed either.
- No local-orbital build was run inside an SCF apart from the existing INACTIVE option: K3 of a pure local SCF with
  overlap-based orbitals, a selection fixed after the first iterations and tau = 1e-6, and of the corrected scheme with
  a local loose operator, is inferred, not measured. The error-level equivalence with the sparse tensor (4.6) is an
  inference.
- K5 (gradient error, finite-difference gate) and K9 were not touched: nothing was implemented. K7 only for the dense
  build (section 2).
- The output mask of K (3.5) and dropping small elements of L (6.4) were not measured as operators.
- H5 (auxiliary density matrix) and H6 (COSX) were not part of this task.
- Why the B3LYP RI-JK SCF needs more iterations (aaa-bglc) or fails (urea-water cluster): seen in Part A, not analysed.
- The Part A extras (urea-water cluster, def2-TZVP, B3LYP) on a quiet machine and with n > 1.
- def2-TZVP: Part A only (n = 1, machine shared); the H1 probe on C16H34/def2-TZVP only; no local statistics with def2-TZVP, where the
  earlier occ-RI-K attempts failed to converge. Kohn-Sham: Part A only.
- All probe SCFs and all analysis runs: n = 1. Timings of probe runs under load are not reported. One machine.
- The numpy probe uses its own DIIS loop and PySCF's basis data: iteration numbers of the probe are not those of
  curcuma; energies agree to 3e-8 .. 3e-7 Eh.
- The Cholesky sub-solve probe (6.4) was not cross-checked by a second implementation.
