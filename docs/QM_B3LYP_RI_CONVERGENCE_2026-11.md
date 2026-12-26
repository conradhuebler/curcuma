# B3LYP with RI-JK: slow and failing SCF convergence, cause (Nov 23, 2026)

> 🤖 AI-generated analysis and measurements, ⚙️ machine-tested. Not ✅ TESTED. One machine (Intel Core Ultra 9 285K,
> 24 threads, MKL sequential build `-DUSE_BLAS=ON -DBLA_VENDOR=Intel10_64lp_seq -DUSE_MARCH_NATIVE=ON -DUSE_AVX2=ON`),
> one run per cell unless stated, base commit `450e7f68`. Human production test pending.

## 1. Observation

`-method b3lyp -basis def2-SVP -qm.ri jk` (dense RI-JK) needed 25 SCF iterations on `aaa-bglc.conf76` where the exact
path needs 14, and did not converge within 100 iterations on `urea-water-cluster197.unrelaxed` (first seen in
[QM_RI_LOCALK_2026-11.md](QM_RI_LOCALK_2026-11.md) section 3, not analysed there). The failing "urea cluster" of that
note is the 197-atom one; `urea3-water8.gfn2-relaxed` (48 atoms) converges, three iterations late.

## 2. Cause

The start density, not the density fit. `-qm.scf_guess_idempotent auto` (Nov 8 2026,
[QM_RI_SPEED_2026-11.md](QM_RI_SPEED_2026-11.md) item C) projects the superposed atomic start density onto its n_occ
most occupied natural orbitals whenever RI-JK builds the exchange, so that the first K build takes n_occ instead of
2-2.3 n_occ columns. `auto` is tied to RI-JK, which is why the defect looked like an RI-JK defect. On polar molecules
that projection gives an ionic closed-shell density, and the first Kohn-Sham Fock matrix of it has almost no
HOMO-LUMO gap.

Evidence:

- The switch alone moves the iteration counts, on every exchange path (section 3): exact and RI-J B3LYP with
  `-qm.scf_guess_idempotent true` show the RI-JK behaviour (aaa-bglc 27 and 26 iterations), RI-JK with `false` shows
  the exact behaviour (14). The traces agree line by line to 1e-3 Eh between exact and RI-JK for the same start.
- The projected density (PySCF 2.14, `init_guess atom`, the operation of `QMEngine::projectIdempotent`;
  `scripts/qm_guess_projection_probe.py`; PySCF's atomic guess is not bitwise curcuma's):

| system | natural occupations at the cut (kept / dropped) | Mulliken charges of the projected density (mean) | gap of F[P0], HF: atom guess -> projected | gap of F[P0], B3LYP: atom guess -> projected |
|---|---|---|---|---|
| urea3-water8 | 0.936 / 0.533 | C +1.40, H +0.30, N -0.52, O -0.87 | 0.400 -> 0.340 Eh | 0.299 -> **0.044** Eh |
| aaa-bglc.conf76 | 0.545 / 0.444 | C +0.31 (max +1.05), H -0.03, N -0.86, O -1.03 | 0.205 -> 0.128 Eh | 0.145 -> **0.013** Eh |

  The atomic guess has occupations 4/3 (O 2p), 1 (N 2p, H 1s) and 2/3 (C 2p); keeping the n_occ largest fills O and N
  and empties C. On aaa-bglc the cut falls inside a dense band of occupations (0.545 | 0.444), so the selection is
  close to arbitrary. With a gap of 0.01-0.04 Eh the first diagonalisation exchanges occupied and virtual orbitals:
  dP = 609 at iteration 2 and E +1270 Eh at iteration 3 on aaa-bglc (dP 9.6 and E +0.5 Eh without the projection).
  Hartree-Fock keeps a gap of 0.13-0.34 Eh from the same density.
- Energies with and without the projection agree in all 8 printed decimals wherever both converge (same fixed point).

## 3. Measured iteration counts

def2-SVP, default thresholds, grid sg1, iterations = Fock builds in the loop (`SCF iter` lines). "proj" = the start
density is projected (`auto` on RI-JK, `true` elsewhere), "plain" = not projected (`false` on RI-JK, default
elsewhere). Total energies in Eh.

| system | method | exchange path | plain | proj | E (plain) |
|---|---|---|---|---|---|
| urea3-water8 (48 atoms) | b3lyp | exact | 13 | 15 | -1285.78330599 |
| | b3lyp | `-qm.ri jk` | 12 | **15** (default) | -1285.78338307 |
| | b3lyp | `-qm.ri j` | 13 | - | -1285.78477664 |
| | pbe | `-qm.ri jk` (J only) | 14 | **20** (default) | -1285.01798027 |
| | hf | exact | 12 | - | -1279.32757278 |
| | hf | `-qm.ri jk` | 12 | 12 (default) | -1279.32644923 |
| aaa-bglc.conf76 (117 atoms) | b3lyp | exact | 14 | 27 | -2452.51511896 |
| | b3lyp | `-qm.ri jk` | 14 | **25** (default) | -2452.51558730 |
| | b3lyp | `-qm.ri j` | 14 | 26 | -2452.51777635 |
| | hf | exact | 14 | - | -2438.50646012 |
| | hf | `-qm.ri jk` | 14 | 14 (default) | -2438.50510563 |
| urea-water-cluster197 (197 atoms) | b3lyp | `-qm.ri jk` | 25 | **not converged in 100** (default) | -5353.59986726 |
| | hf | `-qm.ri jk` | 16 | **22** (default) | -5325.93375566 |
| C32H66 (98 atoms) | b3lyp | `-qm.ri jk` | 11 | 12 (default) | -1257.34664044 |

Wall times of the b3lyp RI-JK rows, plain / proj: urea3-water8 8.8 / 10.4 s, aaa-bglc 177 / 283 s, cluster197 1681 s /
6012 s (no result), C32H66 21.8 / 22.5 s (n = 2 each, 21.77-21.80 and 22.51-22.52); HF RI-JK: aaa-bglc 91.2 / 83.7 s,
cluster197 956 / 1161 s. The projection pays for HF on aaa-bglc and costs on the cluster.

The 197-atom cluster with the projection oscillates from the start (iterations 2-100: |g| 18-141, dP 21-951,
E_elec between -14546 and -27410 Eh; converged -27540.43); without it E still rises by 306 Eh at
iteration 4 before DIIS recovers (unrelaxed, constructed geometry).

## 4. Hypotheses

| # | hypothesis | result | evidence |
|---|---|---|---|
| 1 | RI-JK fit error in K against an unfitted XC part destabilises DIIS or the test | refuted | RI-JK from the unprojected start follows the exact trace (urea3-water8: E_elec differs by 2.5e-5..8.6e-5 Eh per iteration, 7.7e-5 = the fit error at the end, the same \|g\| and dP to three digits, 12 vs 13 iterations); exact and RI-J exchange with the projection are as slow as RI-JK |
| 2 | start guess differs between the paths | **confirmed** | sections 2 and 3: `-qm.scf_guess_idempotent` alone reproduces and removes the effect on every path |
| 2b | DIIS, grid noise or the convergence test differ for KS | not the cause | the same loop, test and DIIS on all paths; convergence at the same thresholds once the start is the same |
| 3 | the hybrid factor 0.2 is applied wrongly on the RI-JK path | refuted | `buildJK` returns the full fitted K on every path, `composeFock` and the energy scale it (`qm_scf.cpp`); ctest `qm_b3lyp_energy_benzene_vwn5_rijk_sg1` and `..._H2O_vwn_rpa_rijk_sg1` compare E and -(a_x/4) Tr(PK) with PySCF `density_fit` at 1e-8 Eh (pass, section 6); E(RI-JK) - E(exact) is 1.6e-6 (urea3-water8) and 4.0e-6 Eh per atom (aaa-bglc), a fit error |
| 4 | the solution is a saddle point (RKS -> RKS or RKS -> UKS instability) | refuted for urea3-water8 | `-qm.scf_stability check`: lowest eigenvalue of (A + B) 0.2570 (singlet) and 0.1992 Eh (triplet) with RI-JK, 0.2570 / 0.1992 exact: stable. Level shift 0.3 Eh and ADIIS do not repair the projected start: urea3-water8 16 and 15, aaa-bglc 21 and 21 iterations (plain 12 and 14) |

## 5. Options

1. `auto` excludes Kohn-Sham (implemented on `feature/qm-b3lyp-ri` as a separate commit, section 6; optional to
   merge). Restores the plain column for b3lyp and for pure functionals with `-qm.ri jk` (those never build K, the
   projection has no benefit there). HF keeps the projection.
2. HF on the 197-atom cluster also loses (22 vs 16 iterations, +21 % wall) while aaa-bglc gains 8 % wall: whether
   `auto` should stay on for HF, or be tied to a test of the occupation gap at the cut (0.94 | 0.53 and 0.55 | 0.44
   here; alkanes not measured), is an operator decision and is not changed.
3. Workaround without a code change: `-qm.scf_guess_idempotent false`.

## 6. Fix on the branch (optional)

`QMEngine::wantIdempotentGuess`: `auto` = RI-JK exchange and not Kohn-Sham. No numerical kernel changes; only which
start density a Kohn-Sham RI-JK run takes.

| system, `-method b3lyp -qm.ri jk` (default switches) | iterations before | after | E after - E before |
|---|---|---|---|
| urea3-water8 | 15 | 12 | 0 in 8 decimals |
| aaa-bglc.conf76 | 25 | 14 | 0 in 8 decimals |
| urea-water-cluster197 | not converged (100) | 25 (= the `false` run of the base binary, not re-run) | - |
| C32H66 | 12 | 11 | 0 in 8 decimals |
| urea3-water8, `-method pbe -qm.ri jk` | 20 | 14 | 0 in 8 decimals |

- New default = old `-qm.scf_guess_idempotent false`: the md5 of all `SCF iter` lines plus the energy line is equal
  (urea3-water8, aaa-bglc); new `true` = old default (urea3-water8).
- Unrelated paths: HF RI-JK md5-equal before and after (urea3-water8, aaa-bglc). The exact b3lyp path is not bitwise
  reproducible from run to run at 24 threads (two runs of the base binary differ in 6 of 13 lines in the last printed
  digit of dE), so no md5 statement for it; it does not read the changed function result (`riActive()` is false).
- Finite-difference check of the assembled surface with the new default (methanol, `-method b3lyp -qm.ri jk`,
  `-sp -gradient -dump_gradient` against central differences of the dumped energies, SCF thresholds 1e-9 / 1e-12 /
  1e-9, four coordinates): analytic - FD = 2.4e-5, 5.9e-6, 9.4e-7 Eh/Angstrom at h = 0.005, 0.0025, 0.001 Angstrom
  (largest of the four, ratio h^2: truncation); Richardson value from the two smaller steps <= 1e-9 Eh/Angstrom.
  The change does not touch the gradient code; this only shows the default path still ends on the same surface.
- Reference check against PySCF: section 7.

## 7. ctest

With the fix, MKL build, `ctest -L "qm_b3lyp|qm_ri|qm_pbe|qm_lda|qm_dft_grad|qm_dh|qm_cosx" -j4`: 100 % of 463
passed, of which 454 ran and 9 were skipped (the `-gpu cuda` tests: CPU-only build). In that set
`qm_b3lyp_energy_benzene_vwn5_rijk_sg1` and `qm_b3lyp_energy_H2O_vwn_rpa_rijk_sg1` compare the b3lyp RI-JK energy
with PySCF `density_fit` at 1e-8 Eh, and `qm_ri_localk_b3lyp_peo8` / `qm_ri_localk_polish_b3lyp_peo8` run b3lyp with
`-qm.ri jk` on PEO8. `method_catalog_consistency`: passed. The full `ctest` was not run, and no test asserts the
iteration counts of section 3.

## 8. Not tested

- Exact b3lyp and `-qm.ri j` on the 197-atom cluster; the cluster with level shift, ADIIS or damping.
- Other functionals than b3lyp and one pbe run; meta-GGAs, double hybrids; other bases than def2-SVP; other grids than
  sg1; `-qm.scf_guess sad`.
- Charged systems, small-gap systems, elements beyond H, C, N, O.
- Mulliken charges and gaps of the projected density from curcuma's own guess (PySCF's atomic guess was used).
- Stability analysis on aaa-bglc and the cluster (urea3-water8 only; 342 s there).
- Whether the projection should stay the default for HF (three systems here: +0, +0, +6 iterations).
- `-gpu cuda` (CPU-only build); open shell (the UHF/UKS loop never projects).
- n = 1 for every wall time except C32H66 (n = 2); the machine was otherwise idle.
