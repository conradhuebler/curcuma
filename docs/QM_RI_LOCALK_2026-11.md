# RI-JK beyond N^4, phase P3: local RI-K with a fixed selection as an opt-in switch (Nov 21, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -L qm_ri_localk`, section 7). Nothing here is
> ✅ TESTED. One machine (Intel Core Ultra 9 285K, 8P+16E, AVX2, 24 threads, MKL 2026.0 sequential, 256 GB), `-threads 24`
> in every timed run; the load noted per run is the 1-minute average at its start, which in the interleaved campaigns is
> the tail of the run before (no process of another session above 50 % CPU at the start of any round). Human production
> testing is pending.

Phase P3 of the research project "RI-JK beyond N^4" (plan: vault note `Projekte/curcuma RI-JK jenseits N^4`; P1:
[QM_RI_P1_ANALYSIS_2026-11.md](QM_RI_P1_ANALYSIS_2026-11.md), P2: [QM_RI_P2_PROTOTYPE_2026-11.md](QM_RI_P2_PROTOTYPE_2026-11.md)).
P2 showed in a numpy probe that K built from the blocks of X = B L above a threshold, with the set of blocks fixed
after the first builds, converges like the dense RI-JK. P3 puts that into `QMEngine` as an opt-in switch and measures
it. Default behaviour is unchanged (section 7).

Setup: branch `feature/qm-ri-p3` on `67a3459f` (`feature/qm-ri-p2`). CPU-only Release build,
`-DUSE_BLAS=ON -DBLA_VENDOR=Intel10_64lp_seq -DUSE_MARCH_NATIVE=ON -DUSE_AVX2=ON`, `MKLROOT` set. HF/def2-SVP unless
stated, default thresholds, `-verbosity 2`, `-no_bmt`. Geometries: `alkaneN`, `waterN` from
`scripts/qm_timing/geometries.py`; `aaa-bglc.conf76`, `peo8-chain.h-capped`, `urea3-water8.gfn2-relaxed`,
`methyl-a-d-glucopyranoside` from `test_cases/structures`. The timed binary differs from the committed code in an
unused parameter that was removed, the gradient refusal of section 5, help texts and comments. Raw logs: session
scratchpad `.../scratchpad/p3/logs` (not durable).

## 0. Result in short

- **Switch**: `-qm.ri_k_local true` (default `false`), with `-qm.ri_k_tau` (1e-6) and `-qm.ri_k_select_iter` (2).
  Closed-shell `hf` and hybrid Kohn-Sham with `-qm.ri jk` on the CPU.
- **Accuracy and convergence (K3, K4): met on the four systems of the gate.** tau = 1e-6: |E - E(dense RI-JK)| <=
  1.0e-10 Eh per atom, tau = 1e-5: <= 2.6e-8 Eh per atom (limit 5e-7); the iteration count is that of the dense run in
  every case (+0) on (H2O)40, aaa-bglc.conf76, C16H34/def2-TZVP and C32H66 (section 3).
- **Kernel**: block-selected X step and rank update on the column-compact tensor as it is stored (one triangle, no second
  copy of the tensor: K6 met, section 6); against a plain reference with the same blocks set to zero max|dK| <= 2.5e-14
  (section 2).
- **Time (K1): met for the alkane chain, not met for the water cluster at tau = 1e-6.** Whole `-sp` runs, interleaved
  with the dense RI-JK and the exact integral-direct run of the same binary (section 4):

  | system (HF/def2-SVP) | exact s | dense RI-JK s (R) | tau 1e-6 s (R) | tau 1e-5 s (R) |
  |---|---|---|---|---|
  | C64H130 (n 1546) | 99.7 | 120.1 (1.20) | 64.7 (**0.65**) | 58.2 (0.58) |
  | (H2O)40 (n 960) | 40.1 | 46.4 (1.16) | 40.8 (**1.02**) | 32.6 (0.81) |

  medians of n = 3, R = wall / wall(exact).

- **The kernel gate of P3a failed for (H2O)40 at tau = 1e-6**: a local build takes 2.2-2.4 s against 2.8-2.9 s dense; R <=
  0.8 would need 1.5 s. The selection keeps 67 % of the blocks there (P2 probe: 48 % with single atoms and Mulliken
  Pipek-Mezey), and the block-sparse kernels run at 55-65 % of the dense rates. On a compact host-guest complex
  (aaa-bglc.conf76) the local build at 1e-6 is slower than the dense one; the engine detects that from the flop counts
  and runs the dense kernel (section 1, "not worth it" rule).
- **Gradient (K5)**: no gradient of the truncated functional exists; `-gradient` returns the gradient of the dense RI
  energy at the local-K density (a documented inconsistency, with a warning). Finite-difference gate on the assembled
  surface (section 5): met at tau = 1e-6 (largest deviation 5.6e-8 Eh/Angstrom over 14 coordinates of three systems,
  limit 1e-6), **not met at tau = 1e-5**
  (1.5e-6 Eh/Angstrom at one coordinate of a 48-atom cluster: the energy surface has steps, each geometry makes its
  own selection); the gradient is refused above tau = 1e-6.
- Contradictions with P2 and the plan: section 8. Not tested: section 9.
- **Later the same day (section 10, lever 1)**: `-qm.ri_k_loc boys` brings (H2O)40 to R = 0.92 and C64H130 to 0.60 at tau
  1e-6; K1 on (H2O)40 is still not met. Defaults unchanged.
- **Nov 22, 2026 (section 11, lever 3)**: the gradient statement above is revised. Against the dense RI-JK gradient the
  P3 gradient is within 1.0e-7 Eh/Angstrom at tau 1e-6 but up to 7.3e-6 off at tau 1e-5; the finite-difference failure
  at 1e-5 is traced to the per-geometry selection; `-qm.ri_k_polish true` ends the SCF on dense builds and returns the
  dense RI-JK energy and gradient at any tau, at the cost of 3-6 dense iterations per gradient SCF.
- **Nov 22, 2026, later (section 12)**: the default of `-qm.ri_k_loc` is `boys` (was `pm`); `-qm.ri_k_local` and
  `-qm.ri_k_polish` stay `false`. Sections 1-11 describe the code of their day: where they say "default `pm`" or run
  `-qm.ri_k_local true` without `-qm.ri_k_loc`, the orbitals were coefficient Pipek-Mezey.
- **Nov 22, 2026, kernel work (section 12.2 onwards)**: exact changes of the local kernel (tile order of the stored
  columns, one gather of L per block, J summed in the batches, in-place pair kernel): local build 1941 -> 1597 ms on
  (H2O)40 and 1627 -> 1468 ms on C64H130; whole runs R = 0.798 on (H2O)40 (at the K1 limit, not clearly below it) and
  0.552 on C64H130; same energies. The layout description of section 1 and the breakdown of 10.7 are superseded by
  12.3-12.5; three statements of 10.1/10.7 about what limits the kernel were wrong (12.9).
- **Nov 23, 2026 (section 13)**: the dense builds of a run with the switch (two per run) take the X step of the local
  kernel with every orbital kept (`localKDense`, exact): 3100 -> 2537 ms per dense build on (H2O)40, 8321 -> 8140 ms on
  C64H130; whole runs R = 0.766 on (H2O)40 (30.5 s against 39.8 s exact) and 0.547 on C64H130; same energies, default
  path bitwise unchanged. The "not worth it" rule was not adapted to the faster dense build (13.5).

## 1. What was built

Notation as in P1/P2: B^Q_mk the fitted tensor, P = L L^T, X^Q = B^Q L, K = sum_Q X^Q X^Q^T. Code: `qm_ri.cpp` section 4g
(`RIJK::LocalK`, `setupLocalK`, `buildLocalK`, `localKSelect`, `localKKernel`), glue in `QMEngine::riLocalKValidate` /
`riLocalKBeginIteration` and one call in `runSCF`.

    builds before -qm.ri_k_select_iter   dense kernel, canonical orbitals (the existing build)
    build of that iteration              dense kernel in local orbitals W of its input density (the same K to rounding);
                                         records w(G, M, i) = max |X^Q_mi| (Q in aux group G, m in AO block M) and
                                         fixes S = { w > tau }
    later builds                         L = V U, U = M (M^T M)^-1/2, M = V^T S_ao W (V = sqrt(2) C_occ of the build):
                                         the Loewdin projection of the frozen W on the occupied space, L L^T = P exactly;
                                         K~ = sum over the blocks in S of X X^T; J dense

- **Blocks.** An atom group = a heavy atom with the hydrogens within 2.6 Bohr (atoms whose fitting set has less than
  60 % of the largest one count as light; a light atom without a heavy neighbour is its own group). Aux group G = the
  fit rows of a group, AO block M = its orbital functions. The P2 probe used single atoms for the AO side; groups keep
  more blocks (section 8) and give the BLAS calls 24 instead of 5-14 rows.
- **Local orbitals.** Pivoted Cholesky factor of P, then Pipek-Mezey rotations with coefficient populations (the routine
  of the INACTIVE occ-RI-K, no overlap matrix needed), sorted by their centroid in the reordered basis. Mulliken
  populations and Boys, which the P2 probe found to keep fewer blocks, are not implemented.
- **Kernel order.** The compact tensor of a run with the switch is stored in an orbital order that keeps the functions
  of an atom group together, sorted by reach inside the group (reverse Cuthill-McKee on the graph of the groups instead
  of the shells). The dense builds of such a run execute more zeros inside the band and are slower than in a default
  run ((H2O)40: 3.1-3.3 s against 2.8-2.9 s per build).
- **X step.** The stored columns are sparse inside a pair of AO blocks (on (H2O)40 every pair of molecules has a stored
  column and 42 % of the columns are stored). The rows of a block are cut into sub-blocks with similar column sets
  (dynamic programming on the staged elements). Per batch of 4 fit rows of one aux group and per sub-block: the rows of
  L for the staged columns and the kept orbitals are gathered once, the FULL rows of B are staged from the single stored
  triangle (lower half from the stored runs, upper half in short pieces through index tables), one GEMM.
  1.09-1.20 staged elements per stored one.
- **Rank update.** Per chunk of fit rows (kept X about 3 MB) and pair of AO blocks (I, J): K[I, J] += Z_I Z_J^T on the
  orbitals kept for both, written straight into one of the 64 fixed K slots of the dense kernel (fixed summation order).
  The common orbitals of a pair are rarely one run in both lists ((H2O)40: 14 runs per pair on average), so the columns
  are gathered into a buffer first; that copy is why the rank update runs at 470-560 GF/s instead of 830.
- **"Not worth it" rule.** After the selection the flops of a local build are known. When (X flops / 0.55 + rank flops
  / 0.63) is not below 90 % of the flops the dense kernel executes, every later build is dense: the result is then the
  dense RI-JK (no approximation), and the RI line at verbosity 2 says so. The two factors are the measured rate ratios
  of section 2. `CURCUMA_QM_RI_LOCALK_FORCE=1` disables the rule (the ctest cases use it: their molecules are small).
- **Other builds.** A J/K build that does not come with the orbital factor of its density (density differences,
  response densities, a damped density) is dense, as before. A second SCF on the same geometry keeps the selection.
- **Refused with an error**: open shell (`runSCFUHF`), `mp2`/`ri-mp2`/`lmp2`/`ccsd` and the double hybrids (their
  correlation part and gradients assume the orbitals of the dense exchange; decision, not a measured failure),
  `-qm.ri j` or `off`, `-qm.ri_colcompact false`, and every RI setup that does not hold the column-compact FP64 tensor
  (eigen metric, batched storage, mixed precision, local fit, sparse/occ/qcomp options, classic kernel), and the
  gradient above tau = 1e-6 (section 5). A pure functional runs and warns that the option has no effect; `-qm.ri_k_tau`
  or `-qm.ri_k_select_iter` without the switch warn too. `-gpu`: CPU RI builds, counted fallback `qm_ri` (not run on
  a GPU build).
- The INACTIVE occ-RI-K (`-qm.ri_occ_threshold`, section 4d) is unchanged; it differs in three points that P2 identified:
  its selection moves until max|dP| < 1e-2, it also drops factor blocks, and it works on the tile tensor.

## 2. P3a: kernel correctness and rate

**Correctness.** `CURCUMA_QM_RI_LOCALK_CHECK=1` compares, once per selection, the K~ of the first local build with a
plain reference on the same factor (dense X of every fit row by the dense kernel's staging routine, unselected blocks
set to zero, `X X^T` summed) and with the unmasked dense K:

| system | tau | blocks kept % | max\|K~ - K_ref\| | max\|K~ - K_dense\| | max\|g - g_dense\| |
|---|---|---|---|---|---|
| C8H18 / def2-SVP | 0 | 100.0 | 6.2e-15 | 6.2e-15 | 8.9e-15 |
| C8H18 / def2-SVP | 1e-4 | 86.5 | 8.9e-15 | 1.2e-04 | 8.9e-15 |
| C32H66 / def2-SVP | 1e-6 | 56.7 | 1.5e-14 | 3.5e-06 | 3.6e-14 |
| C16H34 / def2-TZVP | 1e-5 | 82.0 | 8.9e-15 | 1.0e-05 | 3.0e-14 |
| (H2O)40 / def2-SVP | 0 | 100.0 | 2.5e-14 | 2.5e-14 | 1.1e-13 |
| (H2O)40 / def2-SVP | 1e-6 | 67.1 | 2.0e-14 | 1.8e-06 | 1.1e-13 |
| C64H130 / def2-SVP | 1e-6 | 27.6 | 2.0e-14 | 3.3e-06 | 8.2e-14 |

(final binary, 24 threads, `CURCUMA_QM_RI_LOCALK_FORCE=1`; g = the Coulomb fit coefficients, here from the stored
columns and the density instead of from X.)

max|K| is 7.2-9.8 in these runs. tau = 0 keeps every block that is not exactly zero: the kernel then reproduces the
dense K to 1e-14. The same check runs in ctest on benzene and PEO8 (`qm_ri_localk_keepall_*`, `qm_ri_localk_select_peo8`,
limit 1e-12).

**Rate** (`CURCUMA_QM_RI_PROFILE=1`, the last build of a run, thread seconds summed over 24 threads, n = 1 per row, final
binary; the dense rows are the selection builds of the same runs, in the group order):

| system | build | wall s | X: staging | X: gather L | X: GEMM | X: copy | rank update | g | X flops (GEMM GF/s, all GF/s) | rank flops (GF/s) |
|---|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 | dense (group order) | 3.11 | 1.9 | - | 43.6 | - | 23.5 | 0.3 | 1.59e12 executed, 7.07e11 useful (875) | 8.34e11 (852) |
| (H2O)40 | local, tau 1e-6 | 2.18 | 6.7 | 6.0 | 15.0 | 1.2 | 17.6 | 1.6 | 5.82e11 (932, 483) | 4.06e11 (552) |
| (H2O)40 | local, tau 1e-5 | 1.48 | 7.5 | 3.3 | 9.0 | 0.8 | 8.6 | 1.9 | 3.56e11 (946, 415) | 1.68e11 (468) |
| C64H130 | dense (group order) | 8.50 | 2.9 | - | 56.3 | - | 129.5 | 3.6 | 1.96e12 executed, 1.41e12 useful (838) | 4.39e12 (814) |
| C64H130 | local, tau 1e-6 | 2.11 | 6.7 | 2.5 | 10.2 | 1.3 | 19.6 | 3.4 | 4.31e11 (1013, 499) | 4.02e11 (492) |

Each build also spends 0.15 s ((H2O)40) or 0.23 s (C64H130) of wall time in the slot sum, the J pass and the output,
as the dense build does.

Reading: the GEMMs of the X step run at the dense rate (930-1010 GF/s); staging both triangles and gathering L cost as
much again, so the X step as a whole reaches 415-500 GF/s. The rank update reaches 470-550 GF/s. P2 assumed 490-600
and 360-540 GF/s from its harness; the rates are met, the flop counts are not (section 8).

**Gate P3a** (build time consistent with R <= 0.8 at both systems, tau = 1e-6): **C64H130 met** (local build
2.13 s against 8.33 s dense; the P2 model allowed 3.9 s), **(H2O)40 not met** (2.2-2.4 s against 2.8-2.9 s;
allowed 1.5 s). At tau = 1e-5 the (H2O)40 build takes 1.5-1.6 s.

## 3. P3b: energies and iterations in curcuma

HF, `-qm.ri jk`, default convergence (`scf_convergence auto`, verified stop), 24 threads, n = 1 per row; E = the final
`E_elec`; "dense" = the same binary without the switch. These rows were run before the "not worth it" rule existed,
so every row is a run of the local kernel (with the rule, aaa-bglc and C16H34/def2-TZVP at 1e-6 run dense builds).

| system | atoms | variant | iterations (dense) | E - E(dense) Eh | per atom | blocks kept % | X flops % | rank flops % |
|---|---|---|---|---|---|---|---|---|
| C32H66 / def2-SVP | 98 | tau 1e-6 | 10 (10) | +1.40e-09 | 1.4e-11 | 56.7 | 45.9 | 35.1 |
| | | tau 1e-5 | 10 (10) | -1.90e-06 | 1.9e-08 | 39.0 | 31.7 | 17.9 |
| | | tau 1e-6, selection at iteration 1 | 10 (10) | +2.90e-09 | 3.0e-11 | 76.9 | 61.7 | 62.5 |
| C16H34 / def2-TZVP | 50 | tau 1e-6 | 10 (10) | +1.0e-10 | 2.0e-12 | 94.5 | 73.8 | 90.2 |
| | | tau 1e-5 | 10 (10) | +3.58e-08 | 7.2e-10 | 82.0 | 64.2 | 70.5 |
| | | tau 1e-6, selection at iteration 1 | 10 (10) | 0.0e+00 | < 2e-12 | 100.0 | 77.6 | 100.0 |
| (H2O)40 / def2-SVP | 120 | tau 1e-6 | 11 (11) | -1.19e-08 | 9.9e-11 | 67.1 | 36.7 | 48.7 |
| | | tau 1e-5 | 11 (11) | +8.23e-07 | 6.9e-09 | 40.5 | 22.4 | 20.2 |
| | | tau 1e-6, selection at iteration 1 | 11 (11) | -8.14e-08 | 6.8e-10 | 63.8 | 35.0 | 44.4 |
| aaa-bglc.conf76 / def2-SVP | 117 | tau 1e-6 | 14 (14) | +1.06e-08 | 9.1e-11 | 83.2 | 55.3 | 70.0 |
| | | tau 1e-5 | 14 (14) | +3.08e-06 | 2.6e-08 | 57.9 | 38.4 | 36.4 |
| | | tau 1e-6, selection at iteration 1 | 14 (14) | -7.50e-09 | 6.4e-11 | 90.4 | 59.8 | 82.3 |

"X flops" and "rank flops" are relative to what the dense kernel of the same run executes (X on its band, rank update
n (n + 1) r per fit row). E_elec is printed with 10 decimals: differences below 1e-10 Eh are not resolved. C64H130 is
in section 4 (10 = 10 iterations, 1.6e-10 and 2.0e-8 Eh per atom).

- K3: +0 iterations in all 12 rows. K4: largest |dE| per atom 1.0e-10 Eh (tau 1e-6, selection at iteration 2),
  6.8e-10 (selection at iteration 1), 2.6e-8 (tau 1e-5); the limit is 5e-7.
- The selection from the start density (`-qm.ri_k_select_iter 1`) saves one dense build and keeps more blocks on three
  of the four systems (the start density is less local); on (H2O)40 it keeps fewer and has the larger error.
- Smallest eigenvalue of the tracking overlap (1 = the occupied space of the selection build): 0.94-0.99.

**Hybrid functional** (b3lyp, `-qm.ri jk`, 24 threads, n = 1): 

| system | variant | iterations (dense) | E - E(dense) Eh | per atom | blocks kept % | local builds |
|---|---|---|---|---|---|---|
| C32H66 / def2-SVP | tau 1e-6 | 12 (12) | +4.1e-09 | 4.2e-11 | 56.4 | 11 |
| | tau 1e-5 | 12 (12) | -3.60e-07 | 3.7e-09 | 39.8 | 11 |
| (H2O)40 / def2-SVP | tau 1e-6 | 12 (12) | +1.6e-09 | 1.3e-11 | 73.0 | 11 |
| | tau 1e-5 | 12 (12) | +4.39e-07 | 3.7e-09 | 46.3 | 11 |
| aaa-bglc.conf76 / def2-SVP | tau 1e-6 and 1e-5 | 25 (25) | 0 (dense builds) | - | 86.3, 62.6 | **0** |

The aaa-bglc rows are the baseline defect of P1 (dense RI-JK b3lyp: the energy jumps by +1270 Eh at iteration 3 and
the run needs 25 iterations; not analysed there or here). With the switch the selection is taken at iteration 2 from
that density; in every later build the occupied space has left the reference orbitals (smallest eigenvalue of the
tracking overlap 5e-6 of the largest, limit 1e-4), the safeguard refuses the local build and the dense kernel runs: 24
refused builds, the dense energy, 297-298 s instead of 286 s. The switch neither repairs nor worsens that case; it
cannot be used there. Wall times of the other rows (n = 1): C32H66 23.5 s dense, 21.1 and 20.1 s; (H2O)40 85.6 s
dense, 82.1 and 74.0 s (the exchange-correlation part dominates).

**def2-TZVP**: C16H34 above (10 = 10 iterations, +1.0e-10 Eh at 1e-6, +3.6e-8 Eh at 1e-5). On methyl glucopyranoside/
def2-TZVP with `-qm.scf_threshold 1e-10` the dense RI-JK itself does not converge cleanly: |g| stays at 4e-11 and dP at
1.3e-10 from iteration 22 on and the run stops after 36-40 iterations when dP happens to fall below 1e-10; with the
switch the same floor is reached at the same iteration and the run stops after 44-45. That is a property of the
baseline at that threshold, not of the switch; the ctest case uses 1e-8.

## 4. P3b: wall time against the dense RI-JK and the exact path

Whole `curcuma -sp` calls, HF/def2-SVP, `-threads 24`, same binary, rounds of exact / dense RI-JK / tau 1e-6 / tau 1e-5
in this order; R = wall / wall(exact), medians.

| system | variant | wall s (three rounds) | load at start | median s | R | iterations | builds: average ms (three rounds) | local build ms | selection build ms |
|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 | exact (integral-direct) | 40.1, 42.2, 40.1 | 5.2, 23.2, 24.3 | 40.1 | 1.00 | 12 | - | - | - |
| (H2O)40 | dense RI-JK | 46.4, 46.7, 44.1 | 14.8, 24.1, 23.3 | 46.4 | **1.16** | 11 | 2911, 2921, 2766 | - | - |
| (H2O)40 | tau 1e-6 | 41.6, 40.8, 39.2 | 18.8, 24.7, 23.0 | 40.8 | **1.02** | 11 | 2524, 2447, 2362 | 2363, 2270, 2206 | 3317, 3304, 3117 |
| (H2O)40 | tau 1e-5 | 34.1, 32.6, 32.0 | 22.1, 24.2, 23.8 | 32.6 | **0.81** | 11 | 1887, 1796, 1761 | 1608, 1525, 1488 | 3270, 3127, 3114 |
| C64H130 | exact (integral-direct) | 99.9, 99.6, 99.7 | 24.4, 17.2, 20.2 | 99.7 | 1.00 | 10 | - | - | - |
| C64H130 | dense RI-JK | 120.1, 120.2, 120.1 | 20.3, 22.4, 21.1 | 120.1 | **1.20** | 10 | 8320, 8335, 8327 | - | - |
| C64H130 | tau 1e-6 | 64.7, 64.6, 64.7 | 22.6, 23.2, 22.3 | 64.7 | **0.65** | 10 | 3279, 3281, 3289 | 2125, 2127, 2136 | 8482, 8491, 8497 |
| C64H130 | tau 1e-5 | 58.4, 58.2, 58.2 | 19.7, 20.3, 20.4 | 58.2 | **0.58** | 10 | 2698, 2694, 2693 | 1410, 1405, 1408 | 8519, 8499, 8497 |

"load at start" is the 1-minute load average when the run starts: the tail of the 24-thread run before it, not another
session (the first run of the (H2O)40 campaign started at 5.2). Energies of these runs: (H2O)40 E - E(dense) -1.19e-8 Eh
(tau 1e-6), +8.23e-7 Eh (1e-5); C64H130 +3.06e-8 Eh = 1.6e-10 per atom (1e-6), -3.91e-6 Eh = 2.0e-8 per atom (1e-5); the
three rounds give the same digits. The dense RI-JK and exact numbers reproduce P1 Part A (120.1 and 100.0 s; 44.5 and
40.0 s).

- (H2O)40: R = 1.16 dense, 1.02 at tau 1e-6, 0.81 at tau 1e-5. The run with the switch has two dense builds in the
  slower group order (3.1-3.3 s each) and ten local builds.
- C64H130: R = 1.20 dense, 0.65 at tau 1e-6, 0.58 at 1e-5. Of the 64.7 s (round 1, from its log): RI setup 18.2
  s, the two dense builds 16.8 s (8.3 and 8.5 s), nine local builds 19.2 s (2.13 s each against 8.33 s dense), eigensolves
  5.3 s, remainder (start-up, one-electron integrals, guess, DIIS) about 5 s. The setup is now as large as all local
  builds together.
- Build time against chain length (K2, two points, n = 1 for C32H66): local build 502 ms at C32H66 and 2130 ms at
  C64H130, exponent 2.1; dense build 671 and 8330 ms, exponent 3.6.
- Peak RSS: (H2O)40 8.4 GB dense, 8.6 GB (tau 1e-6), 8.5 GB (1e-5); C64H130 13.7, 13.8, 13.7 GB (`wait4`
  maximum of the whole run).

## 5. P3c: gradient and the finite-difference gate (K5)

**What gradient is computed.** No new gradient code was written. With the switch on, `-gradient` runs the existing RI
gradient (`qm_ri.cpp` section 6): the derivative of the DENSE RI energy functional, evaluated with the density and the
orbital energies of the SCF that used the truncated exchange K~. It is therefore not the exact derivative of the
reported energy, for two reasons: (1) the reported energy contains K~, the gradient formula the full K, and the
density is stationary for the K~ functional, not for the dense one; (2) every geometry makes its own selection, so the
reported energy as a function of the geometry has small steps where a block enters or leaves the selection. This
inconsistency is a known defect of the switch, not hidden: the engine prints a warning with every such gradient.

**Finite-difference gate** (root CLAUDE.md): `-dump_gradient` against the four-point central difference of the energies
of displaced runs (their dump files, SCF at the tight gradient threshold; each displaced run makes its own selection,
as a user's run would), h = 1e-3 Angstrom, HF/def2-SVP, `CURCUMA_QM_RI_LOCALK_FORCE=1`. "Analytic vs tau 0" compares the
analytic gradient with that of the run that keeps every block (the dense RI-JK through the same kernel).

| system | atoms | tau | blocks kept % | coordinates | max \|analytic - FD\| Eh/Angstrom | max \|analytic - analytic(tau 0)\| | K5 limit 1e-6 |
|---|---|---|---|---|---|---|---|
| PEO8 chain | 58 | 0 | 100.0 | 3 | 4.3e-09 | - | control |
| PEO8 chain | 58 | 1e-6 | 95.1 | 6 | 5.6e-08 | 1.6e-08 | met |
| PEO8 chain | 58 | 1e-5 | 82.5 | 3 | 3.1e-07 | 6.5e-08 | met |
| urea3-water8 cluster | 48 | 0 | 100.0 | 3 | 7.2e-09 | - | control |
| urea3-water8 cluster | 48 | 1e-6 | 94.7 | 6 | 1.4e-08 | 2e-09 | met |
| urea3-water8 cluster | 48 | 1e-5 | 79.3 | 3 | **1.5e-06** | 5.2e-08 | **not met** |
| C32H66 | 98 | 1e-6 | 56.7 | 2 | 1.0e-08 | - | met |
| C32H66 | 98 | 1e-5 | 39.0 | 2 | 5.1e-07 | 2.5e-08 (against tau 1e-6) | met |

(24 threads, n = 1 per row; the three coordinates of a 3-coordinate row are among the six of the 6-coordinate rows;
"analytic - analytic(tau 0)" on those three.)

Reading:

- tau = 0 (control): 4e-9 to 7e-9 Eh/Angstrom, the accuracy of the difference quotient itself.
- **tau = 1e-6: the gate is met on the systems run** (largest deviation 5.6e-8 Eh/Angstrom, K5 limit 1e-6). The systems
  small enough for many displaced runs keep 95 % of the blocks there; C32H66, which keeps 57 %, gave 1.0e-8 on two
  coordinates.
- **tau = 1e-5: the gate is NOT met.** On the urea-water cluster one of three coordinates deviates by 1.5e-6 Eh/Angstrom
  (C32H66: 5.1e-7 on one of two, PEO8 3.1e-7). The analytic value there differs from the tau = 0 gradient by 5.2e-8
  only; it is the difference quotient that is off: the energies of the four displaced runs do not lie on one smooth
  surface (a step of about 2e-9 Eh would do; not traced to a particular block). The gradient at tau = 1e-5 is closer to
  the dense RI gradient than to the slope of the surface it is reported with.
- Decision (extended on Nov 22, 2026, section 11.6: with `-qm.ri_k_polish true` the gradient is the dense one at any
  tau; the numbers of this section are three-coordinate maxima, the full comparison is in 11.2): **with -qm.ri_k_tau
  above 1e-6 the gradient is refused with an error** when local builds were used (it
  failed the gate); at tau <= 1e-6 it is returned with the warning. When the "not worth it" rule sent every build to
  the dense kernel, the energy is the dense RI energy and the gradient is the ordinary RI gradient (no warning).
- Not done: a gradient of the K~ functional itself (it needs the derivative of the tracked factor and of the masked
  products), a selection kept fixed along a displacement, optimisations or MD with the switch.

## 6. Memory (K6)

The compact tensor is used as stored; nothing is copied or doubled. Added memory: the overlap matrix (n^2), S W (n r),
the selection tables (25 MB at (H2O)40, 26 MB at C64H130, 82 MB at aaa-bglc), per thread a staging buffer (1 MB), the
kept X of one batch of 4 fit rows (4-8 MB) and gather buffers; during the selection build one table of
groups x blocks x orbitals floats per thread. Measured peak RSS in section 4: within 0.2 GB of the dense run.

## 7. Verification

- **Default unchanged**: every printed SCF line and `E_elec` of `-method hf -qm.ri jk` on (H2O)20, C16H34 and C8H18
  are identical (md5 of the lines) between this branch without the switch and the binary of `1efd393b`; ctest
  `qm_ri_localk_default_*` checks no flag == `-qm.ri_k_local false`; the existing `qm_ri_kernel_*` cases pass (below).
- `ctest -L qm_ri_localk` (14 cases, list in `test_cases/qm_ri_localk/CMakeLists.txt`): kernel against the reference
  with every block kept and with a real selection, energy and iteration limits on PEO8 (tau 1e-6 and 1e-5), b3lyp, a
  def2-TZVP run, a hydrogen-bonded cluster, repeat (SCF lines identical), threads 1/3/8 against 4 (|dE| <= 1e-9 Eh),
  the refusals including the gradient above tau 1e-6, the finite-difference gate at tau 1e-6 (urea3-water8, two
  coordinates, limit 1e-6 Eh/Angstrom). All cases set `CURCUMA_QM_RI_LOCALK_FORCE=1`.
- The parameters are in the registry and in the method catalog (`-help hf` lists them, `-ri_k_local true` routes to
  `qm`, a method that does not read them warns); `method_catalog_consistency` passes.
- `ctest -R "qm_ri|qm_uhf|qm_hf|method_catalog" -j8` on the final code: 216 of 216 passed (27 `qm_ri_kernel`, 14
  `qm_ri_localk`, `method_catalog_consistency`).
- Full `ctest -j8` (1642 tests; CPU-only build in a directory named `build`, configured with the system python): run
  once, on the code before the gradient refusal of section 5 was added (after it only the subset above was repeated).
  1629 passed, 13 failed, none of them in a QM test: the known `xtb_cpscf`, `gfnff_charge_groups`,
  `cli_deltaml_04_label_consistency`; `cli_errors_01` .. `06` and `parameter_io_tests`, which look for `release/curcuma`
  (they pass with a `release` link to the build directory); `gfnff_cn_zero_guard` and `opt_lbfgs_atom_step_cap`, whose
  scripts need numpy (they pass with the python of the main build, `~/.venvs/qmref`); and
  `cli_confsearch_05_seed_cold_bias`, a GFN-FF metadynamics test whose trajectory differs from the first MD on between
  this build and the release binary of `1efd393b` (which passes it; three older CPU-only binaries of this campaign fail
  it too). The source differs from `1efd393b` only in the six QM files of this change, none of which GFN-FF runs; the
  cause was not analysed further. `hbond_energies_cuda` is not part of a CPU-only build; `cli_gfnff_06_eeq_solver_control`
  passed.

## 8. Where the numbers contradict P2 or the plan

1. **P2 model, (H2O)40 at tau 1e-6: R = 0.82; measured 1.02.** The model had 4.0e11 X flops and 2.8e11 rank flops per
   build; the implementation executes 5.8e11 and 4.1e11. Three causes, each measured: the selection keeps 67 % of the
   blocks instead of 48 % (atom groups on the AO side instead of atoms, coefficient instead of Mulliken populations in
   the localisation; not separated); 1.20 staged elements per stored one; and the dense builds of a run with the switch
   are 0.3 s slower (group order). The kernel rates of the model are met.
2. **P2 model, C64H130: R = 0.60; measured 0.65.** The local build takes 2.13 s where the model had 1.67 s
   (X + rank 1.30 s from the harness plus 0.37 s for J and the rest): nine builds, 4.1 s. The selection build costs a
   dense build, as modelled; localisation 0.1 s and tracking 12 ms per build are negligible.
3. **P2, section 3: 13.6 % of the blocks kept at C64H130; implemented 27.6 %.** Same causes as in item 1.
4. **Plan, K1: R <= 0.8 at C64H130 and (H2O)40.** Met at C64H130; at (H2O)40 only tau = 1e-5 comes close (0.81), as
   P2 predicted (0.63 in its model).
5. **P2 gate text: "the sugar class gains little".** Measured: at tau 1e-6 the local build on aaa-bglc is slower than
   the dense one (5.2 against 4.4 s per build; C16H34/def2-TZVP 312-328 against 217 ms); the "not worth it" rule exists
   because of these runs.
6. **Task text of P3a: "accumulate per row tile / reuse the rank tile logic".** The accumulation is per pair of AO
   blocks straight into the K slots, which keeps it out of per-thread n x n scatters; the rank tile of the dense
   kernel (160 columns) is not used, the blocks are the tiles.
7. **P2: the kernel can use the tensor "as one slab per AO sub-block, both triangles".** The implementation keeps the
   single triangle and stages both halves per batch; the upper half costs an element-wise copy (staging is 10-20 % of
   the thread time of a local build).

## 9. Not tested

- Any CPU, BLAS or thread count other than this machine at 24 threads; the constants (batch of 4 rows, 3 MB chunks,
  sub-block cost, the two factors of the "not worth it" rule) were chosen on (H2O)40 and C64H130 only.
- System classes: only n-alkanes, a water cluster, one host-guest complex, PEO8, a urea-water cluster of 48 atoms and
  a sugar ran with the switch. Not run: conjugated or metallic systems, charged systems, elements beyond H, C, N, O,
  the 197-atom urea-water cluster, anything above C64H130.
- def2-TZVP beyond C16H34 and one sugar; no timing with def2-TZVP (C16H34 keeps 94 % of the blocks at 1e-6).
- Kohn-Sham: b3lyp on the rows of section 3 only. The baseline defect that P1 saw (dense RI-JK b3lyp needs more
  iterations than exact on aaa-bglc and fails on the urea-water cluster) is not analysed here.
- Geometry optimisation and MD with the switch (every geometry makes its own selection); the gradient statement is
  from the finite-difference runs of section 5 only (at most 6 coordinates per system, 98 atoms at most).
- K9 (hash of the first J/K build across thread counts) is untouched: the first build is the dense one. Whole runs:
  two runs at 4 threads print identical SCF lines (ctest); at 4, 8 and 24 threads the SCF lines of C32H66 differ in the
  last digits of dE, as they do for the dense RI-JK run of the same binary (n = 1). Bitwise equality of a local build
  across thread counts for equal inputs follows from the design (fixed slots, fixed batch order) but was not hashed.
- `-gpu`: the fallback message was not exercised (CPU-only build).
- The corrected variant K~(P) + [K - K~](P_ref) of P2: not implemented. (Mulliken Pipek-Mezey, Boys and single-atom AO
  blocks: implemented and measured later, section 10.)
- All SCF rows n = 1; wall times n = 3 on one day.

## 10. Lever 1: a tighter selection (localisation, AO blocks), one variable at a time (Nov 21, 2026, later the same day)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -L qm_ri_localk`, 21 cases). Nothing here is ✅ TESTED.
> Same machine and build options as above, branch `feature/qm-ri-l1` on `36023fcd`, `-threads 24` in every run, one
> heavy job at a time (exception noted in 10.2). Human production testing is pending.

Question (section 8, items 1 and 3): the curcuma selection keeps 67 % of the blocks on (H2O)40 where the P2 probe kept
48 %, and 27.6 % against 13.6 % on C64H130; the local build therefore does about 1.5 times the flops of the P2 model
and (H2O)40 misses K1 (R = 1.02 at tau 1e-6). Suspected, not separated in P3: (i) AO blocks are atom groups instead
of atoms, (ii) Pipek-Mezey with coefficient instead of Mulliken populations, (iii) Boys orbitals, (iv) staging
overhead. This section separates them and keeps what helps.

### 10.0 Result in short

- **K1 on (H2O)40 at tau = 1e-6 is still not met.** Best variant measured: Boys orbitals, group blocks,
  **R = 0.92** (36.7 s against 39.9 s exact, n = 3 interleaved; the P3 binary in the same rounds: 0.98; target 0.8).
  C64H130: R = 0.65 -> **0.60**, not slower in any variant that is kept as a recommendation. Accuracy gates hold (+0
  iterations, |dE| <= 7.0e-10 Eh per atom at 1e-6 with Boys on five systems and one b3lyp run, 10.4), the finite-difference gate at 1e-6 holds (10.5).
- **New switches** (defaults = the P3 behaviour; without `-qm.ri_k_local true` nothing changes, 10.6):
  `-qm.ri_k_loc pm|pm_mulliken|boys|cholesky` (default `pm`), `-qm.ri_k_blocks group|atom` (default `group`).
- **Causes, separated** ((H2O)40, tau 1e-6, blocks kept / rank-update flops in % of the dense kernel): P3 67.1 / 48.7;
  Mulliken instead of coefficient populations 63.6 / 44.6; atoms instead of atom groups 59.2 / 38.3; both 55.8 / 34.6
  (the P2 probe with aux groups: 33.2 % rank flops, so the P2 flop count of the rank update is reproduced); Boys with
  atoms 51.5 / 30.1. The X flops do not follow: 36.7 % in P3, 31.9-36.6 % with atom blocks (10.2).
- **Fewer flops with atom blocks, but a slower build**: the rank update then runs at 265-365 GF/s instead of 440-560
  (result blocks of 5 x 5 to 14 x 14 instead of 24 x 24) and the column ranges of the row sub-blocks grow (1.38 instead
  of 1.20 staged elements per stored one). `-qm.ri_k_blocks atom` is slower than `group` on (H2O)40, C32H66 and
  C64H130 with every localisation; it is kept as a research switch, not recommended.
- **Boys is the one change that pays on both systems**: local build 2149 -> 1939 ms on (H2O)40, 2100 -> 1623 ms on
  C64H130 (same binary, n = 3). On aaa-bglc.conf76 it moves the selection from 83 % to 71 % of the blocks; the "not
  worth it" rule then runs local builds (4.08 s against 4.38 s dense), the whole run is as fast as the dense RI-JK
  (86.6 against 86.8 s) where the P3 setting cost 7 % (93.0 s).
- **What remains for (H2O)40** (10.7): 0.8 needs a local build of 1.46 s; it takes 1.94 s. Of the thread time of a
  build 26 % are staging the upper triangle and gathering L (the price of the single stored triangle, K6), the rank
  update runs at 63 % of the dense rate, and the flops of the atom-block selection cannot be used at a comparable
  rate. tau = 1e-5 with Boys gives R = 0.76 (1.3e-9 Eh per atom), but the gradient gate fails there (section 5).

### 10.1 What was built

- `-qm.ri_k_loc`: the rotation applied to the pivoted Cholesky factor of the density in the selection build. `pm`:
  `pmCoefficientLocalize` (as P3). `pm_mulliken`: `qmint::localizePMMulliken`, `boys`: `qmint::localizeBoys`, thin
  wrappers in `qm_lmp2.cpp` around the LMP2 routines `pmLocalizeFast` (no support screening) and `jacobiLocalize`
  (their arithmetic is untouched). Boys needs the dipole matrices of the orbital basis: `qmint::activeDipoleMatrices`
  (the LMP2 integral code with its overlap self-check), computed once per RI setup. No cheaper proxy was needed: the
  dipole integrals are n^2 one-electron integrals, the Jacobi sweeps act on three r x r matrices (190 ms on (H2O)40, 226
  ms on C64H130 for 10 and 6 sweeps; Mulliken Pipek-Mezey 44 and 168 ms, coefficient Pipek-Mezey 30 and 101 ms).
  `cholesky`: no rotation.
- `-qm.ri_k_blocks atom`: the kernel order keeps the functions of an atom together inside its atom group
  (`makeColCompactTables`, `shell_sub`: shells of a group ordered by atom, then by reach) and the AO row blocks of the
  selection, of the X step and of the rank update are single atoms. The fit rows stay in atom groups. The kernel code
  is the same; against the masked reference max|K~ - K_ref| <= 2.3e-14 on (H2O)10 with every localisation and both
  block kinds (`CURCUMA_QM_RI_LOCALK_CHECK=1`), in ctest on PEO8 (`qm_ri_localk_keepall_atom_peo8`,
  `qm_ri_localk_select_atom_peo8`).
- Statistics line (verbosity 2, no behaviour change): the two settings, "kept X elements" (row-weighted, comparable
  between block kinds) and the absolute flops of a local build and of the dense kernel.
- Two exact changes of the kernel (bitwise the same results): the rows of L of a sub-block are copied range by range
  instead of element by element (gather 5.3 -> 4.6 thread-s per build on (H2O)40), and the common orbital columns of a
  block pair are copied run by run (rank update 531 -> 539 GF/s: the copy is not what limits it).

### 10.2 One variable per run

HF/def2-SVP, tau 1e-6, selection at iteration 2, n = 1 per row, `CURCUMA_QM_RI_PROFILE=1`, binary before the two exact
kernel changes of 10.1. "kept": blocks / X elements; flops in % of what the dense kernel of the same run executes;
"dE" against the dense RI-JK of the default layout; thread-s of the last local build.

| system | AO blocks | orbitals | kept blocks / elements % | X flops % | rank flops % | flops X / rank | local build ms | wall s | iterations (dense) | dE Eh | per atom | staging / gather L / X GEMM / rank update thread-s | X all / rank GF/s |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 | group | pm (P3) | 67.1 / 67.1 | 36.7 | 48.7 | 5.82e11 / 4.06e11 | 2195 | 39.0 | 11 (11) | -1.19e-08 | 9.9e-11 | 6.6 / 6.0 / 14.9 / 17.5 | 488 / 558 |
| | group | pm_mulliken | 63.6 / 63.6 | 34.8 | 44.6 | 5.53e11 / 3.72e11 | 2101 | 38.2 | 11 (11) | -2.17e-08 | 1.8e-10 | 6.5 / 5.7 / 14.2 / 16.4 | 482 / 544 |
| | group | boys | 59.6 / 59.6 | 32.7 | 40.5 | 5.19e11 / 3.38e11 | 1981 | 37.1 | 11 (11) | -2.60e-08 | 2.2e-10 | 6.4 / 5.3 / 13.3 / 15.3 | 477 / 531 |
| | group | cholesky | 64.1 / 64.1 | 35.1 | 45.1 | 5.57e11 / 3.76e11 | 2122 | 38.4 | 11 (11) | -1.31e-08 | 1.1e-10 | 6.5 / 5.9 / 14.4 / 16.8 | 480 / 538 |
| | atom | pm | 59.2 / 58.7 | 36.6 | 38.3 | 5.94e11 / 3.19e11 | 2577 | 43.4 | 11 (11) | -2.84e-08 | 2.4e-10 | 5.6 / 6.9 / 15.4 / 27.0 | 498 / 284 |
| | atom | pm_mulliken | 55.8 / 55.2 | 34.6 | 34.6 | 5.61e11 / 2.89e11 | 2438 | 42.0 | 11 (11) | -4.03e-08 | 3.4e-10 | 5.6 / 6.3 / 14.5 / 25.2 | 496 / 275 |
| | atom | boys | 51.5 / 50.6 | 31.9 | 30.1 | 5.18e11 / 2.51e11 | 2232 | 40.1 | 11 (11) | -6.84e-08 | 5.7e-10 | 5.6 / 5.7 / 13.4 / 22.1 | 492 / 273 |
| | atom | cholesky | 56.4 / 55.9 | 34.9 | 35.2 | 5.67e11 / 2.93e11 | 2463 | 42.2 | 11 (11) | -3.78e-08 | 3.2e-10 | 5.6 / 6.5 / 14.7 / 25.5 | 496 / 276 |
| C32H66 | group | pm (P3) | 56.7 / 56.4 | 45.9 | 35.1 | 1.07e11 / 9.85e10 | 482 | 10.2 | 10 (10) | +1.40e-09 | 1.4e-11 | 1.7 / 0.4 / 2.7 / 3.8 | 501 / 616 |
| | group | pm_mulliken | 53.8 / 53.5 | 43.6 | 32.4 | 1.02e11 / 9.10e10 | 470 | 10.1 | 10 (10) | -9.40e-09 | 9.6e-11 | 1.7 / 0.3 / 2.5 / 3.7 | 498 / 594 |
| | group | boys | 44.0 / 43.8 | 35.7 | 22.2 | 8.33e10 / 6.24e10 | 407 | 9.6 | 10 (10) | -1.18e-08 | 1.2e-10 | 1.8 / 0.2 / 2.1 / 2.6 | 454 / 570 |
| | group | cholesky | 63.6 / 63.3 | 51.3 | 45.9 | 1.20e11 / 1.29e11 | 543 | 10.7 | 10 (10) | -1.20e-09 | 1.2e-11 | 1.5 / 0.4 / 3.0 / 5.1 | 544 / 610 |
| | atom | pm | 51.4 / 53.1 | 41.6 | 31.4 | 1.12e11 / 8.80e10 | 555 | 10.9 | 10 (10) | +1.06e-08 | 1.1e-10 | 1.3 / 0.7 / 2.8 / 5.8 | 535 / 365 |
| | atom | pm_mulliken | 49.1 / 50.7 | 39.7 | 29.3 | 1.07e11 / 8.21e10 | 538 | 10.8 | 10 (10) | -1.08e-08 | 1.1e-10 | 1.3 / 0.6 / 2.7 / 5.6 | 532 / 353 |
| | atom | boys | 40.5 / 41.6 | 32.7 | 20.3 | 8.82e10 / 5.70e10 | 450 | 10.0 | 10 (10) | -6.10e-09 | 6.2e-11 | 1.5 / 0.4 / 2.2 / 4.0 | 496 / 345 |
| | atom | cholesky | 59.4 / 60.8 | 47.4 | 42.6 | 1.28e11 / 1.19e11 | 701 | 12.2 | 10 (10) | +1.10e-09 | 1.1e-11 | 1.2 / 0.9 / 3.3 / 8.9 | 544 / 323 |
| C64H130 | group | pm (P3) | 27.6 / 27.5 | 21.9 | 9.2 | 4.31e11 / 4.02e11 | 2131 | 64.8 | 10 (10) | +3.05e-08 | 1.6e-10 | 6.7 / 2.5 / 10.3 / 19.6 | 496 / 493 |
| | group | pm_mulliken | 25.6 / 25.5 | 20.3 | 8.1 | 3.99e11 / 3.55e11 | 2015 | 63.7 | 10 (10) | +1.60e-08 | 8.2e-11 | 6.9 / 2.2 / 9.5 / 18.2 | 482 / 469 |
| | group | boys | 20.2 / 20.1 | 16.0 | 5.1 | 3.14e11 / 2.26e11 | 1642 | 60.6 | 10 (10) | -1.52e-08 | 7.8e-11 | 6.5 / 1.6 / 7.4 / 12.2 | 457 / 442 |
| | group | cholesky | 35.0 / 34.9 | 27.8 | 16.4 | 5.46e11 / 7.18e11 | 3181 | 74.1 | 10 (10) | +1.47e-08 | 7.6e-11 | 7.9 / 3.7 / 12.9 / 39.3 | 496 / 438 |
| | atom | pm | 24.2 / 25.4 | 19.4 | 7.8 | 4.47e11 / 3.43e11 | 2329 (rerun) | 66.8 (rerun) | 10 (10) | +6.67e-08 | 3.4e-10 | - | - |
| | atom | pm_mulliken | 22.9 / 23.9 | 18.3 | 7.1 | 4.21e11 / 3.14e11 | 2210 (rerun) | 66.0 (rerun) | 10 (10) | +1.74e-08 | 9.0e-11 | - | - |
| | atom | boys | 18.2 / 18.9 | 14.5 | 4.6 | 3.33e11 / 2.03e11 | 1729 (rerun) | 61.6 (rerun) | 10 (10) | +2.69e-08 | 1.4e-10 | - | - |
| | atom | cholesky | 31.7 / 32.9 | 25.2 | 14.6 | 5.79e11 / 6.42e11 | not valid | not valid | 10 (10) | +2.96e-08 | 1.5e-10 | - | - |

The four C64H130 rows with atom blocks ran while a compile job and a second run of this session were active (a
mistake of the campaign, not another session): their times were discarded. Three were repeated alone (the binary
with the range-wise gather of L, which is 2 % faster; group/boys in that binary 1622 ms); atom/cholesky was not
repeated. Flop fractions, iterations and energies do not depend on the load and are those of the first run.

Reading:

- **P3's numbers are reproduced**: 67.1 % and 27.6 % of the blocks, X 36.7 / 21.9 %, rank 48.7 / 9.2 %, the same energies
  to the printed digit.
- **(i) atom groups against atoms** (AO side): 8 percentage points of the blocks and 21 % of the rank flops on
  (H2O)40 (48.7 -> 38.3), 15 % on C64H130 (9.2 -> 7.8). The X flops do not fall (36.7 -> 36.6, 21.9 -> 19.4): the
  sub-blocks of an atom are too small to separate tight from diffuse functions (hydrogen: one sub-block of five
  rows), so the staged column ranges grow (1.38 instead of 1.20 staged elements per stored one on (H2O)40, 1.24
  instead of 1.09 on C64H130) and cancel the orbitals that the finer selection drops.
- **(ii) coefficient against Mulliken populations**: 3.5 points of the blocks, 8 % of the rank flops on (H2O)40
  (48.7 -> 44.6), 12 % on C64H130. Coefficient Pipek-Mezey is no better than the unrotated Cholesky factor on
  (H2O)40 (67.1 against 64.1 % of the blocks) and much better on the chains.
- **(iii) Boys**: the largest single effect. Rank flops 48.7 -> 40.5 % on (H2O)40, 35.1 -> 22.2 % on C32H66, 9.2 -> 5.1 %
  on C64H130; X flops -11 %, -22 %, -27 %. P2 had Boys / Mulliken Pipek-Mezey = 15.4 / 21.7 = 0.71 for the rank flops of
  C32H66 with atom blocks; here 20.3 / 29.3 = 0.69.
- **(iv) staging**: unchanged by the selection for group blocks (1.20 and 1.09), larger with atom blocks.
- **Against P2**: with atom blocks and Mulliken Pipek-Mezey the rank flops are 34.6 % on (H2O)40 and 7.1 % on
  C64H130; the P2 probe with aux groups had 33.2 % and 7.0 %. The rank-flop count of P2 is reproduced once the blocks
  are the same. The block counts of P2 (48 % and 13.6 %) are for single aux atoms; the aux side was not varied here,
  so the rest of the difference in kept blocks (55.8 against 47.6 %, 22.9 against 13.6 %) is attributed to the aux
  groups by exclusion, not by a run. The X flops stay at 1.4 times P2's 4.0e11 on (H2O)40 (5.6e11): P2 counted
  shell-level pair columns per AO atom, the kernel stages one column range per sub-block and column block.
- **Time does not follow the flops with atom blocks**: rank update 265-365 GF/s against 440-620 with groups; every
  atom row is slower than its group row.
- Energies: +0 iterations in all 24 rows; |dE| <= 5.7e-10 Eh per atom; the tighter the selection, the larger the error
  (atom blocks 2-3 times the group value on (H2O)40).

**Other variables tried** (Boys, group blocks, n = 1 each, local build of (H2O)40 / C64H130 in ms; base 1953 / 1622):

| variable | values | result |
|---|---|---|
| fit rows per X batch (4) | 2, 8, 16, 32 | 1971, 2063 / 1689, 2248 / 1912, 2437: larger batches gather L less often (4.6 -> 2.1 thread-s at 16) but the staging rises (6.4 -> 11.5): the upper-triangle pieces are read from rows that have left the cache. 4 stays. |
| cost of a sub-block in the cut (0.5 n) | 0.1 n | 1916 / 1603 (X flops -3.6 %): 1-2 %, inside single-run scatter, not adopted. |
| | 0.1 n and sub-blocks of 1 row; 0.02 n | 2026; 2194 on (H2O)40 (X flops -12 %, GEMMs of 1-3 rows run at 780-850 instead of 950 GF/s, more gathers). |
| atom blocks with sub-blocks of 1 row, 0.1 n | | 2346 on (H2O)40 (X flops 23.3 % instead of 31.9 %, slower). |
| threshold per (aux group, orbital): keep when w(G,M,i) wmax(G,i) > tau wref | | **fails K4 by a factor 50**: 13.8 % of the blocks, dE = +3.1e-3 Eh = 2.5e-5 per atom on (H2O)40 (C64H130 +1.0e-3 Eh). The many far (G, i) pairs all contribute at the bound. Removed from the code. |

### 10.3 Wall time, interleaved (K1)

Whole `curcuma -sp` runs, HF/def2-SVP, `-threads 24`, no `CURCUMA_*` variable, rounds of exact / dense RI-JK / P3
binary (`release/` of the main tree at `36023fcd`, a CUDA-enabled build, CPU path) with the P3 settings / this branch
with the P3 settings (`pm`) / `boys` / `boys` with `-qm.ri_k_select_iter 1` / `boys` with tau 1e-5; n = 3, medians,
R = wall / wall(exact). No process of another session above 50 % CPU at the start of any round.

| system | variant | wall s (three rounds) | load at start | median s | R | iterations | builds: average ms | local build ms | kept blocks / X / rank % | dE Eh (per atom) | peak RSS |
|---|---|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 | exact | 38.3, 39.9, 39.9 | 6.1, 18.3, 22.6 | 39.9 | 1.00 | 12 | - | - | - | - | 1.2 GB |
| | dense RI-JK | 43.9, 44.1, 44.1 | 14.2, 19.7, 23.3 | 44.1 | 1.11 | 11 | 2762, 2764, 2770 | - | - | 0 | 8.4 GB |
| | P3 binary, pm | 39.1, 39.0, 39.0 | 16.9, 21.4, 23.8 | 39.0 | 0.98 | 11 | 2352, 2351, 2345 | 2198, 2193, 2189 | 67.1 / 36.7 / 48.7 | -1.19e-08 (9.9e-11) | 8.5 GB |
| | pm | 38.6, 38.6, 38.6 | 18.5, 22.4, 21.1 | 38.6 | 0.97 | 11 | 2316, 2312, 2311 | 2154, 2149, 2148 | 67.1 / 36.7 / 48.7 | -1.19e-08 (9.9e-11) | 8.5 GB |
| | **boys** | 36.6, 36.7, 36.7 | 20.1, 21.0, 22.5 | 36.7 | **0.92** | 11 | 2150, 2151, 2152 | 1939, 1938, 1940 | 59.6 / 32.7 / 40.5 | -2.60e-08 (2.2e-10) | 8.5 GB |
| | boys, selection at iteration 1 | 34.9, 35.0, 35.0 | 20.1, 22.3, 21.3 | 35.0 | 0.88 | 11 | 2008, 2012, 2008 | 1881, 1884, 1881 | 57.8 / 31.7 / 38.5 | -5.94e-08 (5.0e-10) | 8.6 GB |
| | boys, tau 1e-5 | 30.4, 30.4, 30.4 | 19.2, 21.7, 21.6 | 30.4 | 0.76 | 11 | 1631, 1631, 1631 | 1315, 1316, 1315 | 34.7 / 19.2 / 15.9 | -1.55e-07 (1.3e-09) | 8.5 GB |
| C64H130 | exact | 99.8, 99.7, 100.0 | 22.6, 19.1, 19.8 | 99.8 | 1.00 | 10 | - | - | - | - | 2.4 GB |
| | dense RI-JK | 120.0, 120.7, 119.8 | 22.9, 21.9, 20.7 | 120.0 | 1.20 | 10 | 8304, 8380, 8308 | - | - | 0 | 13.7 GB |
| | P3 binary, pm | 64.6, 64.6, 64.6 | 22.3, 22.3, 21.4 | 64.6 | 0.65 | 10 | 3281, 3285, 3282 | 2127, 2131, 2127 | 27.6 / 21.9 / 9.2 | +3.05e-08 (1.6e-10) | 13.8 GB |
| | pm | 64.3, 64.4, 64.3 | 21.0, 20.2, 19.8 | 64.3 | 0.64 | 10 | 3261, 3260, 3259 | 2100, 2102, 2099 | 27.6 / 21.9 / 9.2 | +3.05e-08 (1.6e-10) | 13.8 GB |
| | **boys** | 60.3, 60.2, 60.3 | 19.9, 18.1, 18.1 | 60.3 | **0.60** | 10 | 2881, 2883, 2882 | 1622, 1625, 1624 | 20.2 / 16.0 / 5.1 | -1.52e-08 (7.8e-11) | 13.8 GB |
| | boys, selection at iteration 1 | 62.5, 62.3, 62.3 | 20.1, 18.6, 17.8 | 62.3 | 0.62 | 10 | 3081, 3067, 3074 | 2504, 2491, 2495 | 28.9 / 22.9 / 11.4 | +6.08e-07 (3.1e-09) | 13.9 GB |
| | boys, tau 1e-5 | 56.6, 56.7, 56.6 | 20.2, 19.7, 19.0 | 56.6 | 0.57 | 10 | 2547, 2544, 2540 | 1216, 1212, 1210 | 12.4 / 9.8 / 2.2 | -5.88e-06 (3.0e-08) | 13.8 GB |

The three rounds of a variant print the same energy digits. The timed binary differs from the committed code in
comments and help texts.

- **(H2O)40: R = 0.92 with Boys at tau 1e-6; K1 (0.8) not met.** Against P3: the P3 document has 1.02 (40.8 s
  against 40.1 s exact); the same binary gave 39.0 s against 39.9 s (0.98) in these rounds. The two exact kernel changes
  bring 0.98 -> 0.97, Boys 0.97 -> 0.92.
- **C64H130: R = 0.60** (P3: 0.65, reproduced). Not slower in any row but one: the selection at iteration 1.
- **Selection at iteration 1** saves a dense build on (H2O)40 (0.88) and costs on C64H130 (0.62 against 0.60: the
  start density is less local, 28.9 % of the blocks instead of 20.2 %; error 3.1e-9 Eh per atom instead of 7.8e-11).
  Not a general gain; the default 2 stays.
- **tau 1e-5 with Boys**: 0.76 and 0.57, errors 1.3e-9 and 3.0e-8 Eh per atom (limit 5e-7). It meets K1, K3 and K4 on
  both systems; K5 fails at 1e-5 (section 5), so the gradient stays refused there.

### 10.4 Accuracy and iterations on the other systems, and the "not worth it" rule

Final binary of the timing campaign, 24 threads, n = 1, tau 1e-6, group blocks unless stated. "rule": the engine decides;
"forced": `CURCUMA_QM_RI_LOCALK_FORCE=1`.

| system | variant | kept blocks / X / rank % | builds | per build ms (dense: 1st row) | wall s | iterations (dense) | dE Eh | per atom |
|---|---|---|---|---|---|---|---|---|
| aaa-bglc.conf76 / def2-SVP (117 atoms) | dense RI-JK | - | dense | 4380 | 86.8 | 14 | 0 | - |
| | pm, rule (P3) | 83.2 / 55.3 / 70.0 | dense by the rule, group order | 4791 (average of all builds) | 93.0 | 14 (14) | 0 | 0 |
| | boys, rule | 71.0 / 47.1 / 54.1 | 13 local | 4079 | 86.6 | 14 (14) | +8.24e-08 | 7.0e-10 |
| | pm_mulliken, forced | 76.9 / 51.1 / 61.3 | 13 local | 4365 | 87.8 | 14 (14) | +8.59e-08 | 7.3e-10 |
| | boys, atom blocks, forced | 65.3 / 48.1 / 49.7 | 13 local | 4685 | 95.5 | 14 (14) | +9.79e-08 | 8.4e-10 |
| C16H34 / def2-TZVP (50 atoms) | dense RI-JK | - | dense | 217 | 4.9 | 10 | 0 | - |
| | pm, rule (P3) | 94.5 / 73.8 / 90.2 | dense by the rule | 224 | 5.0 | 10 (10) | 0 | 0 |
| | boys, rule | 83.7 / 65.7 / 72.7 | dense by the rule | 224 | 5.0 | 10 (10) | 0 | 0 |
| | boys, forced | 83.7 / 65.7 / 72.7 | 9 local | 289 | 5.6 | 10 (10) | -3.1e-09 | 6.2e-11 |
| | pm_mulliken, forced | 89.5 / 69.9 / 82.4 | 9 local | 292 | 5.6 | 10 (10) | -5.0e-09 | 1.0e-10 |
| | boys, atom blocks, forced | 79.3 / 65.9 / 69.8 | 9 local | 300 | 5.7 | 10 (10) | -3.6e-09 | 7.2e-11 |
| C32H66 / def2-SVP (98 atoms) | dense RI-JK | - | dense | 676 | 11.9 | 10 | 0 | - |
| | pm, rule (P3) | 56.7 / 45.9 / 35.1 | 9 local | 478 | 10.1 | 10 (10) | +1.4e-09 | 1.4e-11 |
| | boys, rule | 44.0 / 35.7 / 22.2 | 9 local | 402 | 9.5 | 10 (10) | -1.18e-08 | 1.2e-10 |
| | boys, atom blocks, forced | 40.5 / 32.7 / 20.3 | 9 local | 445 | 9.9 | 10 (10) | -6.1e-09 | 6.2e-11 |
| C32H66, b3lyp | dense RI-JK | - | dense | 671 | 23.4 | 12 | 0 | - |
| | boys, rule | 42.0 / 34.1 / 20.1 | 11 local | 384 | 20.4 | 12 (12) | +2.56e-08 | 2.6e-10 |

- **K3, K4 with Boys and group blocks**: +0 iterations and |dE| <= 7.0e-10 Eh per atom on (H2O)40, C32H66, C64H130,
  aaa-bglc.conf76, C16H34/def2-TZVP (forced) and C32H66/b3lyp (limit 5e-7). The errors are larger than with `pm`
  (aaa-bglc 9.1e-11 in section 3, C32H66 1.4e-11): fewer blocks, more dropped. The practical bound "1e-9 at tau 1e-6"
  holds in every row of this section, the largest value being 8.4e-10 (atom blocks, aaa-bglc).
- **The rule** (constants unchanged: X at 0.55, rank update at 0.63 of the dense rates; re-measured 0.56 and 0.63 on
  (H2O)40) still sends C16H34/def2-TZVP to the dense kernel with every localisation (forced local builds take 289-300
  ms against 217 ms). On aaa-bglc.conf76 Boys passes the rule and the local build is faster than the dense one by 7 %
  (4.08 against 4.38 s); the run gains nothing against the dense RI-JK (86.6 against 86.8 s: two slower dense builds
  in the group order), but it no longer loses 7 % as with `pm`, where the rule runs every build dense in the group
  order.

### 10.5 Finite-difference gate and the selection quality (K5)

The gradient is unchanged: the dense RI gradient at the local-K density, refused above tau 1e-6 (section 5). Same
protocol as section 5 (the ctest driver, `-dump_gradient` against the four-point difference of the energies of
displaced runs, h = 1e-3 Angstrom, each displaced run with its own selection, `CURCUMA_QM_RI_LOCALK_FORCE=1`, 24
threads, n = 1), tau 1e-6:

| system | orbitals, AO blocks | blocks kept % | coordinates | max \|analytic - FD\| Eh/Angstrom | K5 limit 1e-6 |
|---|---|---|---|---|---|
| urea3-water8 cluster (48 atoms) | pm, group (P3 setting) | 94.7 | 6 | 1.35e-08 | met |
| | boys, group | 88.9 | 6 | 1.66e-08 | met |
| | boys, atom | 83.3 | 6 | 2.19e-07 | met |
| PEO8 chain (58 atoms) | boys, group | 89.9 | 6 | 2.76e-08 | met |
| C32H66 (98 atoms) | boys, group | 44.0 | 2 | 7.6e-09 | met |

- The P3 value for the cluster is reproduced (1.4e-8 there). With Boys and group blocks the gate is met with the same
  margin as before (1.7e-8 and 2.8e-8; P3 had 5.6e-8 on PEO8 with `pm`).
- **The tighter the selection, the rougher the surface.** With atom blocks (83.3 % of the blocks) four of the six
  coordinates deviate by 8e-8 to 2.2e-7 Eh/Angstrom. The analytic values of that run equal those of the group run to
  1e-9; it is the difference quotient of the stepped energy surface that moves, as at tau 1e-5 in section 5 (79.3 %
  of the blocks, 1.5e-6, gate failed). The gate still holds at 1e-6, with a margin of 5 instead of 60. This is one
  more reason not to recommend atom blocks.
- These molecules are small and keep 83-95 % of the blocks. Where Boys removes the most (C64H130: 20 % kept) no
  finite-difference run was made; C32H66 with Boys (44 % kept, two coordinates) gave 7.6e-9, as with `pm` in section 5
  (1.0e-8 at 56.7 %): on the chain the smaller selection did not roughen the surface at these two coordinates.
- `qm_ri_localk_fd_boys_uw` (two coordinates, Boys, limit 1e-6) is in ctest next to the P3 case.

### 10.6 Verification

- **Default unchanged**: the printed SCF lines and `E_elec` of `-method hf -qm.ri jk` without the switch on (H2O)20,
  C16H34 and C8H18 have the same md5 in the timed binary of this branch and in the binary of `36023fcd` (`9733da46...`, `3235edad...`,
  `01abc2ef...`; `ident.out`); ctest `qm_ri_localk_default_*` checks no flag == `-qm.ri_k_local false` on the committed code. With the switch
  and the default sub-options (`pm`, `group`) the energies of (H2O)40, C32H66 and C64H130 equal P3's to the printed
  digit (10.2, 10.3); the two exact kernel changes do not alter a result.
- `ctest -L qm_ri_localk`: 21 cases (the 14 of P3 and `qm_ri_localk_keepall_atom_peo8`, `qm_ri_localk_select_atom_peo8`,
  `qm_ri_localk_energy_boys_peo8`, `qm_ri_localk_energy_pmm_atom_uw`, `qm_ri_localk_energy_chol_peo8`,
  `qm_ri_localk_repeat_boys_peo8`, `qm_ri_localk_fd_boys_uw`; `qm_ri_localk_invalid` also checks unknown values of both
  switches and the warning without `-qm.ri_k_local`).
- Registry and method catalog: `-help hf` lists both switches; `method_catalog_consistency` passes.
- `ctest -R "qm_ri|qm_uhf|qm_hf|method_catalog" -j8`: 223 of 223 passed (run while a finite-difference job of this
  campaign used the machine). Full `ctest -j8` (CPU-only build in a directory named `release`, 1649 tests run, 3
  disabled): 1645 passed, 4 failed, none of them a QM test: the known `xtb_cpscf`, `gfnff_charge_groups`,
  `cli_deltaml_04_label_consistency`, and `cli_confsearch_05_seed_cold_bias`, which section 7 already reports as
  failing in a CPU-only build (it fails alone as well; this session did not build the parent commit CPU-only to
  repeat that comparison). `cli_gfnff_06_eeq_solver_control` passed; `hbond_energies_cuda` is not part of this build.
  Both runs were made on the code before the last comment-only edit of `qm_ri.cpp`; `qm_ri_localk`, `qm_ri_kernel` and
  `method_catalog` were repeated on the committed code (50 of 50 passed).

### 10.7 What remains for (H2O)40 (flops, rate, staging)

Thread seconds of one local build (24 threads, Boys, group blocks, final kernel, n = 1): staging 6.4, gather of L 4.6,
X GEMMs 13.1 (5.19e11 flops at 950 GF/s), copy into the kept X 1.1, rank update 15.0 (3.38e11 flops at 539 GF/s), fit
coefficients 1.6; sum 41.8, wall 1.78 s plus 0.15 s for the slot sum, the J pass and the output. R = 0.8 needs 1.46 s
per local build, i.e. 10 thread-s less.

| factor | size | what would be needed |
|---|---|---|
| staging + gather (single stored triangle, K6) | 11.0 thread-s (26 %) | the upper triangle is read a second time at memory bandwidth, L is gathered per batch and sub-block (estimated from the table sizes, not measured: of the order of 90 GB of copies per build); caching the gathered L per aux group would cost of the order of 70 MB per thread (not built: K6); larger batches trade one for the other (10.2) |
| rank-update rate | 539 GF/s against 854 dense: 5.5 thread-s | result blocks of 24 x 24 with 200-column operands; copying the common columns is not the limit (10.1); larger result panels would need block pairs with equal orbital lists |
| flops of the rank update | 3.38e11; atom blocks 2.51e11: 3.9 thread-s at the group rate | a rank update that takes the orbitals kept for a whole group as one 24-row panel and only the rest per atom (not built) |
| flops of the X step | 5.19e11; P2 counted 4.0e11 with Mulliken orbitals | column sets per shell instead of one range per sub-block and column block; the tried finer sub-blocks lose more in GEMM rate than they save (10.2) |

No single item closes the gap; the first two are the price of the layout that K6 asked for, the last two need kernel
work whose rate is not known. The P2 harness, which stored both triangles (twice the tensor memory), reached
1.43 s for X step and rank update with Mulliken orbitals and its model gave R = 0.82: 0.8 at tau 1e-6 was not within
the model either.

### 10.8 Contradictions, not tested, raw data

Contradictions with P2 / P3:

1. P3, section 8 item 1 named "atom groups on the AO side and coefficient populations" as the cause of the 1.5 times
   higher flops. Measured: both together explain the rank flops (48.7 -> 34.6 %, P2: 33.2 %), not the X flops (36.7 ->
   34.6 % of the executed dense X; absolute 5.8e11 -> 5.6e11 against 4.0e11 in P2).
2. P3, section 8 item 3 compared 27.6 % of the blocks with P2's 13.6 %: P2's number is for single aux atoms, P3's for
   aux groups. With the same AO blocks and orbitals the rank flops agree (7.1 against 7.0 %).
3. P3, section 1: "groups keep more blocks and give the BLAS calls 24 instead of 5-14 rows". Confirmed in time: atom
   blocks are slower in every run although they execute fewer flops.
4. P2, section 2: Boys keeps 15.4 % of the rank flops on C32H66 (aux atoms, AO atoms); here 20.3 % (aux groups, AO
   atoms) and 22.2 % (groups on both sides). The ratio to Mulliken Pipek-Mezey agrees (0.69 against 0.71).
5. P3, section 4: (H2O)40 R = 1.02 at tau 1e-6. The same binary gave 0.98 in today's rounds (39.0 s against 39.9 s
   exact; P3: 40.8 against 40.1 s).
6. Task text of this lever: "Boys needs r-matrix integrals; check whether a cheaper proxy exists". The dipole
   integrals exist in the LMP2 code and are cheap; no proxy was tried.

Not tested:

- Aux blocks other than atom groups (single aux atoms were not built; the remaining difference to P2's block counts is
  attributed to them by exclusion).
- Boys beyond the systems of 10.2-10.4: no conjugated or aromatic system (Boys mixes sigma and pi orbitals), no
  charged system, no element beyond H, C, N, O, def2-TZVP only forced on C16H34; b3lyp on C32H66 only.
- The time of the dipole integrals alone (they are part of the setup of the timed runs).
- `pm_mulliken` and `cholesky` in an interleaved campaign (n = 1 rows of 10.2 only); every row of 10.2 and 10.4 is n = 1.
- Thread counts other than 24, any other CPU or BLAS; bitwise reproducibility across thread counts of the new
  localisers (ctest repeats Boys at 4 threads: identical SCF lines).
- Gradient: 10.5 only; no optimisation or MD.

Raw data: session scratchpad `.../scratchpad/l1/` (`q1.out` .. `q4.out`, `camp_w40.out`, `camp_c64.out`, `acc.out`,
`fd_*.out`, `ident.out`, `logs/`), not durable.

## 11. Lever 3: gradient consistency and the dense polish (Nov 22, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -L qm_ri_localk`, 26 cases). Nothing here is ✅ TESTED.
> Same machine and build options as above, branch `feature/qm-ri-l3` on `c2313afa` (levers 1 and 2 included),
> `-threads 24` in every run. Human production testing is pending.

Question (sections 5, 9, 10.5): with the switch on there is no gradient of the reported energy. P3 returns the dense RI
gradient at the density of the truncated exchange, refuses it above tau 1e-6 and left the finite-difference failure at
tau 1e-5 untraced. Goal of this lever: a gradient with a defined, measured error, with the least code.

### 11.0 Result in short

- **New switch `-qm.ri_k_polish true`** (default `false`; without `-qm.ri_k_local true` it only warns): when the SCF with
  the local builds meets its convergence test, the builds become dense and the SCF continues until the same test holds
  with them. Convergence is never accepted on a local build. Energy, density and gradient are then those of the dense
  RI-JK to within the SCF convergence: |E - E(dense RI-JK)| <= 3.8e-11 Eh and max|g - g(dense RI-JK)| <= 3.1e-8
  Eh/Angstrom in 20 runs (5 systems of 48-117 atoms, tau 1e-6 and 1e-5, `pm` and `boys`; 11.2); the finite-difference
  gate of the assembled surface holds at tau 1e-5 and 1e-4 (<= 1.6e-8 Eh/Angstrom in 20 difference quotients on 14
  coordinates of three systems, the dense control gives 6.6e-9; 11.4).
- **Without the polish the P3 gradient is worse than P3 reported.** Against the dense RI-JK gradient, all components:
  <= 1.0e-7 Eh/Angstrom at tau 1e-6 (K5 limit 1e-6: met on the five systems), but **up to 7.3e-6 at tau 1e-5**
  (aaa-bglc.conf76; PEO8 1.5e-6, C32H66 1.3e-6): K5 is not met there, independently of any finite-difference argument.
  P3's "analytic - analytic(tau 0) <= 6.5e-8" was the largest of three coordinates, not of the gradient (11.2, 11.9).
- **The finite-difference failure at tau 1e-5 is the stepped surface, not a defect of the gradient code.** On the
  failing coordinate of section 5 (reproduced: 1.50e-6) the four displaced runs each select 1-3 blocks differently
  from the central run (of 27916 kept; block maxima within 0.7 % of tau). With the selection and the reference orbitals
  of the central geometry reused in the displaced runs the same difference quotient deviates by 4.2e-8, and the energy
  differences between the two sets of displaced runs (up to 3.7e-9 Eh) account for 1.46e-6 of the 1.50e-6 (11.3).
- **Cost of the polish**: 3-6 dense SCF iterations after the switch in a gradient run (tight test), 2-3 in an
  energy-only run, plus that the final build is dense; whole runs at 24 threads: energy-only C64H130 116.0 s dense /
  56.4 s local / 82.9 s polished, (H2O)40 42.5 / 35.0 / 44.8 s (the polished run is slower than the dense one there);
  gradient runs C32H66 41.5 / 37.2 / 40.2 s (n = 3), C64H130 382 / 300 / 338 s (n = 1). The polish gives the dense
  result and spends most of what the local builds save; only the long chain keeps a gain (11.5).
- **Gradient policy** (11.6): with `-qm.ri_k_polish true` the gradient is the ordinary RI gradient at any
  `-qm.ri_k_tau`, no warning. Without it nothing changes: warned at tau <= 1e-6, refused above.
- **Optimisation smoke test** (11.7): PEO8 (8 steps) and C32H66 (3 steps) with the switch, with and without the polish:
  step energies equal to the dense RI-JK optimisation to the printed 1e-6 Eh, final coordinates within 1e-6 Angstrom,
  every geometry re-selects after its second build; the polish adds 3 (tau 1e-6) or 4-6 (tau 1e-5) SCF iterations at
  every geometry. No optimisation was run to convergence.
- Contradictions with P3 / lever 1 and what is not tested: 11.9.

### 11.1 The mathematics first

Notation: E_d[P] the dense RI-JK energy functional, F_d[P] = h + J[P] - K[P]/2 its Fock matrix; K~ = K - dK the
truncated exchange of a selection S, F~ = h + J - K~/2.

1. **The SCF with K~ ends at a density that is not stationary for E_d.** It solves [F~(P~), P~] = 0. The orbital
   gradient of the dense functional at that density is the occupied-virtual part of dK(P~)/2. It is measured directly
   by the first dense build after the switch of 11.4.
2. **The gradient that P3 returns has a first-order error.** The RI gradient code evaluates dE_d/dx = (explicit
   derivative at fixed P) - tr(W dS/dx), which is the derivative of E_d only at a stationary P. At P~ it differs from
   the gradient of the dense RI-JK by a term linear in dP = P~ - P_d, and dP is linear in the occupied-virtual part of
   dK. The energy error is of first order in dK as well (E~ = E_d[P~] + tr(P~ dK)/4 + ...); nothing here is of second
   order, unlike the energy error of an unconverged SCF.
3. **The reported energy surface has steps.** Every geometry makes its own selection S(x) = { w(G, M, i; x) > tau }, a
   piecewise constant function of x. Where a block maximum crosses tau, E~ jumps by the contribution of that block.
   Between the jumps the selection build also re-localises the orbitals. A difference quotient across a jump of size
   s is off by s / h.
4. **Even with S held fixed, F~ is not the derivative of the energy with K~.** K~_mn = sum over the kept (G, M(m), i) and
   (G, M(n), i) of X X: the mask acts on the half-transformed integrals, so tr(P K~) is not a quadratic form in L whose
   derivative is K~, and L itself is a function of P (the Loewdin projection of W). The converged density is therefore
   not a stationary point of E~ either, and an exact gradient of E~ needs a response equation (11.6).
5. **What a dense polish gives.** If the loop accepts convergence only on dense builds, the accepted P meets the
   dense test (|g_d| below the threshold), so E = E_d[P] is the dense RI-JK energy with an error of second order in the
   residual, the RI gradient is the gradient of that energy with the usual first-order error in the residual, and the
   surface is E_d(x): the selection can change the path to the fixed point, not the fixed point. Two polished runs
   with different selections differ by the convergence error only.

Measured sizes (urea3-water8, `boys`): the orbital gradient of the dense functional at the converged density of the
local SCF, i.e. |g| of the first dense build after the switch, is 7.1e-5 at tau 1e-6 and 6.3e-4 at tau 1e-5, where the
local SCF itself had reached 1.9e-7 (C32H66 at 1e-6: 8.4e-5). The tight test of a gradient run is 3e-7: the density of
the truncated exchange misses the dense test by a factor 200 to 2000.

### 11.2 (A) The error of the existing gradient against the dense RI-JK gradient

HF/def2-SVP, `-gradient -dump_gradient`, 24 threads, n = 1 per row, `CURCUMA_QM_RI_LOCALK_FORCE=1` (the "not worth it"
rule off) and, for the unpolished rows at tau 1e-5, `CURCUMA_QM_RI_LOCALK_GRAD_FORCE=1` (lifts the refusal; a measuring
switch only). Reference: the same binary without `-qm.ri_k_local`. "max|dg|": largest component of the difference of
the two dumped gradients (Eh/Angstrom, all 3 N components); energies from the dump files (17 digits). Largest gradient
component of the systems: 0.046-0.104 Eh/Angstrom (the geometries are not HF minima).

| system (atoms) | tau | orbitals | blocks kept % | no polish: E - E(dense) Eh | no polish: max\|dg\| | polish: E - E(dense) Eh | polish: max\|dg\| | iterations no polish / polish (dense) | dense iterations of the polish |
|---|---|---|---|---|---|---|---|---|---|
| urea3-water8 (48) | 1e-6 | pm | 94.7 | +9.26e-10 | 1.3e-08 | +6.4e-12 | 5.7e-09 | 16 / 19 (16) | 3 |
| urea3-water8 (48) | 1e-6 | boys | 88.9 | -5.38e-09 | 3.6e-08 | +4.1e-12 | 4.9e-09 | 16 / 19 (16) | 3 |
| urea3-water8 (48) | 1e-5 | pm | 79.3 | +8.29e-08 | 5.1e-07 | +8.6e-12 | 1.4e-08 | 16 / 20 (16) | 4 |
| urea3-water8 (48) | 1e-5 | boys | 69.1 | +6.16e-08 | 3.7e-07 | +7.7e-12 | 2.0e-08 | 16 / 20 (16) | 4 |
| PEO8 (58) | 1e-6 | pm | 95.1 | -8.28e-09 | 2.9e-08 | 0.0e+00 | 9.2e-09 | 16 / 19 (16) | 3 |
| PEO8 (58) | 1e-6 | boys | 89.9 | -5.75e-09 | 3.5e-08 | +4.5e-12 | 9.2e-09 | 16 / 19 (16) | 3 |
| PEO8 (58) | 1e-5 | pm | 82.5 | +4.29e-07 | **1.5e-06** | -5.5e-12 | 9.8e-09 | 16 / 22 (16) | 6 |
| PEO8 (58) | 1e-5 | boys | 71.7 | +3.39e-07 | 6.7e-07 | +7.7e-12 | 1.9e-08 | 16 / 20 (16) | 4 |
| (H2O)20 (60) | 1e-6 | pm | 90.5 | +7.23e-10 | 7.3e-09 | +2.3e-12 | 6.9e-09 | 14 / 17 (14) | 3 |
| (H2O)20 (60) | 1e-6 | boys | 85.5 | -2.32e-09 | 9.2e-09 | 0.0e+00 | 7.0e-09 | 14 / 17 (14) | 3 |
| (H2O)20 (60) | 1e-5 | pm | 67.1 | +1.03e-07 | 3.7e-07 | -4.5e-13 | 1.0e-08 | 14 / 18 (14) | 4 |
| (H2O)20 (60) | 1e-5 | boys | 60.5 | -3.73e-08 | 3.6e-07 | -4.5e-12 | 1.0e-08 | 14 / 18 (14) | 4 |
| C32H66 (98) | 1e-6 | pm | 56.7 | +1.40e-09 | 6.4e-09 | +1.1e-11 | 2.4e-09 | 14 / 17 (14) | 3 |
| C32H66 (98) | 1e-6 | boys | 44.0 | -1.18e-08 | 3.1e-08 | +9.1e-12 | 2.7e-09 | 14 / 17 (14) | 3 |
| C32H66 (98) | 1e-5 | pm | 39.0 | -1.90e-06 | **1.3e-06** | -1.4e-12 | 3.8e-09 | 14 / 19 (14) | 5 |
| C32H66 (98) | 1e-5 | boys | 29.4 | -2.13e-06 | 4.6e-07 | +1.2e-11 | 4.3e-09 | 14 / 19 (14) | 5 |
| aaa-bglc.conf76 (117) | 1e-6 | pm | 83.2 | +1.05e-08 | 7.4e-08 | +1.3e-11 | 1.8e-08 | 20 / 23 (20) | 3 |
| aaa-bglc.conf76 (117) | 1e-6 | boys | 71.0 | +8.23e-08 | 1.0e-07 | -2.0e-11 | 1.9e-08 | 20 / 24 (20) | 4 |
| aaa-bglc.conf76 (117) | 1e-5 | pm | 57.9 | +3.08e-06 | **4.5e-06** | -1.3e-11 | 2.2e-08 | 20 / 26 (20) | 6 |
| aaa-bglc.conf76 (117) | 1e-5 | boys | 44.6 | +4.86e-06 | **7.3e-06** | -3.8e-11 | 3.1e-08 | 20 / 26 (20) | 6 |

(Iterations: printed SCF iterations of the gradient run, tight test; "(dense)" = the run without the switch; the
polished count is the unpolished one plus the dense iterations of the last column. The run without
polish has the iteration count of the dense run in all 20 rows. Raw: `campA.out`.)

Reading:

- **tau 1e-6, no polish**: max|dg| 6.4e-9 to 1.0e-7 Eh/Angstrom, K5 (1e-6) met on the five systems with a margin of 10
  or more. The largest values are those of the largest system.
- **tau 1e-5, no polish**: 3.6e-7 to 7.3e-6; four of ten rows are above 1e-6. The error grows by a factor 10 to 200
  for a factor 10 in tau (per system and localisation: 39, 10, 53, 19, 51, 39, 203, 15, 61, 71), i.e. faster than
  linearly, as the energy error does. It also grows with the system: aaa-bglc is the worst row at both thresholds.
- The energy error of these runs reproduces sections 3 and 10 (C32H66 +1.40e-9 / -1.18e-8, aaa-bglc +1.05e-8 /
  +8.23e-8, to the printed digit).
- **Polish**: |dE| <= 3.8e-11 Eh, max|dg| 2.4e-9 to 3.1e-8 Eh/Angstrom, independent of tau and of the localisation
  within a factor 3. That is the spread between two dense SCFs converged to the same tight test on different paths
  (the finite-difference control of 11.4 has 6.6e-9 for the dense run itself; gradient threshold 3e-7).

### 11.3 (A) Why the finite-difference gate fails at tau 1e-5

urea3-water8, tau 1e-5, `pm` (the failing row of section 5), the same three coordinates, four-point difference with
h = 1e-3 Angstrom of the energies of displaced gradient runs. "4th difference": E(-2h) - 4 E(-h) + 6 E(0) - 4 E(h) +
E(2h), which is h^4 E'''' (below 1e-12 Eh here) on a smooth surface: it measures roughness without reference to any
gradient.

| displaced runs | coordinate (atom, x) | analytic - FD Eh/Angstrom | 4th difference Eh |
|---|---|---|---|
| dense RI-JK (control) | 1 / 17 / 33 | -6.3e-09 / -6.6e-09 / +5.7e-10 | -1.9e-11 / +1.6e-11 / -4.6e-13 |
| local, each run selects (P3 protocol) | 1 / 17 / 33 | +3.4e-08 / **+1.50e-06** / +1.1e-08 | -3.0e-10 / **+7.0e-09** / +4.6e-11 |
| local, selection and reference orbitals of the central run | 1 / 17 / 33 | -1.3e-08 / +4.2e-08 / +3.1e-09 | +3.4e-11 / +6.1e-11 / +4.4e-11 |
| local + polish | 1 / 17 / 33 | -3.6e-10 / -5.5e-10 / +4.3e-09 | +9.1e-11 / +2.3e-11 / +1.0e-11 |

The third row uses a debug hook written for this test: `CURCUMA_QM_RI_LOCALK_REF=write:<file>` stores the reference
orbitals W and the block maxima of the selection build, `read:<file>` takes both from the file (W = the Loewdin
projection of the stored orbitals on the occupied space of the run's own second density, selection = the stored one).
All displaced runs then share one truncated functional that depends smoothly on the geometry.

Evidence that the steps of the selection are the cause:

1. P3's number is reproduced (1.50e-6 at atom 17, x) and the roughness measure there is 7.0e-9 Eh, 400 times the
   dense control. With the selection held fixed both fall to the level of the smooth runs (4.2e-8, 6.1e-11).
2. The selections of the four displaced runs were written out and compared with the central one (35200 blocks, 27916
   kept): 3, 1, 1 and 2 blocks change membership at -2h, -h, +h, +2h, every one of them with a block maximum between
   0.9949e-5 and 1.0049e-5, i.e. within 0.7 % of tau; the kept counts are 27919, 27917, 27917, 27918.
3. The energies of the re-selecting and of the fixed-selection displaced runs differ by -3.73e-9, -2.68e-9, -6.3e-11
   and -3.0e-10 Eh at -2h, -h, +h, +2h. Put into the four-point formula these differences give 1.46e-6 Eh/Angstrom,
   which is the difference of the two deviations (1.50e-6 - 4.2e-8). Nothing is left for another cause.

So a step of 3e-9 Eh (2e-12 of the energy, a fraction of the 8.3e-8 Eh truncation error of this run) is what fails the
gate with h = 1e-3 Angstrom; the "about 2e-9 Eh would do" of section 5 was right. Two consequences:

- The analytic value of the unpolished run is closer to the slope of its own fixed-selection surface (4.2e-8) than to
  the dense gradient (5.1e-7 over all components at this tau). Neither is the user-facing target; the target is the
  dense RI-JK gradient, and against that the unpolished gradient at 1e-5 fails on its own (11.2).
- A finite-difference gate on the re-selecting surface cannot be met by any analytic gradient at a tau where blocks
  cross the threshold within the displacement; whether one does is a matter of the coordinate (C32H66, `boys`, tau
  1e-5, two coordinates: 6.6e-9 and 1.7e-8 in this campaign, where P3 had 5.1e-7 with `pm`).

### 11.4 (B) The dense polish: what was built, and the finite-difference gate of the polished surface

`-qm.ri_k_polish true` (registry module `qm`, method catalog group of the RI parameters; `QMEngine::riLocalKApprox`,
`riLocalKStartPolish`, `riLocalKAccepted` in `qm_ri.cpp`, four lines in `runSCF`). It follows the pattern of the mixed-
precision RI (`riLowPrecision`):

- A J/K build that ran the local kernel marks the iteration as approximate: the verified stop and the convergence
  branch of `runSCF` do not accept it, and its Fock matrix is tagged in the DIIS store like an incremental one.
- When the convergence test is met on such an iteration, the RI builder is told to stop using the selection
  (`setLocalKAllow(false)`), the tagged Fock matrices leave the DIIS subspace and the energy of the previous iteration is
  forgotten (the energy with K~ is not comparable). The loop goes on with the unchanged dense kernel until the same
  test holds. The final build of the SCF and every later build of this geometry (a tight continuation, the gradient)
  are dense; a new geometry starts with local builds again.
- An SCF that is accepted on a dense build without a switch (the "not worth it" rule, refused local builds) is
  unaffected: its result was dense already.
- The gradient then runs the ordinary RI gradient code on a dense-converged density: no warning, no refusal.

One variable per run for the two choices in this (urea3-water8, `boys`, gradient runs, n = 1; dense run: 16
iterations; "dense iterations" after the switch, to which the final build adds one):

| variant | tau 1e-6: iterations / dense iterations | tau 1e-5 |
|---|---|---|
| **switch at convergence, DIIS restarted (built)** | 19 / 3 | 20 / 4 |
| the Fock matrices of the local builds stay in the DIIS subspace | 28 / 12 | 29 / 13 |
| energy of the previous iteration kept | 19 / 3 | 20 / 4 |
| switch as soon as the local \|g\| < 1e-4, DIIS restarted | 17 / 6 | 18 / 7 |
| switch as soon as the local \|g\| < 1e-3, DIIS restarted | 17 / 8 | 17 / 8 |
| switch at \|g\| < 1e-4 / 1e-3, DIIS kept | 16 / 5, 16 / 7 | 20 / 9, 17 / 8 |

An early switch saves cheap local iterations and costs dense ones; keeping the old Fock matrices costs most (they
differ from the dense ones by dK and the extrapolation carries that along). C32H66 at 1e-6: 17 / 3 with the built
variant, 27 / 13 with the subspace kept. The experiment switches were removed from the code.

**Finite-difference gate of the assembled surface with the polish** (root CLAUDE.md; `-dump_gradient` against the
four-point difference of the energies of displaced runs, each displaced run with its own selection and its own polish,
h = 1e-3 Angstrom, `CURCUMA_QM_RI_LOCALK_FORCE=1`, 24 threads, n = 1):

| system | tau | orbitals | blocks kept % | coordinates | max \|analytic - FD\| Eh/Angstrom | largest \|4th difference\| Eh | K5 limit 1e-6 |
|---|---|---|---|---|---|---|---|
| urea3-water8 | dense RI-JK (control) | - | - | 3 | 6.6e-09 | 1.9e-11 | control |
| urea3-water8 | 1e-5 | pm | 79.3 | 3 | 4.3e-09 | 9.1e-11 | met |
| urea3-water8 | 1e-5 | boys | 69.1 | 6 | 9.3e-09 | 1.1e-10 | met |
| urea3-water8 | 1e-4 | boys | 41.2 | 3 | 5.5e-09 | 4.2e-11 | met |
| PEO8 | 1e-5 | pm | 82.5 | 6 | 1.6e-08 | 1.0e-10 | met |
| C32H66 | 1e-5 | boys | 29.4 | 2 | 4.3e-09 | 7.4e-11 | met |

The gate is met in every row with a margin of 60 or more, at thresholds where it failed without the polish (1.5e-6
on the first system), and the deviations are those of the dense control. The energies of the polished displaced runs
equal those of the dense displaced runs to 3e-12 .. 8e-12 Eh (the four points of the failing coordinate). ctest:
`qm_ri_localk_fd_polish_uw` (tau 1e-5, `boys`, two coordinates).

### 11.5 (B) Cost of the polish

Whole `curcuma -sp` calls, HF/def2-SVP, `-threads 24`, final binary, no `CURCUMA_*` variable, `-qm.ri_k_loc boys`,
rounds of dense RI-JK / tau 1e-6 / tau 1e-6 + polish / tau 1e-5 / tau 1e-5 + polish; n = 3, the three walls and
their median; "load" = 1-minute average at the start (the tail of the run before; the busiest process at each start was the campaign script itself or below 2 % CPU). "J/K builds": number and summed time of all builds of the run.

**Energy-only runs** (verified stop, test |g| < 1e-5):

| system | variant | wall s (three rounds) | load at start | median s | against dense | printed iterations | J/K builds: number, s | dense iterations after the switch | E - E(dense) Eh |
|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 | dense RI-JK | 42.4, 42.6, 42.5 | 16.1, 22.2, 20.7 | 42.5 | 1.00 | 11 | 12, 33.3 | - | 0 |
| | tau 1e-6 | 35.0, 35.2, 35.0 | 19.9, 21.8, 21.4 | 35.0 | 0.82 | 11 | 12, 25.9 | - | -2.60e-08 |
| | tau 1e-6 + polish | 44.8, 44.8, 44.7 | 20.0, 21.2, 20.9 | 44.8 | **1.05** | 14 | 15, 35.1 | 2 | below 1e-10 |
| | tau 1e-5 | 28.7, 28.7, 28.8 | 19.9, 22.9, 20.7 | 28.7 | 0.68 | 11 | 12, 19.5 | - | -1.55e-07 |
| | tau 1e-5 + polish | 41.7, 41.6, 41.6 | 21.5, 23.3, 20.4 | 41.6 | 0.98 | 15 | 16, 31.9 | 3 | below 1e-10 |
| C64H130 | dense RI-JK | 116.3, 115.9, 116.0 | 22.2, 20.2, 20.7 | 116.0 | 1.00 | 10 | 11, 91.5 | - | 0 |
| | tau 1e-6 | 56.5, 56.4, 56.2 | 21.9, 24.3, 21.6 | 56.4 | 0.49 | 10 | 11, 31.7 | - | -1.52e-08 |
| | tau 1e-6 + polish | 82.9, 82.9, 82.9 | 21.6, 22.8, 18.5 | 82.9 | **0.71** | 13 | 14, 56.4 | 2 | below 1e-10 |
| | tau 1e-5 | 52.8, 52.6, 52.5 | 22.6, 21.6, 19.5 | 52.6 | 0.45 | 10 | 11, 28.0 | - | -5.89e-06 |
| | tau 1e-5 + polish | 88.5, 88.4, 88.2 | 19.4, 20.9, 19.5 | 88.4 | 0.76 | 14 | 15, 61.2 | 3 | below 1e-10 |

(The printed energies have 10 decimals: "below 1e-10" = the same digits as the dense run. The runs without polish
reproduce lever 2: 56.4 s and 35.1 s.)

- An energy-only polish costs three or four dense builds (the dense iterations after the switch plus the build on which
  the SCF is accepted): 26.5 s on C64H130 at tau 1e-6, 9.8 s on (H2O)40.
- **C64H130**: the polished run takes 82.9 s against 116.0 s dense (0.71) and 56.4 s unpolished; the exact
  integral-direct run of this system took 99.7-99.8 s in sections 4 and 10.3 (not repeated today), so the polished run
  would be at about 0.83 of it.
- **(H2O)40**: the polished run is **slower than the dense RI-JK** at tau 1e-6 (44.8 against 42.5 s) and equal at 1e-5:
  a local build is only 30 % cheaper there, and the dense builds of a run with the switch are slower than those of a
  default run (group order, section 1).
- The looser threshold does not pay with the polish: the local builds are cheaper, but the density is further from
  the dense one and the polish needs one more dense iteration (C64H130 88.4 against 82.9 s).

**Gradient runs** (`-gradient`, tight test |g| < 3e-7; no verified stop, every SCF ends with a final build):

| system | variant | wall s | median s | iterations | J/K builds: number, s | dense iterations after the switch | max\|g - g(dense)\| Eh/Angstrom |
|---|---|---|---|---|---|---|---|
| C32H66 (n = 3) | dense RI-JK | 41.5, 46.9, 40.5 | 41.5 | 14 | 15, 10.2 | - | 0 |
| | tau 1e-6, no polish (warned) | 37.2, 36.8, 38.3 | 37.2 | 14 | 15, 6.7 | - | 3.1e-08 |
| | tau 1e-6 + polish | 42.1, 39.5, 40.2 | 40.2 | 17 | 18, 9.0 | 3 | 2.7e-09 |
| | tau 1e-5 + polish | 39.8, 41.2, 42.4 | 41.2 | 19 | 20, 9.5 | 5 | 4.3e-09 |
| C64H130 (n = 1) | dense RI-JK | 381.8 | - | 14 | 15, 124.4 | - | 0 |
| | tau 1e-6, no polish (warned) | 299.8 | - | 14 | 15, 38.3 | - | 5.6e-08 |
| | tau 1e-6 + polish | 338.0 | - | 17 | 18, 69.8 | 3 | 3.2e-09 |
| | tau 1e-5 + polish | 370.6 | - | 19 | 20, 81.5 | 5 | 4.3e-09 |

- On C32H66 the SCF is a quarter of a gradient run (10 of 41 s) and the polish spends what the local builds saved
  (9.0-9.5 s of builds against 10.2 s dense): **no gain against the dense RI-JK**, equal within the scatter of the three
  rounds (the dense rounds span 40.5-46.9 s).
- On C64H130 (n = 1 per row, one round) the builds of the SCF take 124.4 s dense, 38.3 s without and 69.8 s with the
  polish at tau 1e-6; the whole gradient run 381.8, 299.8 and 338.0 s: **the polished run is 11 % faster than the dense
  RI-JK, the unpolished one 21 %**. At tau 1e-5 the polish needs five dense iterations and the run takes 370.6 s (3 %
  faster than dense): with the polish the tighter threshold is the faster one. The polished energies of these rows
  are within 2.2e-11 Eh of the dense run.
- A cheaper polish was considered and not built: after the switch, keep the local builds and add the correction
  K - K~ of the last dense build (the "corrected variant" of P2, the scheme of the mixed-precision RI), with dense builds
  only to form the correction and to verify. It would replace the three dense iterations at tau 1e-6 by two dense
  builds and about three more local ones. By the build times of C64H130 (8.3 s dense, 1.6 s local) that is about 3 s of
  the 70 s of SCF builds at tau 1e-6 (about 19 s of 81 s at 1e-5), and nothing on (H2O)40. An estimate from the iteration
  counts above, not a measurement; not worth a second state in the loop.

### 11.6 Gradient policy and (C) the gradient of the truncated functional

**Policy** (`QMEngine::riGradientForDensity`, replaces the decision of section 5):

| run | gradient |
|---|---|
| `-qm.ri_k_local true -qm.ri_k_polish true`, any `-qm.ri_k_tau` | the ordinary RI gradient of the dense RI-JK energy (the SCF was accepted on dense builds); no warning |
| `-qm.ri_k_local true`, no polish, tau <= 1e-6 | as before: the dense RI gradient at the density of the truncated exchange, with the warning (measured <= 1.0e-7 Eh/Angstrom from the dense RI-JK gradient, 11.2) |
| `-qm.ri_k_local true`, no polish, tau > 1e-6 | refused with an error that names `-qm.ri_k_polish true` (measured up to 7.3e-6 at tau 1e-5) |
| the "not worth it" rule ran every build dense | the ordinary RI gradient, as before |

No upper limit of tau is set for the polished gradient: the result does not depend on tau, only the number of dense
iterations does (urea3-water8, `boys`: 3 at 1e-6, 4 at 1e-5, 8 at 1e-4 with 41 % of the blocks kept; the gate holds
there too, 11.4). K4 does not apply to a polished run (its energy is the dense one).

**(C), not implemented.** A gradient of the reported energy of an unpolished run would need, beyond the dense RI
gradient: (i) the explicit derivative of the masked exchange, i.e. a block-selected variant of the exchange part of the
3-index and metric gradient densities (a second kernel next to `threeIndexGradient`); (ii) the derivative of the tracked
factor L = V M (M^T M)^-1/2 with M = V^T S W, which brings dS/dx in through an r x r Sylvester equation; (iii) a response
(Z-vector) equation, because by item 4 of 11.1 the converged density is not a stationary point of the truncated energy:
an iterative solve whose trial densities come without an orbital factor and would today be dense builds; (iv) a rule
for the reference orbitals W across geometries. Estimate: of the order of 1000 lines and two new kernels. And it would
not pass the gate either: the steps of 11.3 come from the per-geometry selection, not from the gradient. It is not a
small change, so it was not started; the polish closes the gap with 60 lines in the SCF loop.

### 11.7 (D) Optimisation smoke test

`curcuma -opt`, HF/def2-SVP, `-qm.ri jk`, default optimiser (`auto`), a fixed number of steps (`-opt.max_iterations`),
24 threads, `CURCUMA_QM_SCF_TRACE=1` (one line per SCF: iterations, start, local builds, polish), `boys`. PEO8 with
`CURCUMA_QM_RI_LOCALK_FORCE=1` (the rule would run it dense), C32H66 without. Neither run reaches a minimum: the start
geometries are far from the HF one (gradient norm 0.79 and 0.35 Eh/Bohr at the start, 0.058 and 0.046 at the end).
n = 1 per row.

| system | variant | gradient SCFs | SCF iterations per geometry | step energies against the dense run (printed to 1e-6 Eh) | final geometry: max coordinate difference to the dense run | wall s |
|---|---|---|---|---|---|---|
| PEO8, 8 steps | dense RI-JK | 10 | 16 14 14 13 12 13 11 12 12 11 | - | - | 133.7 |
| | tau 1e-6, no polish (warned) | 10 | the same | equal in all 8 steps | 0 (below the 1e-6 Angstrom of the file) | 145.4 |
| | tau 1e-6 + polish | 10 | 19 17 17 16 15 16 14 15 15 14 (+3 each) | equal in all 8 steps | 1e-6 Angstrom | 154.3 |
| | tau 1e-5 + polish | 10 | 20 18 18 17 16 18 16 17 18 16 (+4 to +6) | equal in all 8 steps | 1e-6 Angstrom | 152.6 |
| C32H66, 3 steps | dense RI-JK | 7 | 14 13 12 11 11 10 10 | - | - | 272.7 |
| | tau 1e-6, no polish (warned) | 7 | the same | equal in all 3 steps | 1e-6 Angstrom | 256.9 |
| | tau 1e-6 + polish | 7 | 17 16 15 14 14 13 13 (+3 each) | equal in all 3 steps | 0 | 279.4 |
| | tau 1e-5 + polish | 7 | 19 17 17 17 16 15 15 (+4 to +6) | equal in all 3 steps | 0 | 278.5 |

- **The trajectories of all three variants follow the dense run**: step energies equal to the printed digit (-1223.483465
  and -1249.370097 Eh at the last step), final coordinates within the last digit of the output file. A difference
  of one unit in that digit appears with and without the polish; it is rounding of the written file, not a measure
  of the variants.
- **First-step behaviour.** Every geometry is a new RI setup and a new selection. The SCF of a later geometry starts
  from the previous density (start "warm"), its first build is dense, the second is the selection build, the rest
  local: the trace shows the selection in every SCF and no SCF that converged before it. The iteration count of the
  unpolished run equals the dense one at every geometry; the polish adds 3 (tau 1e-6) or 4-6 (tau 1e-5) dense
  iterations at every geometry, also near the end: a warm start does not shorten it, because the local phase first
  moves the density to the fixed point of the truncated exchange.
- **A defect of repeated evaluations, seen in a discarded run**: when the optimiser evaluates the same geometry twice
  (the first attempt of this test, `-opt.optimizer lbfgs`, which aborted after one step with and without the switch),
  the dense run reconverges in 2 iterations and the unpolished local run in 7: the first two builds of the new setup
  are dense and the converged density of the truncated exchange is not converged for them. Costly, not wrong.
- **Time** (n = 1; the PEO8 rows are forced local builds on a molecule where they do not pay): C32H66 with the
  polish 2 % slower than the dense run, without it 6 % faster. The smoke test shows that the optimisation works, not
  that it is faster.
- Not done: an optimisation to convergence, a comparison of minima, MD.

### 11.8 Verification

- **Default unchanged**: printed SCF lines and `E_elec` of `-method hf -qm.ri jk` without the switch on (H2O)20, C16H34
  and C8H18 have the same md5 in the final binary and in the binary of `c2313afa` built in the same tree (`9733da46...`,
  `3235edad...`, `01abc2ef...`: the values of section 10.6), and the `-dump_gradient` files of the three are identical
  byte for byte (`ident.out`). ctest `qm_ri_localk_default_*` checks no flag == `-qm.ri_k_local false`. A run with
  `-qm.ri_k_local true` and no polish takes no new branch (`riLocalKApprox` is false without `-qm.ri_k_polish`); its
  energies in 11.2 and 11.5 reproduce sections 3, 10 and the lever-2 timings to the printed digit.
- `ctest -L qm_ri_localk`: 26 cases, the 21 of lever 1 and `qm_ri_localk_polish_peo8`, `qm_ri_localk_polish_boys_uw`,
  `qm_ri_localk_polish_b3lyp_peo8` (polished energy within 1e-9 Eh and gradient within 2e-7 Eh/Angstrom of the dense
  RI-JK at tau 1e-5, no gradient warning), `qm_ri_localk_fd_polish_uw` (the finite-difference gate at tau 1e-5 with the
  polish, limit 1e-6), `qm_ri_localk_repeat_polish_peo8`; `qm_ri_localk_invalid` also checks that the gradient at tau
  1e-5 is returned with the polish and still refused without it, and that `-qm.ri_k_polish` without the switch warns.
- Registry and method catalog: `-help hf` lists `ri_k_polish`; `method_catalog_consistency` passes.
- `ctest -R "qm_ri|qm_uhf|qm_hf|method_catalog" -j8`: 230 of 230 passed, twice (once before the report line of the
  polish was reworded, once as part of the full run on the reworded code). Full `ctest -j8` on that code (CPU-only
  build in a directory named `release`, python of `~/.venvs/qmref`; 1656 tests run, the GPU cases skipped): 4 failed,
  none of them a QM test and all four known: `xtb_cpscf`, `gfnff_charge_groups`, `cli_deltaml_04_label_consistency` and
  `cli_confsearch_05_seed_cold_bias` (fails in CPU-only builds, sections 7 and 10.6). `cli_gfnff_06_eeq_solver_control`
  and `cli_gfnff_09_farfield_shortcut` passed; `hbond_energies_cuda` is not part of this build.
- The measured binary differs from the committed code in the wording of the polish report line (it contained "SCF
  iteration" and was counted as an iteration by the campaign scripts; the iteration columns above are corrected for
  that) and in two comments; after those edits the tree was rebuilt and `qm_ri_localk_invalid`,
  `qm_ri_localk_polish_boys_uw`, `qm_ri_localk_default_benzene` and `method_catalog_consistency` were repeated (passed).

### 11.9 Contradictions, not tested, raw data

Contradictions with P3 / lever 1 and with the task text of this lever:

1. **Section 5, column "analytic - analytic(tau 0)": 5.2e-8 (urea3-water8) and 6.5e-8 (PEO8) at tau 1e-5.** Those are
   the largest of three coordinates. Over all components the same runs differ from the dense gradient by 5.1e-7 and
   1.5e-6 (11.2). Section 5 concluded that "the gradient at tau = 1e-5 is closer to the dense RI gradient than to the
   slope of the surface it is reported with": true for the failing coordinate, not a statement about the gradient.
2. **Section 5 / 10.5: K5 "met at tau 1e-6".** Confirmed against the dense gradient too (<= 1.0e-7 on five systems), but
   the margin is 10, not the 60 of the three-coordinate finite-difference numbers, and the error grows with the system.
3. **Section 10.0: "tau = 1e-5 with Boys gives R = 0.76 on (H2O)40, but the gradient gate fails there."** With the
   polish the gate holds at 1e-5, but the polished (H2O)40 run takes 41.6 s against 42.5 s dense (11.5): tau 1e-5 with
   polish is not a way to K1 on the water cluster.
4. **Task text: the polish costs "usually 1-2 iterations".** Measured: 3-6 dense iterations in a gradient run (2-3 in
   an energy-only run) plus a dense final build. The density of the truncated exchange misses the dense test by a
   factor 200-2000 (11.1), and the DIIS subspace has to be restarted.
5. **Task text: "the error is dominated by the density difference".** Not separated from the orbital-energy part of
   the gradient (W uses the eigenvalues of F~); what is measured is the total against the dense gradient.
6. **Section 5: "a step of about 2e-9 Eh would do; not traced to a particular block".** Traced: 1-3 blocks per
   displaced run, steps up to 3.7e-9 Eh (11.3).

Not tested:

- Polish: systems other than those of 11.2 and 11.5 (no conjugated, charged or open-shell system, no element beyond
  H, C, N, O), def2-TZVP not at all, b3lyp only in ctest (`qm_ri_localk_polish_b3lyp_peo8`),
  `pm_mulliken`, `cholesky` and atom blocks not at all (the polish does not depend on the selection, only its cost
  does); level shift, `-qm.scf_mode plain` or `adiis` together with the polish; a second SCF after a polished one beyond
  the tight continuation of ctest.
- Gradient error without the polish: five systems, n = 1, HF only; no bound is claimed beyond them. The worst row is
  the largest system.
- The finite-difference gate with the polish: 14 coordinates of three systems (98 atoms at most).
- Optimisation: the smoke test of 11.7 only (8 and 3 steps, two molecules); no converged optimisation, no MD, no
  comparison of optimised minima.
- Timings: one machine, 24 threads, n = 3 for the energy-only runs and C32H66 gradient runs, n = 1 for the C64H130
  gradient row. The exact integral-direct runs were not repeated in this campaign.
- The fixed-selection hook `CURCUMA_QM_RI_LOCALK_REF` was used on one system (urea3-water8, three coordinates); it is
  an analysis tool without a ctest case.
- The corrected-polish idea of 11.5 and the gradient of the truncated functional (11.6) are estimates, not code.

Raw data: session scratchpad `.../scratchpad/l3/` (`campA.out`, `var_grad.out`, `fd.out`, `fd2.out`, `fd_selw.out`,
`timing.out`, `timing_c64grad.out`, `opt.out`, `opt2.out`, `ident.out`, `logs/`), not durable.

## 12. Default `boys` and kernel work on the local build (Nov 22, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -L qm_ri_localk`). Nothing here is ✅ TESTED. Same
> machine and build options as above, branch `feature/qm-ri-k1` on `b523a342`, `-threads 24` in every timed run, one
> heavy job at a time. Human production testing is pending.

### 12.1 Step 0: `-qm.ri_k_loc` defaults to `boys`

Decision of the operator after section 10: Boys orbitals are the default of `-qm.ri_k_loc`. The opt-in itself
(`-qm.ri_k_local`) and `-qm.ri_k_polish` stay `false`.

- **Changed**: the PARAM default (`qm_engine.h`), the member and `RIJK::Options` fallbacks (`qm_engine.h`, `qm_ri.h`,
  `qm_ri.cpp`), the "no effect without -qm.ri_k_local" test (it now warns for a value other than `boys`), help text,
  README, `qm_methods/CLAUDE.md`. The method catalog lists the parameter by name only (no default there).
- **Default path unchanged**: without `-qm.ri_k_local true` the printed SCF lines and `E_elec` of `-method hf -qm.ri jk`
  on (H2O)20, C16H34 and C8H18 have the same md5 in the binary of this change and in a build of `b523a342` of the same
  tree and options (`b4d112ee...`, `584ac14e...`, `98b38aaa...`; the pattern of this session is `SCF iter|E_elec|SCF
  converged`, so the hashes differ from those of 10.6 and 11.8; E_elec -3840.3398907391, -1642.7307197502,
  -691.8834000592 Eh). ctest `qm_ri_localk_default_*` checks no flag == `-qm.ri_k_local false`.
- **No cost without the switch**: the dipole matrices are computed in `QMEngine::ensureRI` only inside
  `if (m_ri_k_local && m_ri_mode == "jk")` and only when `RIJK::localKNeedsDipole()` (which needs the local-K tables,
  built only with the switch); checked in the code, and the three runs above take the same time in both binaries (3.5 /
  3.4 s, 1.4 / 1.5 s, 0.2 / 0.2 s, n = 1).
- **Refusals and the "not worth it" rule**: unchanged code. `qm_ri_localk_invalid` passes with the new default (open
  shell, `ri-mp2`, `b2plyp`, `-qm.ri j`/off, `-qm.ri_colcompact false`, bad values, the gradient above tau 1e-6, a pure
  functional warns; `-qm.ri_k_loc pm` without the switch now gives the "no effect" warning, `boys` no longer does).
- **Tests**: every `qm_ri_localk` case without `--loc` now runs Boys orbitals; the former Boys twins run the old
  default explicitly and are renamed (`qm_ri_localk_energy_pm_peo8`, `qm_ri_localk_repeat_pm_peo8`,
  `qm_ri_localk_fd_pm_uw`, `qm_ri_localk_polish_pm_uw`); 26 cases as before.
  `ctest -R "qm_ri|qm_uhf|qm_hf|method_catalog" -j8`: 230 of 230 passed.
- **Why `-qm.ri_k_polish` stays `false`** (numbers of 11.5, not re-measured): an energy-only polished run costs three or
  four dense builds; on (H2O)40 it is slower than the dense RI-JK (44.8 s against 42.5 s at tau 1e-6), on C64H130 it
  takes 82.9 s against 56.4 s unpolished and 116.0 s dense. The unpolished energy error at tau 1e-6 is <= 7.0e-10 Eh
  per atom (10.4) and the unpolished gradient within 1.0e-7 Eh/Angstrom of the dense one (11.2), inside K4 and K5.
  The polish is for gradients above tau 1e-6 or when the dense result itself is wanted.

### 12.2 Step 1: kernel work on the local build, result in short

- **(H2O)40 at tau 1e-6: R = 0.798 (31.7 s against 39.7 s exact, medians of n = 3 interleaved), from 0.884 with the code
  of `b523a342` in the same rounds. That is at the K1 limit of 0.8, not clearly below it**: the walls are measured to
  0.1 s, the three rounds give 0.789, 0.804 and 0.798. C64H130: R = 0.552 (55.0 s against 99.6 s; `b523a342` 0.566),
  not slower. A local build takes 1597 ms instead of 1941 ms on (H2O)40 (-17.7 %) and 1468 instead of 1627 ms on
  C64H130 (-9.8 %).
- **Every change is exact**: the kept blocks, the sums they enter and the printed energies are those of `b523a342`
  ((H2O)40 -10567.0531082999 Eh; C64H130 -8830.4646906673 / ...74 Eh, the last digit moves with the summation order);
  the selection, tau and K6 are untouched. +0 iterations and |dE| <= 7.0e-10 Eh per atom against the dense RI-JK on
  (H2O)40, C32H66, C64H130 and aaa-bglc.conf76; the finite-difference gate at tau 1e-6 holds on urea3-water8
  (1.9e-8 Eh/Angstrom) and PEO8 (3.4e-8), limit 1e-6 (12.7).
- **What paid** (12.4): the compact columns in tile order (the upper half of a block is then read in short contiguous
  pieces), L gathered once per block instead of once per sub-block, J summed while the rows are staged (the J pass over
  the whole tensor was 141 ms of a 1.92 s build), an in-place kernel for the block pairs whose common orbitals are not
  one run (the copy in front of the GEMM was 5.8 of 15.0 thread-s), tiles of J in the pair loop, a lower cost per
  sub-block. **What did not**: a staged copy (17 GB), panels of several groups (1.46 times the flops), prefetching, J
  right after the dot product, other batch and chunk sizes.
- **Memory**: peak RSS +0.21 to +0.31 GB on (H2O)40 (8.73-8.83 against 8.52 GB), +0.16 GB on C64H130 (13.91 against
  13.75 GB), +0.27 GB on aaa-bglc.conf76 (15.43 against 15.16 GB): 64 J slots on the stored columns, and the K and J
  slots now stay allocated between the builds of a selection.
- **Corrections of lever 1** (12.3, 12.9): the rank update was limited by the copy of the common columns, not by its
  24 x 24 result blocks; the staging cost of the upper triangle came from the storage ORDER, not from storing one
  triangle; 141 of the "150 ms for slot sum, J pass and output" were the J pass.
- **Not built** (12.9): aux atoms instead of aux groups (idea d); the two dense builds of a run with the switch
  (2 x 3.0-3.1 s on (H2O)40, in the group order with 2.34 staged elements per stored one against 1.96 in the default
  order) through the new X step.

### 12.3 Where the time of a local build went, and what the profile of lever 1 had wrong

Baseline = `b523a342` with `-qm.ri_k_loc boys`, (H2O)40, `CURCUMA_QM_RI_PROFILE=1`, thread seconds of the last local
build summed over 24 threads (n = 1 per row; the first run after a pause is 5-8 % faster in every phase, see 12.9):
g 1.54, staging 6.35, gather of L 4.60, X GEMM 13.08, copy into Z 1.03, rank update 15.04;
batch region 1775 ms of wall time, then 148 ms for the slot sum, the J pass and the output.

Three statements of section 10 were tested and do not hold as written (items 1-3); a fourth number is resolved (item 4):

1. **"Copying the common columns is not what limits the rank update" (10.1): wrong.** With a timer around the copies:
   5.8 of the 15.0 thread-s are the gather of the common columns of the two operands, the SYRK and GEMM calls themselves
   run at 886 GF/s. A micro benchmark of MKL `dgemm` on 24 x 24 results with k = 360 gives 1100 GF/s with all 24 threads
   busy: the small result blocks were never the problem, the copy in front of them was. (10.1 had replaced an
   element-wise copy by a run-wise one, saw 531 -> 539 GF/s and concluded that the copy does not matter; it only showed
   that the two copies cost the same.)
2. **"Staging the upper triangle reads rows that have left the cache; larger batches make it worse" (10.2, 10.7):
   half right.** The upper part is the expensive one (4.9 of 7.0 thread-s after the split of 12.4, lower part 1.8, zero
   fill 0.3), but a batch of one fit row (the row then fits the L2 cache of a P core) still needs 4.5 thread-s, and a
   software prefetch 4-32 pieces ahead brought 6.5 -> 6.1 only. With the sources replaced by a cache-resident dummy
   (a timing probe with wrong numbers) the upper part takes 0.7 thread-s: the cost is the position of the data, one
   short piece per later row at the distance of a whole row (46 000 pieces per fit row), not the copy and not the
   batch size.
3. **"The rank update is limited by its 24 x 24 result blocks" (10.7): not supported.** See item 1; tiling the pair loop
   so that both operands stay in the L2 cache changed nothing while the gather was there (540-570 GF/s with tiles of
   0.2-0.8 MB and without).
4. **"0.15 s for the slot sum, the J pass and the output" (2, 10.7) is nearly all J pass**: slot sum 5.9 ms, J pass
   140.8 ms, output 3.5 ms, plus 21.5 ms for allocating and zeroing the 64 K slots inside the batch region. The J pass
   reads the whole tensor (7.1 GB) once more at 50 GB/s.

### 12.4 What was built (one change per run, kept or dropped)

Thread seconds of one local build of (H2O)40 (24 threads, n = 1 per row unless stated, profile runs); "kept" = in the
committed code. Every kept change was checked against the plain reference of section 2 (`CURCUMA_QM_RI_LOCALK_CHECK=1`:
max|K~ - K_ref| <= 1.4e-14 on PEO8 with group and atom blocks, tau 0 and 1e-4) and leaves the printed energy of
(H2O)40 at -10567.0531082999 Eh.

| idea (task letter) | what | measured | kept |
|---|---|---|---|
| (a) staged copy of the selected part | not built: on (H2O)40 every (aux group, AO block) pair has a kept orbital (1.000 of the pairs, 119 orbitals each on average), so the copy would be the whole tensor with both triangles and the staging zeros: 2 x 1.20 x 7.08 GB = 17 GB | K6 allows 0.5 GB | no |
| (a') L gathered once per block instead of once per sub-block | the staged columns of the sub-blocks of a block are ordered so that every sub-block uses a prefix (sub-blocks sorted by column count, each takes the union of the ones before it); staging split into a lower part (stored runs) and a transposed upper part, two GEMMs per sub-block | gather of L 4.60 -> 2.75; staging 6.35 -> 6.95 (the split alone does not help, item 2 of 12.3); 1.20 staged per stored element as before | yes |
| (d) X flops: cost of a sub-block in the cut | 0.5 n -> 0.1 n (a sub-block no longer costs a gather): 131 -> 195 sub-blocks | X flops 5.19e11 -> 5.05e11, X GEMM 13.2 -> 12.4; 0.02 n the same; minimum of 2 rows per sub-block: GEMM rate 977 -> 879 GF/s, slower | 0.1 n |
| (d) aux atoms instead of aux groups | **not built, not measured** | - | - |
| upper pieces grouped by shell, loop over the fit rows inside | constant copy length per group | staging 6.98 -> 6.25 (the second run on a cooler machine: its X GEMM rate was 1055 instead of 976 GF/s, so part of this is the machine) | yes |
| software prefetch of the upper pieces | 4, 12, 32 pieces ahead (old layout) | staging 6.5 -> 6.1, dropped when the layout changed | no |
| **tile order of the compact columns** | the stored elements of a pair of atom groups are contiguous (`makeColCompactTables`, only for a setup with the switch); all sub-blocks of a block staged before its GEMMs | staging 6.25 -> 5.2 (upper part 3.87 -> 2.3, lower 2.1 -> 2.45, zero fill 0.27 -> 0.46); the dense builds of the run are unchanged (selection build 3003 against 3011 ms, C64H130 8518 against 8478 ms) | yes |
| (c) tiles of the pair loop, with the gather | tiles of 0.2 / 0.4 / 0.8 MB of kept X | rank update 543 / 546 / 560 GF/s against 539-570 without: nothing | no |
| (b) panels of several groups with padded orbital sets | not built: counted on the selection of (H2O)40, panels of 2 / 3 / 4 neighbouring groups execute 1.46 / 1.73 / 1.95 times the rank flops and still copy 0.71 / 0.56 / 0.45 of the columns | flops alone cost more than the copy saves | no |
| **(b') in-place pair kernel `lkPairUpdate`** | K[I, J] += Z_I[:, common] Z_J[:, common]^T from the columns as they lie: 12 x 4 tiles of the result in registers (AVX2 + FMA), common columns in slices of 64 | all pairs: rank update 15.0 -> 13.6 on (H2O)40, but 13.2 -> 14.0 on C64H130. Rule kept: the kernel only for pairs whose common orbitals are not one run in both lists (they would need the copy); (H2O)40 13.6, C64H130 13.2 | yes |
| (c) tiles of J in the pair loop, with the in-place kernel | none / 0.2 / 0.5 / 1 MB | 13.8 / 13.3 / 12.9 / 12.7 on (H2O)40; C64H130 13.0-13.2 with and without | 1 MB |
| J inside the batches, after the dot product | g_q, then J_slot += g_q B^q on the row just read | J pass 141 -> 2 ms, but g 1.35 -> 3.84 and rank update 13.3 -> 14.7 thread-s: slower in total | no |
| **J inside the lower staging loop** | every stored element is copied there exactly once; the K/J slot of a batch is taken at its start; blocks without a kept orbital add their rows directly | J pass 141 -> 2 ms of wall time; lower staging 2.45 -> 3.0-3.35 | yes |
| slots kept between builds, only the lower triangle zeroed | 64 K slots and 64 J slots allocated once per selection | slot zero 21.5-24.6 -> 9.7 ms ((H2O)40), 45 -> 21 ms (C64H130) | yes |
| (e) fit rows per X batch | 4 / 6 / 8 with the tile order; 2 against 4 before it | 4 / 6 / 8: gather of L 2.9 / 1.9 / 1.7, staging 5.2 / 5.7 / 6.7, local build 1758 / 1764 / 1853 ms; 2 against 4 (before the tile order): gather 3.9 against 2.9, staging 6.7 against 7.0, local build 1857 against 1757 ms | 4 |
| (e) chunk of the rank update | 1 / 2 / 3 / 4 fit rows (1, 2, 3, 4 MB of kept X) | rank update 18.1 / 15.1 / 13.6 / 14.5 | 3 MB |

Not a change of the kernel but of its report: the profile line now splits the staging (zero fill, lower part with J,
upper part) and names the slot zeroing.

### 12.5 The local build before and after

`CURCUMA_QM_RI_PROFILE=1`, last local build of a run, thread seconds summed over 24 threads, wall in ms; n = 1 per row
(the baseline row of (H2O)40 reproduces 10.7; the final rows were run after the campaign of 12.6). "tail" = slot sums,
J pass (baseline only) and output.

| system | binary | g | staging (zero fill / lower / upper) | gather L | X GEMM (flops, GF/s) | copy | rank update (GF/s) | slot zero ms | batch region ms | tail ms | kernel ms |
|---|---|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 | `b523a342` | 1.54 | 6.35 | 4.60 | 13.08 (5.19e11, 953) | 1.03 | 15.04 (539), of it 5.8 copy | 21.5 | 1775 | 148 | 1922 |
| (H2O)40 | final | 1.53 | 6.09 (0.47 / 3.24 with J / 2.38) | 2.92 | 13.07 (5.05e11, 927) | 0.92 | 12.75 (636) | 9.7 | 1577 | 12 | 1589 |
| C64H130 | `b523a342` | 3.42 | 6.62 | 1.13 | 7.32 (3.14e11, 1030) | 0.91 | 12.16 (445) | not measured | 1368 | 234 | 1602 |
| C64H130 | final | 3.68 (with the J of the unstaged blocks) | 7.11 (0.38 / 3.36 with J / 3.37) | 0.97 | 7.32 (3.03e11, 992) | 0.99 | 13.16 (411) | 21.3 | 1416 | 24 | 1440 |

(The slot zero of the (H2O)40 baseline row and the 5.8 thread-s of the copy are from separate runs with extra timers;
the copy timer of the baseline is not in the committed code.)

- (H2O)40: 344 ms less per kernel call: 136 ms in the tail (J pass), the rest in the batch region (gather of L -1.7,
  rank update -2.3, staging -0.3 thread-s although it now carries J; the two GEMMs of a sub-block run 3 % below the
  rate of the single one).
- C64H130: the batch region is 48 ms SLOWER (rank update +1.0 thread-s, staging +0.5 with J in it), the tail 210 ms
  shorter: the gain on the chain is the J pass alone. The rank update does not gain there: with the copy and a GEMM for
  every pair it took 12.9-13.2 thread-s in the new layout (2.6 of it copy), with the in-place kernel for every pair
  14.0, with the kept rule 13.2; why all three are above the 12.2 of `b523a342` was not traced.
- **Remaining thread seconds of a (H2O)40 build** (37.3 in total): X GEMM 13.1 (35 %), rank update 12.7 (34 %), staging
  6.1 (16 %), gather of L 2.9, g 1.5, copy 0.9. The X GEMMs run at the dgemm rate; the rank update at 636 GF/s against
  the 1100 GF/s of an isolated 24 x 24 x 360 dgemm with all threads busy.

### 12.6 Wall time, interleaved (K1)

Whole `curcuma -sp` runs, HF/def2-SVP, `-threads 24`, no `CURCUMA_*` variable, rounds of exact (final binary) / dense
RI-JK (final binary) / local with the binary of `b523a342` built in the same tree (`-qm.ri_k_loc boys`) / local with the
final binary (default = `boys`); n = 3, medians, R = wall / wall(exact). The busiest process at the start of every round
was below 2 % CPU; "load" = 1-minute average at the start (the tail of the run before).

| system | variant | wall s (three rounds) | load at start | median s | R | iterations | builds: average ms | local build ms | kept blocks / X / rank % | dE Eh (per atom) | peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 | exact | 40.2, 39.7, 39.7 | 8.2, 20.0, 21.0 | 39.7 | 1.000 | 12 | - | - | - | - | 1.2-1.3 |
| | dense RI-JK | 42.8, 42.7, 42.7 | 16.6, 18.7, 22.5 | 42.7 | 1.076 | 11 | 2788, 2781, 2785 | - | - | 0 | 8.34-8.36 |
| | local, `b523a342` | 35.0, 35.1, 35.1 | 19.0, 19.8, 22.4 | 35.1 | 0.884 | 11 | 2153, 2154, 2153 | 1940, 1943, 1941 | 59.6 / 32.7 / 40.5 | -2.60e-08 (2.2e-10) | 8.52 |
| | **local, final** | 31.7, 31.9, 31.7 | 19.7, 20.5, 21.8 | 31.7 | **0.798** | 11 | 1868, 1874, 1870 | 1594, 1600, 1598 | 59.6 / 31.8 / 40.5 | -2.60e-08 (2.2e-10) | 8.73-8.83 |
| C64H130 | exact | 98.7, 99.7, 99.6 | 17.8, 18.8, 21.2 | 99.6 | 1.000 | 10 | - | - | - | - | 2.4-2.5 |
| | dense RI-JK | 116.0, 116.1, 116.4 | 21.3, 22.9, 20.4 | 116.1 | 1.166 | 10 | 8332, 8329, 8338 | - | - | 0 | 13.65 |
| | local, `b523a342` | 56.5, 56.1, 56.4 | 22.1, 22.3, 23.6 | 56.4 | 0.566 | 10 | 2888, 2880, 2884 | 1632, 1624, 1627 | 20.2 / 16.0 / 5.1 | -1.52e-08 (7.8e-11) | 13.75 |
| | **local, final** | 55.0, 55.0, 55.3 | 20.2, 20.7, 22.7 | 55.0 | **0.552** | 10 | 2760, 2756, 2763 | 1469, 1466, 1469 | 20.2 / 15.4 / 5.1 | -1.53e-08 (7.9e-11) | 13.91 |

- **(H2O)40: R = 0.798.** The limit of K1 is 0.8; with walls to 0.1 s the ratio is known to about +-0.004 and the
  three rounds give 0.789 (the first exact run started on a machine at load 8 and took 40.2 s), 0.804 and 0.798. The
  statement is "at the limit", not "below it". Against the dense RI-JK the run takes 0.74 of the time.
- **C64H130: R = 0.552**, 1.4 s faster than before (0.566). The exact and dense numbers reproduce the earlier
  campaigns (39.9 / 99.8 s exact in 10.3, 42.5 / 116.0 s dense in 11.5).
- The X flops fall from 32.7 to 31.8 % ((H2O)40) and from 16.0 to 15.4 % (C64H130) by the lower sub-block cost; blocks,
  rank flops and energies are unchanged.
- Peak RSS: +0.21 to +0.31 GB and +0.16 GB against the local run before (K6: within 0.5 GB), +0.4 to +0.5 GB and
  +0.26 GB against the dense RI-JK.
- **Options that were NOT taken** (each would be a separate decision): tau 1e-5 gives 0.76 before this work (10.3) but
  its gradient is refused without the polish; `-qm.ri_k_select_iter 1` gave 0.88 against 0.92 on (H2O)40 and loses on
  C64H130 (10.3); K6 was not relaxed.

### 12.7 Accuracy, iterations and the finite-difference gate

Final binary, 24 threads, default `boys`, tau 1e-6, n = 1 per row ((H2O)40 and C64H130: the three rounds of 12.6
print the same digits). "dense" = the same binary without the switch.

| system | atoms | iterations (dense) | E - E(dense) Eh | per atom | blocks kept / X / rank % | local build ms (`b523a342`) | wall s local / dense |
|---|---|---|---|---|---|---|---|
| (H2O)40 | 120 | 11 (11) | -2.60e-08 | 2.2e-10 | 59.6 / 31.8 / 40.5 | 1597 (1941) | 31.7 / 42.7 |
| C32H66 | 98 | 10 (10) | -1.18e-08 | 1.2e-10 | 44.0 / 34.1 / 22.2 | 332 (402 in 10.4, not re-run) | 8.2 / 11.1 |
| C64H130 | 194 | 10 (10) | -1.53e-08 | 7.9e-11 | 20.2 / 15.4 / 5.1 | 1468 (1627) | 55.0 / 116.1 |
| aaa-bglc.conf76 | 117 | 14 (14) | +8.23e-08 | 7.0e-10 | 71.0 / 46.1 / 54.1 | 3785 (4079) | 79.6 / 83.6 |

- K3: +0 iterations on the four systems. K4: |dE| <= 7.0e-10 Eh per atom (limit 5e-7). The energy differences are those
  of lever 1 with Boys (10.3, 10.4) to the printed digit, as they must be for exact changes of the kernel; C64H130 moves
  by 1e-10 Eh in the last digit (-1.52e-08 before).
- aaa-bglc.conf76: the "not worth it" rule runs local builds, as with Boys before (its constants were not changed);
  the run with the `b523a342` binary took 83.3 s in the same session, the dense RI-JK 83.6 s, the final binary 79.6 s:
  the compact host-guest complex now gains 5 % against the dense RI-JK (n = 1).
- **Finite-difference gate (K5)**, the protocol of section 5 (`-dump_gradient` against the four-point difference of the
  energies of displaced gradient runs, h = 1e-3 Angstrom, each displaced run with its own selection,
  `CURCUMA_QM_RI_LOCALK_FORCE=1`), 24 threads, six coordinates each, tau 1e-6, `boys`:

  | system | blocks kept % | max \|analytic - FD\| Eh/Angstrom | lever 1 (10.5) | limit 1e-6 |
  |---|---|---|---|---|
  | urea3-water8 (48 atoms) | 88.9 | 1.93e-08 | 1.66e-08 | met |
  | PEO8 (58 atoms) | 89.9 | 3.37e-08 | 2.76e-08 | met |

  The deviations are of the size of lever 1; the six values per system are not identical to the earlier ones because
  the sums of the kernel are formed in another order (rounding at 1e-14 in K) and the difference quotient amplifies
  energy differences of 1e-11 Eh by 1e3.

### 12.8 Verification

- **Default unchanged**: the printed SCF lines and `E_elec` of `-method hf -qm.ri jk` without the switch on (H2O)20,
  C16H34 and C8H18 have the same md5 in the final binary and in the build of `b523a342` (`b4d112ee...`, `584ac14e...`,
  `98b38aaa...`, as in 12.1). The tile order is taken only when `makeColCompactTables` is called with the atom groups,
  which `setup()` does only with `-qm.ri_k_local true`; the default call builds the same tables as before (the
  unchanged loop, now in the `!shell_unit` branch).
- **Kernel against the plain reference** (`CURCUMA_QM_RI_LOCALK_CHECK=1`, section 2: dense X of every fit row, unselected
  blocks set to zero, X X^T summed; an implementation independent of the kernel): PEO8, group and atom blocks, tau 0
  and 1e-4: max|K~ - K_ref| 1.2e-14 .. 1.4e-14 (max|K| 9.8), max|g - g_dense| 7.3e-14. New in the check: J on the stored
  columns against sum_Q g_Q B^Q in one plain loop: max|J - J_ref| 2.3e-13 at max|J| 45.6 (PEO8, tau 1e-4, 56 % of the
  blocks dropped). The J of blocks that are not staged (no kept orbital for the aux group) needs a selection in which
  such blocks exist: at tau 1e-6 neither (H2O)40 nor C32H66 has one (every (aux group, AO block) pair keeps an orbital;
  counted on the block maxima), PEO8 has 0.2 % at tau 1e-4 and 11 % at 1e-3, C32H66 29 % at 1e-3. Checked there:
  C32H66 at tau 1e-3 max|J - J_ref| 1.8e-13 (max|J| 32.1), max|K~ - K_ref| 1.3e-14.
- **ctest**: `qm_ri_localk` has 28 cases: the 26 of 12.1, `qm_ri_localk_select_uw` (urea3-water8, tau 1e-5: a 3D
  cluster, where the in-place pair kernel runs) and `qm_ri_localk_select_t3_peo8` (tau 1e-3, for the J of blocks that
  are not staged; added after the full run below and run on its own: passed); `keepall` and `select` cases now also require max|J - J_ref| <= 1e-10.
  The existing `repeat` (two runs at 4 threads print identical SCF lines) and `threads` cases (1, 3, 8 against 4 threads,
  |dE| <= 1e-9 Eh) cover the new slot order. Full `ctest -j8` on the final code (CPU-only build in a directory named
  `release`, python of `~/.venvs/qmref`; 1657 tests run, 3 disabled): 4 failed, none of them a QM test and all four
  known: `xtb_cpscf`, `gfnff_charge_groups`, `cli_deltaml_04_label_consistency` and `cli_confsearch_05_seed_cold_bias`
  (fails in CPU-only builds, sections 7, 10.6, 11.8). `cli_gfnff_06_eeq_solver_control` and
  `cli_gfnff_09_farfield_shortcut` passed; `hbond_energies_cuda` is not part of this build. Within that run the subset
  `qm_ri|qm_uhf|qm_hf|method_catalog`: 231 of 231 passed (27 `qm_ri_localk`).
- The binary of the timing campaign is the binary of the test run (same md5); the committed code differs from it in one
  comment of `qm_ri.cpp` (the batch-size numbers), after which the tree was rebuilt and `ctest -L qm_ri_localk` repeated
  (27 of 27 passed, then the 28th case alone).

### 12.9 Contradictions, not tested, raw data

Contradictions with earlier sections and with the task text of this step:

1. **10.1: "this copy is not what limits the rate" (rank update).** Wrong: 5.8 of 15.0 thread-s were the copy (12.3).
2. **10.7, table row "rank-update rate: result blocks of 24 x 24 with 200-column operands".** Not the cause: MKL runs
   that shape at 1100 GF/s. The remaining distance to that rate (636 GF/s now) was not traced.
3. **10.7: "staging + gather are the price of the layout that K6 asked for" and "caching the gathered L would cost 70
   MB per thread".** The gather is halved without any cache (one gather per block, prefix-ordered columns), and the
   cost of the upper triangle came from the order of the stored columns, not from storing one triangle: tile order
   removes most of it at no memory.
4. **10.7: "R = 0.8 needs a local build of 1.46 s".** With the setup of lever 2 (1.6 s shorter) R = 0.798 is reached at
   1.60 s per local build.
5. **10.7: "No single item closes the gap ... kernel work whose rate is not known".** The sum of the items of 12.4 did,
   to the limit and not beyond it.
6. **Sections 2 and 10.7: "0.15 s in the slot sum, the J pass and the output, as the dense build does".** 141 ms of it
   were the J pass; the dense kernel still has that pass (not changed here: default path).
7. **Task text, idea (b): "atom-level flops with group-size panels".** Counted on the selection of (H2O)40: padding the
   orbital sets of 2-4 neighbouring groups to a common panel costs 1.46-1.95 times the rank flops (the orbital sets of
   neighbouring molecules differ more than the model assumed). What paid instead is dropping the copy.
8. **Task text, idea (a): "the selected fraction is ~33 % of X flops, a staged copy of the kept blocks may fit".** The
   staged rows do not depend on the orbital selection: every (aux group, AO block) pair of (H2O)40 has a kept orbital.
9. **10.4: aaa-bglc.conf76 "gains nothing against the dense RI-JK (86.6 against 86.8 s)".** Now 79.6 against 83.6 s (n = 1).

Not tested:

- **The plain-loop variant of `lkPairUpdate`** (builds without AVX2 and FMA): compiled out on this machine, never run.
- Any CPU, BLAS or thread count other than this machine at 24 threads for the timings. The constants (sub-block cost
  0.1 n, slices of 64 columns, tiles of 1 MB, 3 MB chunks, batches of 4 rows) were chosen on (H2O)40 and checked on
  C64H130 only; the two factors of the "not worth it" rule (0.55 and 0.63, section 1) were NOT re-measured although
  the kernel rates changed (the X step now reaches 527 GF/s all-in against 497, the rank update 636 against 539 on
  (H2O)40): the rule is now conservative, it may send a system to the dense kernel that would gain.
- def2-TZVP and any basis with larger groups (the in-place kernel was run on blocks of 5, 14, 24 and 29 functions).
- Aux atoms instead of aux groups (idea d): not built. The dense builds of a run with the switch through the new X
  step: not built (estimate from the flop counts, not a measurement: 0.3 s per dense build on (H2O)40).
- b3lyp timings; `pm`, `pm_mulliken`, `cholesky` and atom blocks were only run in ctest (correctness), not timed.
- Timings n = 3 for the two systems of 12.6, n = 1 for every row of 12.4, 12.5 and 12.7. The first run after a pause is
  5-8 % faster in every phase (frequency), which is as large as several of the single steps of 12.4: the steps were
  judged by their phase (thread seconds of the changed phase against the unchanged ones of the same run), the sum by
  the interleaved campaign of 12.6.
- Gradient and optimisation behaviour beyond the finite-difference gate of 12.7 (the gradient code is unchanged; it
  reads the tensor through `tensorRows()`/`unpackRow()`, which do not depend on the column order).

Raw data: session scratchpad `.../scratchpad/k1/` (`camp_w40.out`, `camp_c64.out`, `post.out`, `fd_uw.out`, `fd_peo8.out`,
`ident.out`, `ident_final.out`, `logs/`), not durable.

## 13. The dense builds of a run with the switch through the staged X step (Nov 23, 2026)

> 🤖 AI-generated code and measurements, ⚙️ machine-tested (`ctest -L qm_ri_localk`). Nothing here is ✅ TESTED. Same
> machine and build options as above, branch `feature/qm-ri-k2` on `b30ef623`, `-threads 24` in every timed run, one
> heavy job at a time. Human production testing is pending.

### 13.1 Result in short

- **What**: a run with `-qm.ri_k_local true` makes two dense builds (iteration 1 and the selection build of iteration
  2). They ran `buildStoredBlocked` on a tensor stored in the group order. They now run `RIJK::localKDense`: the X step
  of the local kernel (row sub-blocks, tile order, J summed while the rows are staged) with every orbital kept, and the
  unchanged dense rank update (`rankUpdateBlocked`). Exact: nothing is selected. The same function serves every other
  dense build of such a setup (`-qm.ri_k_polish`, the "not worth it" rule, builds without an orbital factor).
- **Gain per dense build** (same binary, `CURCUMA_QM_RI_LOCALK_DENSE=blocked` against default, n = 1 per row, 13.3):
  (H2O)40 3100 -> 2537 ms (-0.56 s), aaa-bglc.conf76 4837 -> 4305 ms (-0.53 s), C64H130 8321 -> 8140 ms (-0.18 s). The
  estimate of 12.9 was 0.3 s on (H2O)40.
- **Whole runs, interleaved n = 3 (13.4)**: (H2O)40 31.6 -> 30.5 s (R = 0.794 -> **0.766** against 39.8 s exact);
  C64H130 54.9 -> 54.5 s (R = 0.551 -> **0.547** against 99.7 s). The gain on the chain is 0.4 s of 55 s: real in all
  three rounds (0.5, 0.3, 0.3 s) and small.
- **Why the chain gains little**: two thirds of its dense build are rank update (n (n + 1) r flops per fit row, untouched
  here), and the band kernel was already near its stored elements there (1.39 executed per useful flop against 2.25 on
  (H2O)40).
- **Unchanged**: selection, kept blocks, tau, the local kernel's sums (its staging loops moved into one function,
  `LocalK::stageBlock`, shared with the dense build; local build 1592 against 1594 ms on (H2O)40, medians of the
  campaign). Printed energies of the four systems as in 12.7. Without the switch nothing changes (13.6).
- **Memory**: peak RSS (H2O)40 8.66-8.69 GB (before 8.66-8.70), C64H130 14.05 GB (before 13.90, +0.15 GB: Y of four
  instead of two fit rows per thread), aaa-bglc.conf76 15.31 GB (before 15.40, n = 1). K6 (+0.5 GB) holds; against
  `b523a342` (12.2) C64H130 is now at +0.30 GB.
- **Not changed, and now off its stated meaning**: the "not worth it" rule still compares the local build with the
  band kernel (13.5).

### 13.2 What was built

`RIJK::localKDense(P, V, npos, J, K, rec)` in `qm_ri.cpp` section 4g; `RIJK::localKDenseUsed()` decides: a setup with the
switch, the column-compact tensor, `-qm.ri_schedule dynamic` (default). `-qm.ri_schedule static` and
`CURCUMA_QM_RI_LOCALK_DENSE=blocked` (diagnostic) keep `buildStoredBlocked`.

    per batch of nq fit rows (nq = max(4, rule of buildStoredBlocked)), slot b mod 64 taken at its start:
      g_q = B^q . w                       on the stored columns (w from P, as the local kernel)
      per AO row block I, c fit rows at a time:
        LocalK::stageBlock                lower parts (with J_slot += g_q B^q) and upper parts of all sub-blocks of I
        per sub-block s:  T = Slo^T Vlo[0 : kcLo] + Sup Vup[0 : kcUp]      (two GEMMs, all r orbitals)
        T -> rows of Y (cnt n x r)
      [selection build: LocalK::record on Y]
      rankUpdateBlocked(Y) into the K slot  (SYRK + GEMM panels, -qm.ri_rank_tile, signs by npos as before)
    K, J = slots summed in slot order

- **V in staged order once per build.** The rows of V that a block multiplies (lower and upper part, in the order of
  the staged positions) do not depend on the batch. They are gathered once per build into one array shared by the
  threads (at most nb n r doubles; 7 ms on (H2O)40); a part that is one run of kernel rows is read from V in place.
- **Slots**: the 64 K slots and 64 J slots of the local builds (`LocalK::Kt`, `Jt`), so the dense build allocates no
  K slots of its own. K and J do not depend on the thread count for equal inputs (as both kernels before).
- **g**: from the stored columns and P; `buildStoredBlocked` takes it from X and V. Both are Tr(B^Q P).
- **Not bitwise `buildStoredBlocked`**: other summation order in X and J. With `CURCUMA_QM_RI_LOCALK_CHECK=1` the first
  staged build of a setup is compared with `buildStoredBlocked` on the same factor (line `QM RI local-K dense check`),
  and once more with the second half of the columns taken as negative, P' = V+ V+^T - V- V-^T (line `..., signed
  factor`): no SCF of the tests makes a build with negative columns, so the check makes one up.
- **Statistics line** (verbosity 2): "`N dense build(s) through the staged X step, T ms each`".

### 13.3 One dense build before and after, and the steps

`CURCUMA_QM_RI_PROFILE=1`, thread seconds summed over 24 threads, wall of one build in ms, n = 1 per row. "blocked" =
the final binary with `CURCUMA_QM_RI_LOCALK_DENSE=blocked` (the kernel of `b30ef623`), "staged" = default.

| system (n, r) | kernel | staging | X GEMM (GF/s) | copy T -> Y | g | rank update (GF/s) | J pass + output ms | build ms |
|---|---|---|---|---|---|---|---|---|
| (H2O)40 (960, 200) | blocked | 2.36 | 43.72 (872 executed, 388 useful) | - | 0.33 | 23.53 (851) | 145 | 3100 |
| | staged | 6.61 (zero 0.48, lower with J 3.45, upper 2.68) | 22.28 (883) | 2.44 | 1.93 | 25.86 (774) | 13 | 2537 |
| aaa-bglc.conf76 (1080, 205) | blocked | 5.57 | 64.53 (860 executed, 509 useful) | - | 0.81 | 37.65 (803) | 264 | 4837 |
| | staged | 14.49 | 41.14 (863) | 3.64 | 3.85 | 37.71 (802) | 17 | 4305 |
| C64H130 (1546, 257) | blocked | 3.39 | 56.26 (838 executed, 603 useful) | - | 3.45 | 128.92 (817) | 222 | 8321 |
| | staged | 8.10 | 41.79 (850) | 7.49 | 3.02 | 132.23 (797) | 30 | 8140 |

- The X GEMMs execute 0.52 ((H2O)40), 0.64 (bglc) and 0.75 (C64H130) of the flops of the band kernel at the same
  rate; staging costs 2.4-2.8 times as much (it carries J and fills two triangles), the result is copied once more
  where several fit rows are staged at a time, and the J pass over the tensor is gone.
- **The rank update is 0-10 % slower in the staged build** ((H2O)40 25.9 against 23.5 thread-s, C64H130 132.2 against
  128.9, bglc equal), on the same Y and the same routine. Not traced. Fresh K slots per build instead of the kept ones
  change nothing (25.8, 25.6 against 24.8, 25.9 thread-s on (H2O)40, n = 2 each).

Steps, (H2O)40 unless stated, wall of one dense build (the blocked kernel in the same runs: 3100 ms; C64H130 8321 ms):

| step | what | measured | kept |
|---|---|---|---|
| 1 | port: X step of the local kernel with all orbitals, V gathered per batch and block, batches of 2 fit rows (the rule of `buildStoredBlocked`), `rankUpdateBlocked` | 2717 ms; thread-s: gather V 7.48, X GEMM 19.85, staging 7.45, copy 1.92, rank update 25.47 | superseded |
| 2 | V gathered once per build, shared | 2686 ms: gather 7.48 -> 0 thread-s (7 ms of wall), but X GEMM 19.85 -> 24.55 (the GEMM now reads V from memory that the thread did not just write) | yes |
| 3 | fit rows per batch | (H2O)40: 2 rows 2723 / 2727 ms, 4 rows 2485 / 2522, 6 rows 2548, 8 rows 2619; C64H130: 2 rows 8748 / 8702 ms (SLOWER than blocked), 4 rows 8131 / 8085 | 4 |
| - | fresh K slots per build (probe for the slower rank update) | no effect, see above | no |
| - | one GEMM per fit row straight into Y (no copy of T) | not built | - |

### 13.4 Wall time, interleaved

Whole `curcuma -sp` runs, HF/def2-SVP, `-threads 24`, no `CURCUMA_*` variable; rounds of exact (final binary) / dense
RI-JK (final binary) / local with the binary of `b30ef623` built in the same tree / local with the final binary;
n = 3, medians, R = wall / wall(exact). The busiest process at the start of every round was below 2 % CPU; "load" =
1-minute average at the start (the tail of the run before; the first exact run of (H2O)40 started at 15.0).

| system | variant | wall s (three rounds) | load at start | median s | R | iterations | builds: average ms | dense builds ms | local build ms | dE Eh (per atom) | peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| (H2O)40 | exact | 39.5, 39.9, 39.8 | 15.0, 20.2, 20.5 | 39.8 | 1.000 | 12 | - | - | - | - | 1.2-1.3 |
| | dense RI-JK | 42.8, 42.6, 42.7 | 19.4, 22.1, 22.1 | 42.7 | 1.073 | 11 | 2791, 2782, 2783 | - | - | 0 | 8.35-8.40 |
| | local, `b30ef623` | 31.6, 31.7, 31.6 | 21.7, 21.2, 22.8 | 31.6 | 0.794 | 11 | 1867, 1876, 1868 | selection build 3146 (round 1) | 1592, 1603, 1594 | -2.60e-08 (2.2e-10) | 8.66-8.70 |
| | **local, final** | 30.5, 30.4, 30.6 | 22.6, 21.1, 21.8 | 30.5 | **0.766** | 11 | 1768, 1770, 1774 | 2554 each, selection build 2603 (round 1) | 1590, 1592, 1597 | -2.60e-08 (2.2e-10) | 8.66-8.69 |
| C64H130 | exact | 99.9, 99.7, 99.6 | 21.4, 21.8, 21.8 | 99.7 | 1.000 | 10 | - | - | - | - | 2.4 |
| | dense RI-JK | 115.8, 115.9, 116.0 | 21.2, 21.8, 21.7 | 115.9 | 1.162 | 10 | 8297, 8317, 8303 | - | - | 0 | 13.65 |
| | local, `b30ef623` | 54.9, 55.0, 54.8 | 23.1, 23.5, 22.4 | 54.9 | 0.551 | 10 | 2753, 2754, 2754 | selection build 8490 (round 1) | 1459, 1465, 1464 | -1.53e-08 (7.9e-11) | 13.90-13.91 |
| | **local, final** | 54.4, 54.7, 54.5 | 22.3, 22.3, 22.1 | 54.5 | **0.547** | 10 | 2719, 2730, 2725 | 8260 each, selection build 8399 (round 1) | 1453, 1453, 1453 | -1.53e-08 (7.9e-11) | 14.05 |

("selection build" = the dense build plus the recording of the block maxima; "builds: average" over all J/K builds of
the run, 12 on (H2O)40 and 11 on C64H130, two of them dense.)

- (H2O)40: -1.1 s per run, the three rounds give 1.1, 1.3 and 1.0 s; R = 0.766 is below the K1 limit of 0.8 by more
  than the resolution (12.6 had 0.798; the `b30ef623` binary gives 0.794 in this session).
- C64H130: -0.4 s per run (0.5, 0.3, 0.3 s), 0.7 % of the run.
- The exact and dense numbers reproduce 12.6 (39.7 / 99.6 s exact, 42.7 / 116.1 s dense).

### 13.5 Accuracy, iterations, the finite-difference gate, the "not worth it" rule

Final binary, 24 threads, default `boys`, tau 1e-6, n = 1 per row ((H2O)40 and C64H130: the three rounds of 13.4 print
the same digits). "dense" = the same binary without the switch.

| system | atoms | iterations (dense) | E - E(dense) Eh | per atom | blocks kept / X / rank % | dense build ms staged (selection build before) | local build ms | wall s local / dense |
|---|---|---|---|---|---|---|---|---|
| (H2O)40 | 120 | 11 (11) | -2.60e-08 | 2.2e-10 | 59.6 / 31.8 / 40.5 | 2554 (3146) | 1592 | 30.5 / 42.7 |
| C32H66 | 98 | 10 (10) | -1.18e-08 | 1.2e-10 | 44.0 / 34.1 / 22.2 | 742 (not measured) | 329 | 8.2 / 11.1 |
| C64H130 | 194 | 10 (10) | -1.53e-08 | 7.9e-11 | 20.2 / 15.4 / 5.1 | 8260 (8490) | 1453 | 54.5 / 115.9 |
| aaa-bglc.conf76 | 117 | 14 (14) | +8.24e-08 | 7.0e-10 | 71.0 / 46.1 / 54.1 | 4393 (4870) | 3789 | 78.8 / 83.7 |

- +0 iterations on the four systems; |dE| <= 7.0e-10 Eh per atom (the task limit of this step: 1e-9; K4: 5e-7). The
  differences are those of 12.7 to the printed digit except aaa-bglc.conf76 (+8.24e-08 against +8.23e-08: the
  `b30ef623` binary prints -11323.1670594968, the final one ...4967 Eh).
- aaa-bglc.conf76 with the `b30ef623` binary in the same session: 79.8 s; final 78.8 s (n = 1).
- **Finite-difference gate** (protocol of section 5 and 12.7, 24 threads, six coordinates each, tau 1e-6, `boys`,
  `CURCUMA_QM_RI_LOCALK_FORCE=1`):

  | system | blocks kept % | max \|analytic - FD\| Eh/Angstrom | 12.7 | limit 1e-6 |
  |---|---|---|---|---|
  | urea3-water8 (48 atoms) | 88.9 | 1.81e-08 | 1.93e-08 | met |
  | PEO8 (58 atoms) | 89.9 | 3.32e-08 | 3.37e-08 | met |

- **The "not worth it" rule was NOT changed and no longer means what it says.** It sends a system to the dense kernel
  when (X flops / 0.55 + rank flops / 0.63) is not below 90 % of the flops of the BAND kernel. A run with the switch no
  longer executes the band kernel: its dense build takes 0.82 ((H2O)40), 0.89 (aaa-bglc.conf76) and 0.98 (C64H130) of
  the band kernel's time. aaa-bglc.conf76 is the system nearest to the limit that was run: local build 3789 ms against
  4393 ms for the staged dense build (0.86; against the band kernel 0.78). A system exactly at the limit of the rule
  would now run local builds that are about as slow as the dense ones, with the truncation and without a gain.
  Counted with the flop numbers of the three profiles, a rule against the staged dense build (staged X flops / 0.75 +
  rank flops, which reproduces the three measured ratios to 0.04) with the old factors 0.55 and 0.63 would send
  aaa-bglc.conf76 to the dense kernel although its local build is measurably faster: the two factors differ too much
  between systems (X 0.51-0.67, rank update 0.48-0.75 of the band kernel's rates in the three profiles) for a rule
  that tight. Changing which systems are truncated is a decision of the operator; nothing was changed.

### 13.6 Verification

- **Default unchanged**: the printed SCF lines and `E_elec` of `-method hf -qm.ri jk` without the switch on (H2O)20,
  C16H34 and C8H18 have the same md5 in the final binary and in the build of `b30ef623` (`b4d112ee...`, `584ac14e...`,
  `98b38aaa...`, pattern `SCF iter|E_elec|SCF converged`, the hashes of 12.1 and 12.8; E_elec -3840.3398907391,
  -1642.7307197502, -691.8834000592 Eh). `localKDense` is reached only with `m_lk`, which exists only in a setup with
  `-qm.ri_k_local true`; `buildStoredBlocked` itself was not edited.
- **Staged dense build against `buildStoredBlocked`** (`QM RI local-K dense check`, first dense build of the run):
  max|dK| 8.9e-16 (benzene) .. 1.4e-14 (PEO8, urea3-water8; max|K| 9.8), max|dJ| 2.8e-14 .. 3.1e-13 (max|J| 45.6). The
  `keepall` and `select` cases of `ctest -L qm_ri_localk` (7 cases: benzene, PEO8 group and atom blocks, urea3-water8)
  now require max|dK| <= 1e-12 and max|dJ| <= 1e-10 on that line and on the line of the signed factor (PEO8, r = 97,
  48 columns positive: max|dK| 1.1e-14 at max|K| 9.5, max|dJ| 3.0e-14 at max|J| 7.9).
- **Local kernel after the move of its staging loops**: `QM RI local-K check` on the same cases as 12.8 (max|K~ - K_ref|
  1.2e-14 on PEO8 at tau 1e-4), the printed energies of 13.5 and the local build times of 13.4.
- **Dense builds beyond the first two**: `-qm.ri_k_polish true -gradient` on urea3-water8 (tau 1e-5): 7 staged dense
  builds; ctest `polish` cases (energy within 1e-9 Eh and gradient within 2e-7 Eh/Angstrom of the dense RI-JK run, which
  uses `buildStoredBlocked`). `-qm.scf_mode plain` on PEO8 (densities without an orbital factor, 35 staged dense builds
  on the eigen-factor of the damped density, no local build): converged in 34 iterations to E_elec -3714.6770228354 Eh
  with the staged and with the blocked kernel.
- **ctest**: `ctest -L qm_ri_localk` 28 of 28 passed (the 28 cases of 12.8; no new case, 7 of them extended). Full
  `ctest -j8` on the final code (CPU-only build in a directory named `release`, python of `~/.venvs/qmref`; 1658 tests
  run, 3 disabled, GPU cases skipped): 4 failed, none of them a QM test and all four known: `xtb_cpscf`,
  `gfnff_charge_groups`, `cli_deltaml_04_label_consistency`, `cli_confsearch_05_seed_cold_bias` (12.8). Within that
  run the subset `qm_ri|qm_uhf|qm_hf|method_catalog`: 232 of 232 passed (28 `qm_ri_localk`); of the 1114 `qm_*` cases
  952 passed and 162 (GPU) were skipped.
- The binary of the timing campaign and of 13.5 differs from the committed code in comments of `qm_ri.cpp` and in the
  check block of `localKDense` (the signed-factor comparison was added after the campaign; it runs only with
  `CURCUMA_QM_RI_LOCALK_CHECK=1`). The tree was rebuilt for the ctest run; one (H2O)40 run of the rebuilt binary:
  30.2 s, -10567.0531082999 Eh, dense builds 2513 ms, local build 1573 ms (n = 1, load 7 at its start).

### 13.7 Contradictions, not tested, raw data

Contradictions with earlier sections and with the task text of this step:

1. **12.9 / task text: "0.3 s per dense build on (H2O)40 (estimate)".** Measured 0.55-0.56 s there, 0.53 s on
   aaa-bglc.conf76, 0.18-0.23 s on C64H130.
2. **12.2: "2.34 staged elements per stored one in the group order" for the dense builds.** That is the band kernel:
   2.25 executed per useful flop in this session's profile (872 / 388 GF/s). The sub-blocks stage 1.16 ((H2O)40), 1.08
   (aaa-bglc.conf76) and 1.05 (C64H130) per stored element; 12.4 gave 1.20 for (H2O)40 before the lower sub-block cost.
3. **Section 1: "The dense builds of such a run execute more zeros inside the band and are slower than in a default
   run (3.1-3.3 s against 2.8-2.9 s)".** No longer: 2.55 s on (H2O)40, below the 2.78 s of the default run's dense
   build; on C64H130 8.26 s against 8.30 s.
4. **Task text: "route them through the new X step, lkPairUpdate etc.".** Only the X step and the J summation are
   used. The rank update of a dense build has no selection to exploit (every pair of blocks shares every orbital), so
   `rankUpdateBlocked` on the dense Y stays; `lkPairUpdate` has nothing to do there.
5. **12.9: the two factors of the "not worth it" rule "make it conservative".** With the faster dense build the rule is
   permissive at its limit instead (13.5).

Not tested:

- **A density factor with negative columns** (npos < r) in `localKDense` inside a real calculation: no run of this
  step produced one (HF and b3lyp SCF, polish, gradient, plain mode). The path is covered only by the made-up factor
  of the check (13.6).
- `-qm.scf_mode plain` was compared by its printed energy only (staged against blocked kernel, one molecule).
- Any CPU, BLAS or thread count other than this machine at 24 threads for the timings; batch sizes other than 2, 4, 6,
  8 rows on (H2O)40 and 2, 4 on C64H130; def2-TZVP and larger bases (timing; ctest `qm_ri_localk_tzvp_glc` covers
  correctness on one molecule); atom blocks (`-qm.ri_k_blocks atom`) only in ctest, not timed.
- The slower rank update of the staged build (13.3) was not traced.
- The "not worth it" rule against the staged dense build (13.5): counted, not built.
- b3lyp timings. The scalar fallback of `lkPairUpdate` (12.9) is still untested.
- Timings n = 3 for 13.4, n = 1 or 2 for every row of 13.3 and 13.5.

Raw data: session scratchpad `.../scratchpad/k2/` (`camp_w40.out`, `camp_c64.out`, `post.out`, `fd_uw.out`,
`fd_peo8.out`, `ident.out`, `bglc.out`, `logs/`), not durable.
