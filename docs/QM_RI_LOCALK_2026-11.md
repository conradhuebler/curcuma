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
- Decision: **with -qm.ri_k_tau above 1e-6 the gradient is refused with an error** when local builds were used (it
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
