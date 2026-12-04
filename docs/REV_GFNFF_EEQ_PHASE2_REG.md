# rev-gfnff: smooth short-contact regularisation of the Phase-2 EEQ (`eeq_phase2_reg`, Dec 4, 2026)

🤖 AI-generated (Claude), ⚙️ machine-tested only. Opt-in, no default changed. Human production testing pending; nothing
here is TESTED or APPROVED. Branch `agent/eeq-phase2-reg` on `b43cc5ac`. Background: lever (a) of
[REV_GFNFF_H3O_COLLAPSE_2026-12-01.md](REV_GFNFF_H3O_COLLAPSE_2026-12-01.md) section 7.

## 0. Briefing (recommendation first)

**Recommendation:** keep `-gfnff.eeq_phase2_reg true` as a candidate for the revgfnff react preset; before a default,
the operator should decide on the two static side effects (ClF+ +3.9 kcal/mol, compressed H-F bonds in hf3 react MD)
and whether the GPU path needs the term on the device. Measured at `b43cc5ac` + this change, CPU, n per cell below:

| question | answer | basis (n) |
|---|---|---|
| removes the pole? | yes on the H3O+...H2O probe: switch off has an energy wiggle of -0.049 Eh and a 17.9 Eh/A gradient between 0.5975 and 0.6025 A plus 2 Phase-1 fallbacks; switch on is smooth (gnorm 0.88-0.90 Eh/A), E_reg 0.5-0.7 mEh there | 17-point scan |
| gradient consistent? | FD gate h = 1e-4 A: max 1.1e-7 Eh/A at H...H 0.70/0.65/0.60/0.55 A, 1.7e-7 at the two diagnosis frames (fresh topology) | 6 geometries, all coordinates |
| collapse rate, charged clusters | off 6/50 = 0.12 [0.045, 0.243], on 0/50 [0, 0.071], Fisher p = 0.027; h3o_w30 2000 K alone 5/20 vs 0/20 | 100 runs, 20 ps |
| normal dynamics | 55/60 neutral runs bitwise off == on; the 5 others contain a compressed H-F bond (0.79-0.81 A) or the nh3_h2o cell; no change of Tmax or <T> beyond chaos | 60 + 12 run pairs |
| static (GMTKN55, 2462 structures) | 2458 bitwise; 2 changed by 1e-12 kcal/mol (equal-charge pairs below the floor), 2 changed: DIPCS10/ch2o_2+ +0.18, G21IP/IP_79 (ClF+) +3.91 kcal/mol; only DIPCS10 and G21IP MAD move (both outside the 52 rule sets), Rule A/B unaffected | every structure |
| early warning | MD end line `EEQ Phase-2 rejected solves: N (...)`; at this HEAD only 1 of 6 collapses had a rejected solve before it (the collapses accept 2.4-7.1 e charges below the 10 e limit), so the count is a weak precursor | 50 charged off runs |
| cost | +0 to 6 % per MD step (h3o_w30 1.60 -> 1.70 ms, cl_w30 3.51 -> 3.38 ms, medians under parallel load) | 6-10 runs per arm |
| GPU | counted CPU fallback; the code was not compiled (no CUDA build in this session) | none |

## 1. Problem

The Phase-2 EEQ minimises E(q) = -chi.q + 1/2 q.A.q under per-fragment charge constraints, with
A_ii = gam_i + sqrt(2/pi)/sqrt(alp_i) and A_ij = erf(r/sqrt(alp_i + alp_j))/r. A charge transfer q_i = +d, q_j = -d
between two atoms has the curvature c_ij(r) = A_ii + A_jj - 2 A_ij(r). For r -> 0, A_ij -> 2/sqrt(pi)/sqrt(alp_i + alp_j),
so c_ij(0) < 0 wherever the EEQ hardness is small or negative: H-H 2 gam_H = -0.90, O-H -0.33, F-H -0.35, C-H -0.32
Eh/e^2 (base parameters). Between the bonded distance and r = 0 the constrained matrix therefore passes through a
singular point: the charges of the pair diverge, the plausibility rule (max |q| > max(10, 5 max |q_P1|)) switches to
Phase-1 charges with an energy jump, or accepts charges of +-7 e and a pair force of tens of Eh/A. xtb 6.x `--gfnff`
has the same pole (TODO.md, REV_GFNFF_CN_ZERO_GUARD_2026-11-20.md).

Values of c_ij at normal geometries (base parameters, no dgam/alpha charge corrections): H-H 0.74 A 0.43, H-F 0.92 A
0.40, N-N 1.10 A 0.33, H-N 1.01 A 0.52, H-O 0.96 A 0.68, H-C 1.09 A 0.81 Eh/e^2. H-H falls to 0.26 at 0.65 A and 0.16
at 0.60 A; O-H to 0.10 at 0.50 A.

## 2. Design

Pair term, added to the EEQ functional and to the energy:

    E_reg = 1/2 sum_{i<j} lambda_ij(r) (q_i - q_j)^2,   lambda_ij = g(u)/4,   u = c_on - c_ij(r)
    g(u) = u^3/(u^2 + w^2) for u > 0, 0 otherwise          (g, g', g'' vanish at u = 0: C2)

- In the matrix this is +lambda on A_ii and A_jj and -lambda on A_ij; the pair curvature becomes
  c_ij + 4 lambda = c_on - u w^2/(u^2 + w^2) >= c_on - w/2. Defaults c_on = 0.30 (`eeq_phase2_reg_floor`), w = 0.10
  (`eeq_phase2_reg_width`): floor 0.25 Eh/e^2.
- Gradient consistency: the same lambda (one helper, `src/core/energy_calculators/ff_methods/eeq_phase2_reg.h`) enters
  the Phase-2 matrix (`EEQSolver::calculateFinalCharges`, after the reaction field, before the solve) and the energy
  (`FFWorkspace::postProcess`, after the Coulomb self term). The charges then minimise the evaluated functional, so the
  gradient at fixed charges is complete (Hellmann-Feynman, as for the rest of the GFN-FF Coulomb term); the explicit
  term is dE_reg/dr = 1/2 (q_i - q_j)^2 dlambda/dr with dlambda/dr = g'(u)/4 * 2 dA_ij/dr. lambda depends on r and the
  per-atom constants gam, alp only (no CN, no charges), so no dq/dx and no dE/dCN term appears. The solver takes gam/alp
  of its Phase-2 inputs, the workspace those of its self-energy table (same values; each react corner and each
  fragment-ensemble variant evaluates its own pair term with its own charges).
- Untouched: pairs with c_ij >= c_on (skipped before any arithmetic, quick reject r >= 2/(A_ii + A_jj - c_on)), pairs
  of equal charge (H2: no energy change), every path with the switch off (block not entered: bit-identical).
- Scope: `-method revgfnff` only (plain gfnff warns and ignores it), `rev_charge_model eeq` (sqe: warning, off; the
  SQE solve differentiates the plain matrix), no periodic cell (warning, off: the Ewald EEQ has no pair term).
  GPU: counted CPU fallback in `gfnff_gpu_method_impl.h` (`-gpu_strict true` aborts).

### Variants considered and not taken

| variant | why not |
|---|---|
| floor on the smallest eigenvalue of the constrained matrix | O(N^3) per step, eigenvector-dependent gradient that is not smooth at degeneracies and couples every atom; the pair curvature is the local cause and an upper bound of it (Rayleigh quotient of the pair mode is c_ij/2) |
| Tikhonov term lambda(r) (q_i^2 + q_j^2) on the diagonal | also moves the symmetric charge mode, i.e. changes charges of equal-charge pairs (H2, symmetric X-H...H-X) and the total charge response; the pole is in the antisymmetric mode only |
| damping of the 1/r or Gaussian-overlap off-diagonal below r0 | equals the pair term in the antisymmetric mode but changes the like-charge interaction q_i q_j as well; element-blind unless the radius is per pair |
| distance gate (hard switch like the plausibility rule) | trades the kick for an energy jump (-0.26 Eh per switch measured at the H...H pole) |
| distance-switched lambda(r) with one radius | an element-blind radius either misses O-H (pole below 0.5 A) or touches H-F/N-N bonds at equilibrium; the c_ij criterion is element-aware by construction |

## 3. Measurements (CPU Release build of this branch, md5 7c65afad; reference `b43cc5ac` md5 26b61c32)

The final build (md5 ce058cf9; only help texts, comments and function order changed after the campaign) gives the
same h3o_w30 2000 K r0 row hashes in both arms (off 571c5a16ae053b1a, on dc02d72ebf8c07ed).

Switch off is bit-identical to the reference: 2462/2462 GMTKN55 energies (15 digits) and the h3o_w30 2000 K r0 MD row hash
(571c5a16ae053b1a) are equal. Note: at this HEAD the diagnosis run B1s r0 no longer collapses (Tmax 3509 K); the trajectory
changed with the merges since `89cc6093`, so all rates below are measured fresh.

### 3.1 Pole probe and FD gate

Probe `test_cases/structures/clusters/hydronium-water.hh0.60.xyz` family (H3O+ and H2O, one proton and one water H
collinear, fresh topology, charge +1): switch off, E = 1.00124 / 1.00051 / 1.00118 / 1.00656 / 0.99069 (Phase-1
fallback, 2 lines) / 0.95780 / 0.97140 Eh at 0.5900-0.6050 A in steps of 0.0025 A, gnorm up to 17.9 Eh/A. Switch on:
monotone 0.99585 ... 0.98281 Eh, gnorm 0.97-0.86 Eh/A. From 0.70 A up the two arms are bitwise equal.

| geometry | switch | max abs(ana - FD), Eh/A (h = 1e-4 A) | Phase-1 fallbacks during the FD |
|---|---|---|---|
| H...H 0.70 / 0.65 / 0.60 / 0.55 A | off | 9.9e-8 / 6.8e-8 / 7.2e-8 / 8.9e-8 | 0 / 0 / 86 / 0 |
| H...H 0.70 / 0.65 / 0.60 / 0.55 A | on | 9.9e-8 / 8.1e-8 / 9.1e-8 / 1.1e-7 | 0 |
| diagnosis frames step 30739 / 30740 (94 atoms) | off | 1.6e-7 / 1.7e-7 | 0 |
| diagnosis frames step 30739 / 30740 | on | 1.6e-7 / 1.7e-7 (E_reg active: E +1.1 / +3.0 mEh) | 0 |

The frames are single points with a fresh topology; the MD-state surface (react corners) is not reachable from `-sp`.
ctest `cli_gfnff_20_eeq_phase2_reg` repeats the 0.60 A FD gate (9.1e-8).

### 3.2 Collapse rates (drv9 protocol: react, csvr 10 fs, seed 42, harmonic spheric wall, dt 0.25 fs, `rev_dt_cap 0`,
20 ps, 1 thread, `disp_c6_fused false`, replicate r > 0 = 1e-5 A displacement; arm off = B1s preset, on = B1s +
`eeq_phase2_reg true`; collapse = Tmax > 10 T0, NaN or early end; Clopper-Pearson 95 %)

| cell | off: collapses | off rate [CI] | on: collapses | on rate [CI] |
|---|---|---|---|---|
| h3o_w30 2000 K, r0-r19 | r2, r7, r10, r15, r16 | 0.25 [0.087, 0.491] | none | 0.00 [0, 0.168] |
| f_w10 2000 K, r0-r11 | r3 | 0.08 [0.002, 0.385] | none | 0.00 [0, 0.265] |
| f_w10 1200 K, r0-r5 | none | 0.00 [0, 0.459] | none | 0.00 [0, 0.459] |
| cl_w30 2000 K, r0-r5 | none | 0.00 [0, 0.459] | none | 0.00 [0, 0.459] |
| oh_w30, sn2_w30 2000 K, r0-r2 each | none | 0.00 | none | 0.00 |
| charged, pooled | 6/50 | 0.12 [0.045, 0.243] | 0/50 | 0.00 [0, 0.071] |

- Fisher p (pooled charged) 0.027; h3o_w30 alone 5/20 vs 0/20. r0-r9 of h3o_w30 (the requested set) alone: 2/10 vs 0/10.
- Mechanism of three off collapses (rerun with dump every step and `md_diagnostics`): h3o r7: O1-H49 0.85 -> 0.51 -> 0.24 A,
  q(H49) 6.4 e accepted, no rejected solve; f_w10 2000 r3: H3-H27 0.65 -> 0.62 A, q 7.1 e accepted; h3o r2: O1-H4 0.69 ->
  0.52 A, q 2.4 e. All three are the short-contact pole of section 1; the on arm follows a different (chaotic) trajectory,
  so the same frames are not compared directly.
- Rejected solves (new counter, off arm): 3 of 50 runs (r10: 4, r12: 2, r18: 2), of them 1 collapse; on arm 0 of 50.

### 3.3 Normal dynamics (same protocol, 3 replicates, off vs on)

- Neutral 10 systems x 1200/2000 K: 55/60 run pairs bitwise identical (md.log rows), none collapses in either arm.
  Not bitwise: hf3 1200 K 1/3, hf3 2000 K 2/3, nh3_h2o 2000 K 2/3. hf3 2000 K r0 first differs at 2.52525 ps, where an
  H-F bond is compressed to 0.79-0.81 A (c_HF about 0.29 < c_on): compressed H-F bonds cross the floor; the term is
  C2 at its onset, so the trajectories separate only by chaos. Max Tmax hf3 2000 K 7589 / 8090 K, <T> 10-20 ps median
  2053 / 2059 K (n = 3).
- Charged, 2000 K: oh_w30 3/3 and sn2_w30 3/3 bitwise; cl_w30 1/6 bitwise (H...H contacts in the 30-water shell), Tmax
  median 2839 / 2831 K; f_w10 1200 K Tmax median 4542 / 5181 K (n = 6, both below 10 T0).

### 3.4 Statics (GMTKN55, 2462 structures, `-sp`, revgfnff default preset, 1505 reactions)

- 2458 energies bitwise equal; DIPCS10/n2h2_2+ and G21IP/IP_78 differ by 1e-12 kcal/mol (an equal-charge pair below the
  floor changes the matrix but not the energy); DIPCS10/ch2o_2+ +0.181 kcal/mol (E_reg 2.9e-4 Eh) and G21IP/IP_79
  (ClF+, Cl-F 1.56 A, c_ClF below the floor at equilibrium) +3.913 kcal/mol (E_reg 5.8e-3 Eh).
- Set MAD: DIPCS10 1497.976 -> 1497.994, G21IP 714.081 -> 714.190 kcal/mol; every other set bitwise. Both sets are outside
  the 52 closed-shell sets of Rule A/B, so neither rule can change.

### 3.5 NVE (2 ps, dt 0.0625 fs, no thermostat, no wall, react, `rev_dt_cap 0`)

| system | T0 | switch | end ps | Etot slope Eh/ps | max abs(Etot - Etot0) Eh |
|---|---|---|---|---|---|
| w6 | 2000 | off = on (bitwise) | 2.0 | -1.0e-5 | 1.3e-4 |
| nh3_3 | 2000 | off = on (bitwise) | 1.79 (evaporates) | 3.1e-7 | 7.0e-6 |
| hf3 | 2000 | off = on (bitwise) | 2.0 | 1.1e-8 | 1.0e-6 |
| h3o_w30 (+1) | 2000 | off = on (bitwise) | 2.0 | -5.8e-3 | 1.3e-2 (react events) |
| H2 bath (cli_simplemd_18) | 7000 | off / on | 0.52 (evaporates) | 0.106 / 0.110 | 0.055 / 0.056 |

Only the H2 bath activates the term in NVE; its drift is the known react stiffness of that bath at 7000 K and does
not change (n = 1 per arm). Found on the way, not investigated: with `-md.wall_type spheric -md.wall_potential
harmonic -md.wall_temp 3000` the Etot drift of the same NVE runs grows (nh3_3 3e-7 -> 7.9e-3 Eh/ps, w6 1e-5 -> 1.6e-3).

## 4. Early-warning counter

`EEQSolver::phase2ImplausibleCount()` / `phase2RatioRejectCount()` (process-wide atomics, counted where the two fallback
warnings are printed); SimpleMD stores them in `prepareRun()` and prints the difference at the end of the run and in
the unstable-exit path: `EEQ Phase-2 rejected solves: N (implausible charges a, Coulomb ratio b)` (GFN-FF family only,
verbosity >= 1). Counter only: the off-arm MD row hashes are bitwise those of the reference binary. Concurrent runs in
one process (ConfSearch workers) add up.

## 5. Tested / not tested

- Tested: section 3; ctest `cli_gfnff_20_eeq_phase2_reg` (switch absent == false, on == off above the floor, no fallback
  and E_reg > 0 at the pole, plain gfnff ignores the switch, FD gate); `check_gfnff_fallbacks.py` passes;
  `cli_gfnff_16`-`19` and `cli_simplemd_13`-`15` pass.
- Not tested: the GPU path (CUDA/ROCm not built; the counted fallback in `gfnff_gpu_method_impl.h` is not compiled
  here), periodic cells (switch refused with a warning), `rev_charge_model sqe` (refused), the FD gate of the MD-state
  surface (react corners, fragment-ensemble variants are covered only through the MD energy conservation and the
  fresh-topology frames), MOR41/S30L-CI statics, temperatures other than 1200/2000 K for the rates, other thermostats,
  seeds other than 42, `eeq_phase2_reg_floor`/`_width` other than 0.30/0.10, transition metals.
- Not implemented: the term on the GPU; a short-range H-H/O-H repulsion wall (lever (b) of the diagnosis) is a separate
  question - with the regularisation no collapse remained in 50 charged runs, so lever (b) was not needed here
  (n = 50, upper CI 0.071).

## Preset (operator decision, Dec 5, 2026)

The revgfnff preset sets `eeq_phase2_reg true` together with `-gfnff.topology_mode react` (an explicit flag wins; the PARAM default stays false). Basis: charged react clusters collapsed in 6 of 50 runs without and 0 of 50 with the switch (Fisher p = 0.027); neutral systems 55 of 60 run pairs bitwise equal; static GMTKN55 changes only at two structures outside the rule sets. Not in the preset outside react because the term has no device path: on the GPU it takes the counted CPU fallback (react already does). With `-gfnff.rev_gpu_react` the term forces the counted fallback as well, so set `-gfnff.eeq_phase2_reg false` there until a device implementation exists.
