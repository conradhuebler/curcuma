# rev-gfnff react MD: diagnosis of the S11 collapse h3o_w30 / 2000 K / r0 / arm B1s (Dec 1, 2026)

🤖 AI-generated analysis, ⚙️ machine-measured only. No source change, no commit. Human review pending.

## 0. Briefing (recommendation first)

**Recommendation:** do not count this collapse against WELL as a new failure mode. It is the known short-contact
EEQ failure (TODO.md "Phase-2-EEQ-Pol bei H...H um 0,556 A"): two hydrogens are driven to 0.60-0.67 A, the Phase-2 charges
of the pair diverge (+-7.5 e, below the plausibility limit of 10 e, so accepted), and the next force on the pair is
86 Eh/A, which does 120 Eh of work in one 0.25 fs step while Epot changes by 0.47 Eh. The same signature (an H-H or O-H
pair below 0.6 A, a 15-470 Eh/A pair force, often with diverging charges) ends all four B0 collapses examined here
(n = 4). The premise "B0 does not collapse in this cell" does not survive n = 10: B0 2/10, B1s 3/10, B0 + WELL 2/10
(Fisher p = 1.0); pooled over all charged runs B0 6/49 vs B1s 3/49 (p = 0.49). No rate difference is measurable.
**Fix direction** (not testable without a build, section 7): a smooth short-contact regularisation of the EEQ pair
hardness (or of the H-H/X-H repulsion wall), not a tighter hard switch.

| question | answer | basis (n) |
|---|---|---|
| reproduced? | yes, bitwise: rowhash 9adc941c5df6da3e, Tmax 287168.0 K, end 7.7002 ps, with s11/curcuma and with release_merge (7160a2e3) | 2 runs |
| when | single step: Ekin 0.883 -> 31.758 Eh between 7.68475 and 7.68500 ps, no heating before (T < 3000 K until then) | 1 run |
| atoms | H4 (proton of the H3O+ at start) and H13 (water H of O11), both bonded to O5 and O11 in the react topology, H4 also to O1 | 1 run |
| mechanism | Phase-2 EEQ pole of the H4-H13 pair at r = 0.62-0.64 A (charges +0.79/-0.42 -> rejected 11.18 e -> accepted -7.0/+7.5 e), then pair force 86 Eh/A | 1 event |
| WELL-specific? | no: same class in B0 collapses (n = 4); cell rate B0 2/10, B1s 3/10, B0 + WELL 2/10 | 4 + 30 runs |
| flags that matter here | WELL and PT change the trajectory; K2 and SOFT are bitwise no-ops in h3o_w30 r0 | 4 runs |

## 1. Binaries and protocol

- Measured state: `s11/curcuma` md5 8eeeaf26340fece9b25ec231fd7b39cc (89cc6093). Merge state: `release_merge/curcuma`
  md5 5bc9040e43ef85c0d1b1bdc903f27dc1 (7160a2e3). Both give the same run bit for bit (rowhash over the first 9 status
  columns, as in drv9.py).
- Protocol = drv9.py `one_charged`: react, csvr 10 fs, seed 42, spheric harmonic wall (r = 8.982 A, wall_temp 3000),
  dt 0.25 fs, `-md.rev_dt_cap 0`, 20 ps, charge +1, `-threads 1`, `-gfnff.cache_topology false`,
  `-gfnff.disp_c6_fused false`. B1s = WELL + K2 + PT + `rev_frag_soft_charge` (flags in REV_GFNFF_DEFAULT_REVIEW
  section 7). Replicate r > 0 = 1e-5 A displacement with the drv9 seed. Scripts: scratchpad `h3o/` (rep.py, go.sh).
- Checks of the protocol: B0 r0 equals the S9b row bitwise (rowhash 4bd333f9a0c94819 with binary f5835bc6 and 8eeeaf26);
  B1s r1, r2 equal their S11 rows bitwise. `-md.dump_frequency 1` and `-md.md_diagnostics true` leave the dynamics
  unchanged (md.csv columns 1-9 identical up to the end of the shorter run).
- The run ends with "MD aborted: the structure spans 117 A" (rc 0), which drv9 counts as early end.

## 2. Timeline at the critical frame (dump every step, md_diagnostics; frame time = step x 0.25 fs)

| step | t (fs) | r(H4-H13) A | q(H4) | q(H13) | max grad (Eh/A, atom) | Coulomb Eh | Epot Eh | note |
|---|---|---|---|---|---|---|---|---|
| 30736 | 7684.00 | 0.710 | +0.545 | -0.165 | 0.87 (O1) | -1.3695 | -8.2125 | |
| 30737 | 7684.25 | 0.672 | +0.785 | -0.424 | 0.70 (O1) | -1.3627 | -8.2234 | |
| 30738 | 7684.50 | 0.644 | +1.728 | -1.396 | 0.50 (O1) | -1.3597 | -8.2364 | Phase 2 max 11.18 e rejected, Phase 1 used |
| 30739 | 7684.75 | 0.625 | -7.014 | +7.545 | 0.37 (O5) | -1.3617 | -8.2507 | sign flip: pole crossed; 7.5 e < 10 e accepted |
| 30740 | 7685.00 | 0.603 | -0.646 | +1.020 | **86.6 (H13), 86.6 (H4)** | -1.5259 | -8.4160 | pair force |
| 30741 | 7685.25 | 2.226 | -0.749 | +1.153 | 0.99 (H13) | -1.1567 | -7.9431 | H4/H13 shot apart, Ekin 121.5 Eh |

- Geometry at 30739: H4 1.53/1.27/1.29 A from O1/O5/O11, H13 1.32/1.26 A from O5/O11, O1-O5 2.07 A, O5-O11 2.20 A,
  angle H4-O11-H13 28.5 deg: two protons share the same compressed O5...O11 pair. React events in the last 10 fs:
  O1-O5 bond formed at 7679.2 fs; H4 bonded to O1, O5 and O11 at once from 7682.8 fs (log lines `REACT bond formed`).
- Plausibility rule (eeq_solver.cpp:4882): Phase 2 is rejected only if max|q| > max(10, 5 max|q_P1|). It rejected
  11.18 e at 30738 and accepted 7.5 e at 30739. The run has 4 such rejections, all within 1 fs of the explosion; B0 r0 has 0.
- Energy terms (diag) stay smooth up to 30740 (Bond -8.10, Angle 0.14, RepulsionBonded 0.78, RepulsionNonbonded 0.26,
  OverCoord 0.03, HBond -0.012 Eh); only Coulomb moves (-1.36 -> -1.53 -> -1.16 Eh in two steps).

## 3. Mechanism

- **Force spike is real dynamics, not output**: forces reconstructed from the trajectory, F_t = m (x_{t+1} - 2x_t +
  x_{t-1}) / dt^2 (thermostat rescaling ignored), match the diag gradient norm of the same atom: median 0.7 %, p90 4.6 %
  (n = 88 steps, 30650-30738); at 30740 86.2 vs 86.6 Eh/A.
- **Work-energy balance along the path** (trapezoid work of the reconstructed forces vs -dEpot): median |difference|
  0.0065 Eh, max 0.14 Eh per step (n = 88 steps, 30650-30738); 30739 -> 30740: work 0.87 vs -dEpot 0.17 Eh;
  30740 -> 30741: work 120.5 Eh vs -dEpot -0.47 Eh. The force at 30740 is not the slope of the energy along the
  step it drives.
- **Charges vs force**: with the reported charges the explicit Coulomb pair force is q4 q13 dgamma/dr. At 30739
  (q -7.0/+7.5) that is tens of Eh/A, but the gradient is 0.37 Eh/A; at 30740 (q -0.65/+1.02) it is about 1 Eh/A, but
  the gradient is 86.6 Eh/A. The spike follows the near-pole charges by one step. Whether the gradient uses the charges of
  the previous solve, of another react corner, or a dq/dx term is not resolved: the MD-state energy cannot be
  re-evaluated from outside (section 8).
- **FD gate** (h = 1e-4 A, all 282 coordinates, fresh-topology `-sp` with the B1s flags at the frame geometry):
  step 30740 max |ana - FD| 2.37e-5 Eh/A, step 30739 2.85e-5 Eh/A (2 of 282 above 1e-5 each, 0 above 1e-3). The fresh
  topology has 59 bonds instead of the 67-68 of the MD state, Epot -6.87 instead of -8.42 Eh, and no pole (|q| <= 0.8 e):
  the single-point surface at this geometry is consistent, the MD-state surface is not tested by it.
- **Known mechanisms checked**: E_over and angle/torsion smooth (no torsions in water, no linear-angle event: the
  B1s run with `rev_linear_guard` still collapses, section 5); hb_qassist: HBond term -0.012 Eh, smooth, and
  `hb_qassist_bounded` does not remove hot events (section 5); cn_zero: CN of H4/H13 1.79/1.80 at 30740; atoms 37 and
  73 sit at CN 0 at that step (q 0, |g| <= 0.012 Eh/A, far from the pair; `cn_zero_guard` is on by the revgfnff
  preset), so not involved; Coulomb-energy-ratio fallback: 0 warnings.
- **Classification**: Phase-2 EEQ pole of an H...H pair at short contact (TODO.md, REV_GFNFF_CN_ZERO_GUARD_2026-11-20
  "found on the way"), here at 0.62-0.64 A instead of 0.556 A (different hardness from dgam = -0.08 qa(H), other
  neighbours), reached through a react topology in which two H are both bonded to the same two O.

## 4. Other collapses (all with md_diagnostics, dump every step)

| run | atoms | r at spike (A) | charges before spike | max grad (Eh/A) | implausible warnings |
|---|---|---|---|---|---|
| h3o_w30 2000 B1s r0 (this case) | H4-H13 | 0.625 -> 0.603 | -7.0 / +7.5 | 86.6 | 4 |
| h3o_w30 2000 B0+WELL r0 | O1-H4 | 0.538 -> 0.478 -> 0.182 | +8.2 / -8.0 at 0.478 | 14 -> 194 | 1 (at 1.84 ps, unrelated) |
| f_w10 1200 B0 r0 (S9b/S11) | H19-H21 | 0.571 -> 0.546 -> 0.157 | +3.6 / -3.3 at 0.546 | 21 -> 40 | 0 |
| cl_w30 2000 B0 r2 (S9b) | H57-H58 | 0.576 -> 0.064 | +6.5 / -5.2 at 0.576 | 25 -> 56 | 0 |
| f_w10 2000 B0 r2 (S9b) | H12-H25 | 0.604 -> 0.541 -> 0.045 | +-0.25 (no divergence) | 15 -> 472 | 0 |

All five end the same way: a light pair falls below 0.6 A, a pair force of 15-470 Eh/A fires within one or two steps.
In 4 of 5 the Phase-2 charges of the pair diverge first (3.5-8 e, all below the 10 e limit); f_w10 2000 r2 collapses
without diverging charges (the H-H wall is missing by itself). The B1s collapse is therefore not a WELL-only mechanism.

## 5. Counter-measurements on h3o_w30 2000 K r0 (n = 1 trajectory each; chaotic: one flag change = new trajectory)

| run | Tmax K | end ps | collapse | implausible warnings | note |
|---|---|---|---|---|---|
| B1s (S11) | 287168 | 7.70 | yes | 4 | reproduced |
| B0 | 2840 | 20 | no | 0 | = S9b bitwise |
| B0 + WELL | 792540 | 5.41 | yes | 1 | O1-H4 collapse, section 4 |
| B0 + K2 | 2840 | 20 | no | 0 | bitwise = B0 (no halogen) |
| B0 + PT | 3468 | 20 | no | 0 | |
| B0 + SOFT | 2840 | 20 | no | 0 | bitwise = B0 |
| B1s without WELL | 3468 | 20 | no | 0 | bitwise = B0 + PT |
| B1s without SOFT | 287168 | 7.70 | yes | 4 | bitwise = B1s |
| B1s dt 0.125 | 6655 | 20 | no (3.3 T0) | 265 (max 1805 e) | |
| B1s dt 0.0625 | 5333 | 20 | no (2.7 T0) | 1054 | |
| B1s + rev_linear_guard | 96693 | 20 | yes (48 T0) | 0 | spike at 18.16 ps |
| B1s + hb_qassist_bounded | 6414 | 20 | no (3.2 T0) | 1 | |
| B1s r1 / r2 | 2802 / 2799 | 20 | no | 0 / 0 | = S11 bitwise |

- r0 vs r1/r2: r1/r2 start 1e-5 A away; the trajectories separate and r1/r2 never bring two H under 0.75 A in the
  10-fs frames (min H-H 0.783 / 0.967 A) and record no pole warning. Nothing in the start structure distinguishes r0:
  it is the trajectory, not the start.
- Smaller dt removes the collapse in this replicate but not the pole encounters (265 and 1054 rejected solves with up
  to 1805 e): dt decides whether a pole kick becomes a runaway, it does not prevent the contact.
- FD gate (fresh topology, section 3) at step 30739: max |ana - FD| 2.85e-5 Eh/A (2 of 282 above 1e-5, both on H13,
  0 above 1e-3); at 30740 2.37e-5 Eh/A. Both slightly above the 1e-5 gate, on the H atom at 0.6 A contact (h^2 term not
  separated from a defect: no h = 5e-5 rerun).

## 6. Collapse rates

**New replicate set, h3o_w30 2000 K, r0-r9 per arm** (s11/curcuma, drv9 protocol; r1/r2 of B0 equal S9b, r1/r2
of B1s equal S11 bitwise; collapse = Tmax > 20000 K or early end):

| arm | n | collapses (Tmax K, end ps) | rate [95 % CI] | runs with a rejected Phase-2 solve |
|---|---|---|---|---|
| B0 | 10 | r4 (96420, 20), r7 (199540, 16.2) | 0.20 [0.025, 0.556] | 2 (r4: 6, r7: 1) |
| B1s | 10 | r0 (287168, 7.7), r3 (73218, 20), r9 (252382, 10.6) | 0.30 [0.067, 0.652] | 3 (r0: 4, r3: 50, r9: 2) |
| B0 + WELL | 10 | r0 (792540, 5.4), r9 (4.2e7, 8.9) | 0.20 [0.025, 0.556] | 2 (r0: 1, at 1.84 ps; r9: 3) |

- B0 vs B1s 2/10 vs 3/10, Fisher p = 1.0; B0 vs B0 + WELL 2/10 vs 2/10. Near misses below the 10 T0 line: B0 r8
  13459 K, B1s r4 19898 K. "B0 does not collapse in this cell" (n = 3) does not hold at n = 10.
- Precursor: 7 of 7 collapsed runs report at least one "EEQ Phase 2: implausible charges" line (in 6 of 7 within
  0.4 ps of the first dEkin > 1 Eh step, in B0 r4 0.07 ps after it; B0 + WELL r0 only at 1.84 ps, its O-H collapse at
  5.39 ps comes without one); 0 of the 23 other runs
  report any.
- Pooled with the campaigns below: charged B0 6/49 = 0.122 [0.046, 0.248], charged B1s 3/49 = 0.061 [0.013, 0.169],
  Fisher p = 0.49.

From all existing campaign data (collapse = Tmax > 10 T0 or NaN; early ends by the react_frag variant guard counted
separately; B1sCSR left out because its dynamics equal B1s 12/12; S11 B0 controls equal S9b rows, counted once;
Clopper-Pearson 95 %):

| data | arm | n | collapses | rate [95 % CI] |
|---|---|---|---|---|
| charged, S9b (= P6) + S11 | B0 (f5835bc6 / 8eeeaf26) | 42 | 4 | 0.095 [0.027, 0.226] |
| charged, S7 + S8 | M1 (older preset, 6e69a78b / 624347ad) | 59 | 8 | 0.136 [0.060, 0.250] |
| charged, S11 | B1s | 42 | 1 | 0.024 [0.001, 0.126] |
| charged, S9b | XCB1sC (WELL + ensemble) | 42 | 0 hot; 8 early ends, all the react_frag variant guard (257-259 variants) | 0.000 [0.000, 0.084] |
| neutral, S9b/S10 | B0 | 540 | 0 | 0.000 [0.000, 0.007] |
| neutral, S10 | B1s | 540 | 0 | 0.000 [0.000, 0.007] |
| neutral, S9b/S10 | all WELL arms | 2880 | 2 | 0.001 [0.000, 0.003] |

- B0 vs B1s charged: 4/42 vs 1/42, Fisher p = 0.36. B0 + M1 (12/101) vs all charged WELL arms (1/84): p = 0.007, but
  that pool mixes binaries, presets and arms (XCB1sC runs are cut short by the guard at 8-14 ps), so it is not a clean
  arm comparison.
- S7 M1 (older preset) collapsed in this very cell: h3o_w30 2000 r2, 270600 K (n = 1 of 3).

## 7. Fix

- Not a clean flag fix: the plausibility limit is a hard-coded constant (eeq_solver.cpp:4882), no PARAM exists, so it
  cannot be tested without a build; a tighter hard switch would trade the kick for an energy jump (known: -0.26 Eh per
  switch at the H...H pole).
- Direction: (a) smooth short-contact regularisation of the Phase-2 EEQ: keep the smallest eigenvalue of the
  constrained EEQ matrix (for an H pair: A_ii + A_jj - 2 A_ij) above a floor with a C2 switch, energy and gradient from the
  same regularised matrix, opt-in as a deliberate deviation from the reference (xtb has the same pole); (b) a short-range
  wall for H-H and O-H pairs below about 0.6 A (f_w10 2000 r2 collapses without diverging charges, so (a) alone does not
  cover every case). Both need the FD gate of the assembled surface and the S9b/S11 campaign before a default.
- Measurable precursor for campaigns: count of "EEQ Phase 2: implausible charges" lines per run (drv9 currently counts
  all WARN lines only).

## 8. Not checked

- FD gate of the MD-state surface (react topology with 67-68 bonds, blend corners): no way to evaluate the energy of the
  MD state at displaced geometries without a build; the fresh-topology FD only tests the single-point surface.
- Which charges or term carry the 86.6 Eh/A (charge lag, corner blend, dq/dx): per-term gradients are not in the diag
  output.
- Why the react topology lets one H bond to three O and two H share one O...O pair (valence cap is off in react).
- GPU, ROCm, other thermostats, other seeds than 42, temperatures other than 2000 K for the replicate set.
- dt, rev_linear_guard and hb_qassist_bounded are single trajectories (n = 1): they say nothing about rates.

## 9. Follow-up (Dec 4, 2026)

Lever (a) is implemented as opt-in `-gfnff.eeq_phase2_reg` and measured at `b43cc5ac`: charged clusters 6/50 -> 0/50 collapses; at that HEAD the r0 run above no longer collapses and only 1 of 6 collapses is preceded by a rejected solve. [REV_GFNFF_EEQ_PHASE2_REG.md](REV_GFNFF_EEQ_PHASE2_REG.md)
