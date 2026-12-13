# RWP-Q Q27: the cli_gfnff_21 diabat gap under the new preset b2 (Dec 13, 2026)
AI-generated (Claude Opus), measurement only, not reviewed. No source change, no new reference calculation.
Pre-registration `test_cases/revgfnff_q27/PREREG.md` (written before the first run); scripts `q27_m1.py`, `q27_m2.py`, outputs
`m1.out`, `m2.out`, `m1.json`, `q27_m2_summary.json`, test runs `runs_t21new/` (run directories `runs_*` not for commit).
Binary `release_m/curcuma` md5 cce56f08 (the Q23 binary; `git diff --stat 94366287 HEAD -- src CMakeLists.txt` empty). Arms: OLD =
`-method revgfnff -gfnff.rev_well_tail_match_skip_h false` (b2 of Dec 6 - Dec 12), NEW = `-method revgfnff` (b2 incl. skip_h, Q23).

**Answer (plain).** The smaller gap is an intended effect, not a defect (decision rule D1 met). The only thing that changes is the
bond energy of the C-F bond that diabat A forces at 2.50 A (u = 0.89, i.e. fully in the Morse tail): the matched tail makes this
stretched heavy-atom bond 20.53 kcal/mol (85.90 kJ/mol) less bound. That is what the switch was built to do (Q16: stretched non-H
bonds should rise like the GFN-FF Gaussian). Diabat B, plain b2 and every other energy term stay bit-identical. On the 43 Q0
complexes the change makes the physical diabat the lower one more often (29 -> 33 of 43; physical diabats unchanged in 43/43). The
EVB line (stopped since F0.1) gets worse once its h table is recalibrated. Test 21: check 3 should not keep its 5 kcal/mol threshold
on the new b2. Proposal in section 4; the operator decides.

## 1. Definition and mechanism (M1, `m1.out`)
- **Diabat gap** (test 21, check 3) = E_A - E_B of a single point on `fluoride-ch3cl.sn2-complex` (BH76 fch3clcomp1), charge -1,
  CSR on, no R0/R2/R3. With the automatic atoms (Nu = Cl, lower index; X = F), A = Cl- ... H3C-F (C-F forced bonded, C-Cl forced
  non-bonded, charge on Cl) and B = F- ... H3C-Cl, the physical state (test 21 shows B == plain b2). Negative = wrong order.
- u = (r - r0)/(rcov_C + rcov_Y), with the runtime r0 from `CURCUMA_WELLDUMP` and the GFN-FF radii. The tail match changes only the
  Morse range a of form-6 wells without an H end; between u = 0.20 and 0.40 it is blended in, above 0.40 it acts fully.

| structure / state | NEW - OLD (kcal/mol) | term that changes | affected well: r, u, E_well OLD -> NEW |
|---|---|---|---|
| complex, b2 | 0 (bitwise) | none | C-Cl 1.851 A, u 0.105 |
| complex, diabat B (physical) | 0 (bitwise) | none | C-Cl 1.851 A, u 0.105 |
| complex, diabat A | +20.531 (+85.90 kJ/mol) | Bond +20.531, all others 0 | C-F 2.502 A (r0 1.297), u 0.892: -31.64 -> -11.11 |
| complex, diabat A, R0+R2+R3 | +18.232 | Bond only | same C-F, w 0.888: -28.10 -> -9.87 |
| complex, diabat B, R0+R2+R3 | 0 (bitwise) | none | |
| complex, EVB (rev_vb_evb) | +4.322 | via E_A (H12 unchanged, c_A^2 0.261 -> 0.214) | |
| Cl-CH3-Cl TS (BH76), b2 | +11.984 | Bond +11.995 (both C-Cl) in the printed table, which belongs to one ensemble instance; the single-point energy is the blend | C-Cl 2.323 A, u 0.359: -39.23 -> -27.24 each |
| TS, diabat A / B | +11.511 / +11.518 | Bond only | the forced C-Cl, u 0.359 |
| TS, EVB | +11.512 | via E_A, E_B | |

- Gap: OLD -22.490 kcal/mol (-94.10 kJ/mol), NEW -1.959 (-8.20 kJ/mol); with R0+R2+R3 +64.88 -> +83.12 (n = 1 structure).
- The forced C-F energy stays inside [-D, 0] (Morse form). At the TS the two diabats keep their mirror symmetry (E_A - E_B -0.008
  kcal/mol in NEW, check 2 of test 21 passes).
- P1 and P2 of the pre-registration met: the change sits entirely in the bond term of the stretched non-H forced bond, positive sign;
  Coulomb, angle, repulsion, dispersion, HB and the rest (CSR + SOFT) are unchanged to the printed 1e-10 Eh (all four diabat
  runs at both structures).

## 2. Q0 set and reference (M2/M3, `m2.out`; 169 diabat structures, 183 plain-b2 structures, 2056 single points, 0 failed)
The OLD arm reproduces the stored stage-1/1b/2 numbers exactly (29/43, 4.98, 22.34, 9.53, 11.86), so the current binary with
skip_h false is the measured state of Dec 5/6. Reference: DLPNO-CCSD(T) of `_q0_orca` (wB97X-3c for I_I), as in q2b_evb.build.
Plain b2: 65/183 single points change (14/26 TS, 51/100 symmetric scan frames); 0/7 ions, 0/7 CH3X molecules, 0/43 complexes.

| quantity (n) | OLD | NEW | verdict (rule: > 0.5 MAD or >= 1 count) |
|---|---|---|---|
| s1: physical diabat lowest (43) | 29 | 33 | better |
| s1: gap E(other) - E(phys), median / min | +31.3 / -70.0 | +46.2 / -52.8 | better |
| s1: physical diabat == b2 bitwise (43) | 43 | 43 | unchanged |
| s1: physical-diabat binding error vs DLPNO, MAD (33) | 4.98 | 4.98 | unchanged (bitwise) |
| s1: lower diabat at the TS, I MAD / mean (20) | 22.34 / -13.60 | 18.58 / +2.42 | better (but see note) |
| s1: max neighbour step in the scans F/Cl/Br/I (24 steps each) | 8.5/2.9/1.6/1.9 | 8.3/2.9/1.6/1.9 | unchanged (F fails <= 5 in both) |
| R0+R2+R3: physical lowest (43), min gap | 43, +22.2 | 43, +34.3 | unchanged count, wider gap |
| R0+R2+R3: lower diabat at the TS, I MAD (20) | 39.86 | 53.11 | worse |
| plain b2 at the TS, I MAD / mean (20) | 28.52 / +13.31 | 27.76 / +18.79 | better by MAD, larger bias |
| EVB code, built-in h: I / fwd / rev MAD (14 asym. TS) | 9.53 / 27.63 / 17.93 | 14.43 / 30.15 / 15.52 | worse (I, fwd) |
| EVB code, built-in h: symmetric barrier - reference (7) | 0.00 | +8.3 ... +24.5 | calibration lost |
| EVB code, built-in h: complex binding MAD (33) | 11.86 | 10.80 | better |
| EVB offline, h recalibrated per arm: I / fwd / rev MAD (14) | 9.53 / 27.63 / 17.93 | 11.38 / 29.05 / 21.03 | worse |
| EVB offline, recalibrated: complex binding MAD (33) | 11.86 | 19.75 | worse |
| EVB offline, recalibrated: h_Z range (kcal/mol, 7 elements) | 38.5 - 94.6 | 53.8 - 118.1 | further outside the 1-30 window |

- In the complexes the unphysical diabat rises (s1: A in 24/43, B in 19/43 where B is the unphysical one; median +8.75, max
  +21.35 kcal/mol); no diabat energy falls (0 negative changes); the physical diabat never moves (43/43). P3 met.
- P4 met: the built-in h_Z (fitted on the OLD diabats) no longer reproduce the symmetric barriers under NEW (+8.3 to +24.5 kcal/mol, n = 7).
  `cli_gfnff_22` runs on the new b2 and passes, because none of its checks tests the calibration.
- P5: Marcus L does not change. Its I error is E0 - (fwd_ref + rev_ref)/2 (identity, Q2b stage 2 "Marcus null test"), made only
  of reference numbers: I MAD 4.3 (n = 14) / 4.2 (n = 4), not rerun. The "24.8" in the task text is the old offline null, which
  the Marcus test withdrew. The relevant EVB number is 9.53 (OLD), which becomes 14.43 (NEW, stale table) or 11.38 (NEW,
  recalibrated). Marcus L stays ahead in both cases.
- Note on "I of the lower diabat": stage 1b established that a MAD at H12 = 0 rewards diabats that are too low; the NEW s1 value
  (18.58, mean +2.42) is better by the rule but not a diabat quality on its own.
- Proton-transfer data (Q4/Q5): skip_h leaves every X-H bond unchanged by construction; Q17/Q23 measured identical PT largest steps
  (scorecard axis c) and AHB21. Not rerun.

## 3. Defect checks (decision rules D1-D3)
- D2 (diabat construction) not met: B and plain b2 are bitwise identical in both arms (test structure and 43/43 Q0 complexes); the
  EVB-instance diabats equal the standalone diabats in both arms (max 5.0e-9 Eh = the 8-decimal rounding, n = 169; test 22 check 2
  at 1e-9 under NEW). The diabat instances get the preset switch the same way as plain b2.
- D3 (well) not met: forced-bond energy inside [-D, 0]; no scan step crosses 5 kcal/mol where OLD stayed below; FD gates of the
  assembled surface under NEW (copy of test 21 without the pin, `runs_t21new/t21_new.out`): TS diabat A 8.95e-9, R0+R2+R3 TS A
  8.91e-9, complex A 8.01e-9, complex B 9.37e-9 Eh/A; test 22 under NEW: all 10 FD gates <= 9.11e-9 Eh/A.
- D1 met: the change sits only in the forced non-H bond term at u > 0.20, and the FD gates pass. Test 21 under NEW: 18 of 19 checks
  pass, check 3 fails (-1.96 kcal/mol). ctest `cli_gfnff_21` (pinned to OLD) and `cli_gfnff_22` both pass.
- Physically, the effect goes the right way: a C-F bond stretched to 1.93 r0 should keep little of its well. With OLD it kept
  31.6 of 83.7 kcal/mol |k_b|, with NEW 11.1. No reference exists for a diabat energy (it is not an observable). The only check
  with an answer known in advance is the stage-1 criterion "physical state lowest", and it gets better (29 -> 33 of 43).

## 4. Test 21: decision and proposal (not implemented)
- Check 3 should not keep its 5 kcal/mol threshold on the new b2. The threshold was our own assumption, meant to show that the
  diabat switch acts. It also recorded the known stage-1 failure (-22.5). Under NEW the value is -1.96 because of an intended
  change to the bond well, not because of a diabat defect. Lowering the threshold below 1.96 after seeing the number would be a
  post-hoc fit.
- Proposal (operator decision): run test 21 on the default preset (drop the pin) and replace check 3 by two checks, both without a
  tuned threshold:
  (3a) a single OLD run of diabat A (`-gfnff.rev_well_tail_match_skip_h false`) and the check "E_A(NEW) > E_A(OLD), and E_B(NEW) ==
  E_B(OLD) bitwise". The sign was pre-registered (P1); this pins the mechanism.
  (3b) E_A - E_B printed as an INFO line, with the recorded values (NEW -1.959, OLD -22.490 kcal/mol) as a regression record.
  If a numeric pin is wanted, use a tolerance of 1e-3 kcal/mol around the recorded value and label it as a record, not a reference.
  Checks 8/9 (R0+R2+R3: physical state lower by > 20, measured +83.1; R2 raises A by > 5, measured +47.9) already cover the
  physical order and pass under NEW.
- Alternative: keep the pin (status quo). Cost: the test then protects a preset that is no longer the default.
- Test 22: it already runs on the new b2 with an h table calibrated on the old b2. The symmetric barriers are off by +8 to +25 kcal/mol
  (n = 7), which no check sees. Options: pin it to the old b2 like test 21, or state in the stage-2 doc that the built-in table
  belongs to the old b2. The EVB line is stopped (F0.1), so a recalibration is not proposed.

## 5. Cost of a reference for the gap itself
DLPNO cannot give a diabat energy. A diabatic reference would need constrained DFT or a block-localised wavefunction, and neither
is set up in this toolchain. Rough estimate, not checked: 43 complexes x 2 states at r2SCAN-3c size would take minutes per point.
No calculation was started.

## 6. Limits, late decisions
- Single points on fixed geometries (r2SCAN-3c / BH76), gas phase, methyl SN2 only, CPU only; test-structure numbers are n = 1.
- Late decision (not in the pre-registration): the offline recalibration of h_Z was run for the OLD arm as well, as a check that it
  reproduces the code (it does: 9.53 / 11.86 identical). The per-term WELLDUMP of the b2 complex prints two copies of the C-Cl well
  (two instances); the comparison pairs them in order, and both are unchanged.
- Counter-question "would a measurement refute 'intended'?": a change in diabat B or plain b2, or in a term other than the bond.
  Neither is present in n = 2 test structures or in n = 43 Q0 complexes.
