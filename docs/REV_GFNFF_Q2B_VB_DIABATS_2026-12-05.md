# RWP-Q Q2b stage 1: valence-bond diabats for SN2 (`rev_vb_diabat`, Dec 5, 2026)

🤖 AI-generated, ⚙️ machine-tested, human review pending. Opt-in switch, default off (bitwise unchanged). Follows
[REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md](REV_GFNFF_Q2B_EVB_DESIGN_2026-12-05.md) (acceptance criteria) and uses the Q0 data of
[REV_GFNFF_Q1_HOLDOUT_2026-12-05.md](REV_GFNFF_Q1_HOLDOUT_2026-12-05.md). Energies kcal/mol; I = intrinsic error vs
DLPNO-CCSD(T) (wB97X-3c for I-containing TS); MAD / mean / max (n).

## Mechanism

- `-gfnff.rev_vb_diabat A|B` (String, default ''): A = Nu- ... H3C-X (C-X always bonded, C-Nu never, molecule charge on
  the fragment of Nu, other fragments 0); B = the mirror. Bond membership through the `frag_charge_window_bonds` hook
  (`m_bond_force_on/off` in `perceiveGeometricBonds`, both q-loop passes), charges through the fragment override of the
  ensemble variants (`m_frag_override`, set in `applyVBDiabatGroups` in pass 1). Everything else is the ordinary b2
  perception of that bond list. Instance disables ensemble and SOFT; topology cache bypassed; refused with explicit
  `charge_groups`, `topology_mode react`, a cell. GPU: counted CPU fallback (`vbDiabatActive()`), plugin ABI 37 -> 38.
- `-gfnff.rev_vb_atoms c,nu,x` (default '' = automatic). Proposed default rule: methyl C = the only C with three H within
  1.25 A, Nu/X = its two nearest non-H atoms, Nu = lower atom index. Why: the same rule as `q0_holdout.ts_groups`, no
  group table (design rule), and the labels stay fixed along a scan (index-based, not distance-based). It fails loudly
  when the methyl C is not unique; then the indices are given. The measurement passes them explicitly.
- Code: `setupVBDiabat`, `applyVBDiabatGroups` (gfnff_frag_charge.cpp), parsing in the GFNFF constructor, SOFT gate in
  `setupRevSettings`, hook in `calculateTopologyInfoOnce`, GPU check in `gfnff_gpu_method_impl.h`.

## Checks

- Switch off bitwise (md5 of `-dump_gradient`, release_m before/after): Cl-CH3-Cl TS, caffeine, HO-...CH3F complex
  with `topology_mode react` (revgfnff), Cl-CH3-Cl TS with plain gfnff, and a 20 fs react MD (trajectory + energies)
  of the HO- complex: 5/5 identical.
- FD gate, full surface, diabat A at the Cl-CH3-Cl TS: max |g - g_fd| 9.0e-9 Eh/A (h 1e-4 A, n = 18 components).
- ctest `cli_gfnff_*` + `gfnff_param_fallbacks` 29/29 (one skipped: GPU); `check_gfnff_fallbacks.py` 348 literals OK;
  `structinv` 205/206, the failure (`formic_acid_water_proton_transfer_ts_gfnff` rotate 3.7e-8 > 1e-8) is identical with
  the binary before the change.
- New ctest `cli_gfnff_21_rev_vb_diabat`; new library structure `chloride-ch3cl.sn2-ts` (BH76 clch3clts).

## Results (script `test_cases/revgfnff_q2b_evb/q2b_vb.py`, untracked; 338 single points, 0 failed)

CSR T3 on the diagonal (given explicitly as in q2b_diabats.py). Output `vb.out`, energies of both diabats for all
26 Q0 TS and the 4 x 25 symmetric frames in `vb_diabats.json` (input of a later offline EVB).

| criterion | result | verdict |
|---|---|---|
| 1. symmetric scans, max neighbour step <= 5 | F 8.5, Cl 2.9, Br 1.6, I 1.9 (n = 24 steps each; r2SCAN 4.0/4.7/3.1/2.6) | **not met (F)** |
| 2a. physical state lowest in 43 complexes | 29 of 43; wrong state lower by 2.1-70.0 (median gap of all +31.3) | **not met** |
| 2b. complex binding MAD <= 6.0 vs DLPNO | 5.0 (n = 33), physical diabat == b2 bitwise in 43/43 | met |
| 3. h_Z from symmetric TS -> 14 asymmetric TS, I MAD <= 15, h_Z 1-30 | h_Z exists for Br 6.4, C 7.9, I 28.8, O 10.8, S 11.5 only; I MAD 29.2 -> 17.6 (n = 5 of 14) | **not met** |

- Scans: every frame two fragments, no step from perception (old charge-state diabats jumped 42/31/25/33). The F maximum
  is the slope of the forced C-F bond at the long end (steps rise smoothly 1.7 -> 8.5 over the last 7 frames; max second
  difference 1.7 vs r2SCAN 0.6); continuous, but the criterion as written fails. Diabat range F 51.2 vs r2SCAN 18.8.
- TS (DLPNO, n = 20): I b2 28.5 / +13.3 / 80.0; lower VB diabat alone (H12 = 0) 22.3 / -13.6 / 61.0. In 13 of 20 the lower
  diabat is already below the reference TS energy, so a lower-eigenvalue EVB (only lowers) cannot reach I = 0 there,
  F_F and Cl_Cl included (hence no h_Z for F and Cl). Required H12 where reachable: median 10.8, 6.4-68.4 (n = 7).
- Global EVB (A, beta), leave-one-TS-out: I 22.4 / -13.7 / 61.0 (n = 20) vs b2 28.5; within 0.1 of the H12 = 0 value
  (22.3 / -13.6 / 61.0): the fit drives the coupling to zero, the gain over b2 is the lower diabat itself.

## Cause of the wrong order (term difference wrong - physical state, 14 failing complexes, CSR T3)

- In 10/14 the CSR offset difference alone exceeds the gap (48.7-179.8; 8 of them halide against CN-/OH-/SH- as charge
  carrier): the atomic offsets are calibrated on free ions and are not a diabatic energy at contact.
- In 4/14 (Cl_Br, F_Br, F_Cl, F_F) the Coulomb term favours the wrong state by 62-133: a full anion non-bonded at
  1.47-2.03 A from the methyl C, while the non-bonded repulsion changes by at most 13 (no exchange wall at bond distance).
- The forced long bond keeps much of its well: bond-term difference to the physical state 4.8-88.8 with the forced bond
  of the wrong state at 2.03-3.64 A (e.g. C-C of CN at 2.96 A only 13.0 above C-Cl at 1.88 A).

## Limits

Gas-phase anionic SN2 only (charge on the non-bonded partner's fragment; neutral or cationic SN2 not defined); single
points on r2SCAN-3c geometries; acceptance 3 tested on 5 TS; term analysis on 14 complexes and 2 TS; one FD structure;
no MD, no optimisation, GPU never run (fallback only); CSR T3 from the spec file, not the built-in table (same values).

## Counter-questions

- Would a refutation exist for "the diagonal is wrong, not the coupling"? Yes: VB diabats with the physical state
  lowest in 43/43; measured 29/43. Stage 2 cannot repair 14 complexes and 13 TS whose lower diabat is too low.
- Is the scan failure only a slope? Second differences say continuous (1.7); a step criterion on the second difference
  would pass, but that is a changed criterion, not a pass.

## Recommendation

Do not build stage 2 (EVB eigenvalue mixing) on these diabats. Before: (1) a diabatic energy reference per charge
carrier at contact instead of free-ion CSR offsets (or CSR off on the diabats and measured), (2) a short-range
repulsion between a non-bonded ion and the atom it would bond to (element-pair, no group table), (3) a dissociative
form for a forced long bond. Each is a separate opt-in with the same three acceptance tests.
