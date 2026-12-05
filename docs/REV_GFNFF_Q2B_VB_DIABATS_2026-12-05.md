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
  perception of that bond list. Instance disables the ensemble (SOFT stayed on in `-sp`, stage 1b R0); topology cache bypassed; refused with explicit
  `charge_groups`, `topology_mode react`, a cell. GPU: counted CPU fallback (`vbDiabatActive()`), plugin ABI 37 -> 38.
- `-gfnff.rev_vb_atoms c,nu,x` (default '' = automatic). Proposed default rule: methyl C = the only C with three H within
  1.25 A, Nu/X = its two nearest non-H atoms, Nu = lower atom index. Why: the same rule as `q0_holdout.ts_groups`, no
  group table (design rule), and the labels stay fixed along a scan (index-based, not distance-based). It fails loudly
  when the methyl C is not unique; then the indices are given. The measurement passes them explicitly.
- Code: `setupVBDiabat`, `applyVBDiabatGroups` (gfnff_frag_charge.cpp), parsing in the GFNFF constructor, SOFT gate in
  `setupRevSettings` (ineffective, removed in stage 1b), hook in `calculateTopologyInfoOnce`, GPU check in `gfnff_gpu_method_impl.h`.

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

## Stage 1b: repairs of the diagonal (Dec 5, 2026)

🤖 AI-generated, ⚙️ machine-tested, human review pending. Each repair is its own switch (default off, read only while
`rev_vb_diabat` is A or B); R1 (contact reference instead of free-ion CSR) was not needed and not built. Measurement:
`q2b_vb.py <variant>` (variants in the script, cache `rows_vb.json`, outputs `vb_<variant>.out`), CSR T3 as in stage 1,
338 single points per variant, 0 failed.

- **R0, existing switch `-gfnff.rev_frag_soft_charge false`.** Finding: stage 1 never switched SOFT off. The gate
  `&& m_vb_diabat == 0` in `setupRevSettings` ran before the constructor parsed `rev_vb_diabat`, so in `-sp` SOFT stayed
  on and moved charge off a non-bonded anion at bond distance (F_F complex, diabat A: 90.2 kcal/mol lower with SOFT, the
  transfer term +43.7 included; with SOFT off A lies 76.5 above the physical B); paths that call `setParameters()` later (e.g. `setGeometryFile`) did switch it off. The
  dead gate is removed (SOFT follows its switch everywhere; `-sp` diabat energies before/after bitwise, 338/338).
- **R2 `-gfnff.rev_vb_contact_rep`**: E = D_Z exp(-(r - r_Z)/rho) between the methyl C and the charged partner
  (`vbContactRepulsion`, host term, analytic gradient). D_Z, r_Z = the model's own C-Z well energy and C-Z distance in
  CH3-Z (revgfnff b2, CURCUMA_WELLDUMP, r2SCAN-3c geometry of A1_mol_CH3Z; F 0.152, Cl 0.086, Br 0.104, I 0.083, O 0.143,
  S 0.106, C 0.196 Eh), rho = 0.345 A (Born-Mayer universal value), both fixed before any acceptance run; override
  `rev_vb_contact_rep_rho`, `rev_vb_contact_rep_table`. No reference energy enters.
- **R3 `-gfnff.rev_vb_bond_dissoc`**: the forced bond is marked `rev_fading` (the react mode's breaking-bond treatment):
  its whole well, Morse tail included, is weighted by the term weight w(r). No new parameter.

| variant | 1: max step F / Cl / Br / I | 2a phys. lowest (min gap) | 2b MAD (n=33) | phys == b2 | I lower diabat MAD / mean (n=20) | H12 required: reachable, median, range |
|---|---|---|---|---|---|---|
| stage 1 | 8.5 / 2.9 / 1.6 / 1.9 | 29/43 (-70.0) | 5.0 | 43/43 | 22.3 / -13.6 | 7, 10.8, 6.4-68.4 |
| R0 | 3.1 / 1.3 / 1.2 / 1.8 | 38/43 (-29.2) | 5.0 | 38/43 | 26.0 / +25.5 | 19, 34.5, 3.0-75.4 |
| R2 | 7.8 / 3.9 / 3.8 / 3.8 | 38/43 (-27.2) | 6.4 | 0/43 | 17.2 / +4.8 | 13, 22.3, 6.0-86.0 |
| R3 | 8.6 / 3.0 / 1.6 / 1.9 | 30/43 (-57.0) | 5.0 | 43/43 | 21.3 / -12.4 | 7, 10.9, 6.4-71.4 |
| R2+R3 | 7.9 / 3.9 / 3.8 / 3.8 | 39/43 (-14.6) | 6.4 | 0/43 | 17.6 / +5.3 | 13, 22.3, 6.1-88.4 |
| R0+R2 | 3.6 / 3.5 / 3.5 / 3.6 | **43/43 (+13.6)** | 6.4 | 0/43 | 39.8 / +39.8 | 20, 47.2, 29.7-94.5 |
| R0+R3 | 3.1 / 1.3 / 1.2 / 1.8 | 40/43 (-16.2) | 5.0 | 38/43 | 26.5 / +26.1 | 19, 34.5, 13.5-78.2 |
| R0+R2+R3 | 3.6 / 3.5 / 3.5 / 3.6 | **43/43 (+22.2)** | 6.4 | 0/43 | 39.9 / +39.9 | 20, 47.2, 32.5-94.6 |
| R0+R2+R3, rho 0.30 | 3.8 / 3.6 / 3.6 / 3.7 | 43/43 (+20.9) | 5.8 | 0/43 | 37.2 / +37.2 | 20, 43.8, 28.5-93.5 |
| R0+R2+R3, rho 0.25 | 3.9 / 3.7 / 3.6 / 3.7 | 43/43 (+18.7) | 5.3 | 0/43 | 34.2 / +34.2 | 20, 40.0, 23.1-93.1 |
| R0+R2+R3, rho 0.20 | 3.9 / 3.8 / 3.6 / 3.7 | 43/43 (+15.1) | 5.1 | 0/43 | 31.4 / +31.4 | 20, 37.0, 16.1-92.7 |

Steps n = 24 per scan (r2SCAN-3c 4.0 / 4.7 / 3.1 / 2.6); gaps and errors kcal/mol; DLPNO as in stage 1.

- **Verdict with the a-priori parameters (R0+R2+R3, rho 0.345):** criterion 1 met (max 3.6), 2a met (43/43, every gap
  >= +22.2), **2b not met (6.4 > 6.0)**. R2 adds a median +1.5 kcal/mol (n = 43, max 4.1 at F_F_F, F- at 2.48 A) to the
  physical complexes, all in the direction of the existing underbinding (mean +4.5 -> +6.1).
- rho 0.30 / 0.25 / 0.20 meet all three, but rho was scanned on the acceptance complexes themselves (n = 33): an in-sample
  choice, not a test. Born-Mayer-type fits of alkali halides give rho of about 0.29-0.34 A (Tosi-Fumi; range quoted from
  memory, not checked), so 0.30 is not unusual, but the decision is the operator's; the PARAM default stays 0.345.
  Training rho on the 4 BH76 reactions (the allowed fallback) is not informative: their complexes are ordered correctly
  already under R0, so they set no lower bound, and their binding favours rho -> 0.
- R3 alone changes little (w of the forced C-C bond at 2.96 A in CN_Cl is still 0.54; near the bond length w = 1); with R0+R2 it widens the
  minimum gap from +13.6 to +22.2 and leaves the physical diabats bitwise unchanged (43/43 in R3 alone).
- Not met: "no loss in the lower-diabat I MAD (22.3)": 39.9 (rho 0.345) / 37.2 (rho 0.30), n = 20. The sign flips: the
  stage-1 lower diabat lay below the reference TS in 13/20 (mean -13.6), now above it in 20/20 (mean +39.9), which is
  what a lower-eigenvalue EVB needs (it can only lower). As a figure of merit for diabats, MAD at H12 = 0 rewards
  diabats that are too low; this criterion and 2a conflict.

Checks: switch off bitwise (md5 of `-dump_gradient`, binary before/after): Cl-CH3-Cl TS revgfnff and gfnff, caffeine,
HO- ... CH3F complex (react mode), 20 fs react MD of that complex (trajectory without the version string, `md.csv`): 6/6;
stage-1 diabat energies before/after 338/338 bitwise; R2/R3 switches without a diabat bitwise the default (energy,
gradient). FD gate, full surface, R0+R2+R3, h 1e-4 A, n = 18 components each: TS diabat A 9.0e-9, F- ... CH3Cl complex
diabat A 8.0e-9, diabat B 9.4e-9 Eh/A. ctest `cli_gfnff_*` + `gfnff_param_fallbacks` 29/29 (GPU test skipped);
`check_gfnff_fallbacks.py` 352 literals OK; `structinv` 205/206, the failure (formic acid TS gfnff rotate 3.66e-8) is the
same value with the binary before the change. Plugin ABI 38 -> 39 (new GFNFF members); GPU: counted CPU fallback (the
existing `vbDiabatActive()` check covers both switches).

Limits: as stage 1; D_Z, r_Z for seven elements only (others are an error); D_Z depends on the b2 preset; R2 acts on one
pair (methyl C, charged partner), not on the H atoms; no MD, no optimisation, GPU never run.

Counter-questions:
- Is 2a met only because R2 is large everywhere? The minimum gap is +13.6 (R0+R2), and R2 at the physical complexes is
  a median 1.5 kcal/mol; refuted by a complex with the charged partner at s <= 1.2 in the physical state (none in the 43: min s = 1.60, I_I_F,
  s = r / (Rcov_C + Rcov_Y) of q0_holdout).
- Is R0 a repair or the removal of a bug? Both: SOFT in a diabat contradicts the integer charges the design asked for;
  without R0 no combination meets 1 (F step 7.8-8.6), with R0 alone 1 and 2b hold and 2a fails 5/43 (all CN/OH/SH vs
  halide, CSR offset differences 52-124 kcal/mol).
- Would R1 still be needed? Not for 2a/2b as measured; the CSR offsets still exceed the gap in those 5 complexes and are
  compensated by R2, so R1 remains the candidate if the TS energies of stage 2 show the CSR imbalance.
- Consequence for stage 2: the coupling required at the TS is now 28.5-94.6 kcal/mol (median 43.8-47.2, n = 20), and h_Z
  from the symmetric TS is 36-95 (n = 7), outside the 1-30 window of criterion 3. The offline EVB with those h_Z gives
  I MAD 11.1-11.5 on the 14 asymmetric DLPNO TS (b2 30.4; in-sample h_Z, information only). Criterion 3 as written
  (h_Z in 1-30) would fail on these diabats.
