# revgfnff: remaining potential, independent review (Dec 25, 2026)

AI-generated review (Claude Fable, reviewer agent), machine-run checks only, not human-reviewed. No source change, no commit, no ORCA,
no network, no MD. Branch `revgfnff`, HEAD `0a56da55`. Units kcal/mol (kJ/mol = x 4.184) unless stated. Every number carries its n and
its source; "today" marks a number produced in this review, everything else is quoted from the named report and was checked against that
report's text or data file where a check is stated. "Not checked" is listed in section F.

Sources read in full: `REV_GFNFF_RULES_OVERVIEW.md` (RO), the findings inventory of Dec 19 with its addendum (INV), the QM/MM lever
matrix (LV), the solvent/charge synthesis (SY), Q37, Q39, Q40, Q41, Q42, Q43, Q44, Q52, Q55, Q56, Q57, M4, M5; heads of Q49, Q53, Q54, the
energetics review of Dec 19, `REV_GFNFF_LEVER_SEARCH_STATIC_2026-11-28.md`, `REV_GFNFF_SIGMA_DEPTH_CV_2026-11-20.md`,
`REV_GFNFF_STAGE3A.md` section 2.11, `TODO.md` sections 1 and 6 (revgfnff items), the memory notes. The new force field is out of scope.

## A. Verdict in five sentences

1. revgfnff b2 has little static accuracy left that a parameter can reach: 42 % of its GMTKN55 WTMAD-2 (32.3 of 76.9, n = 1505, Q37
   table re-summed today) sits in five electron-count sets (G21EA, SIE4x4, PA26, G21IP, DIPCS10) that no force field without an electronic
   state describes, and the Nov 28 lever search already found no rule-clean global lever.
2. What still pays are three things that already exist and were left out or overlooked: the react-mode gradient is inconsistent with
   its energy at a stretched heavy-atom bond (1e-4 to 6e-4 Eh/A, today, n = 1 frame, unchanged by the M4 fix), the zero-parameter
   opt-in `rev_over_partner_weight` lowers WTMAD-2 by 1.16 [0.31, 2.12] on b2 (today, n = 1505), and the opt-in `rev_tm_x_depth` takes
   MOR41 from 56.2 to 36.9 (today, n = 41, in-sample), which Q39, Q40, Q42 and the inventory did not consider.
3. The metal offset is not an offset: it is two classes, 14 oxidative additions at +82.6 and 27 other reactions at +27.9 (today, n = 41);
   the first class has a one-constant lever, the second has none that survived cross-validation.
4. The hybrid-interface error at the FF-MD frame (b2 37 too bound against GFN2, n = 1) is pairwise additive and sits in 8 waters
   hydrogen-bonded to N (86 % of the pair gap, today); about a third of it is the known GFN2 bias, the rest cannot be assigned without a
   correlated reference on those 12 pairs, and no single revgfnff parameter addresses it.
5. Charge-state energetics (ion pair against neutral description, coupling, proton affinities), radicals, the acceptor response of the
   H-bond term and the L-type metal scatter cannot be solved inside revgfnff and should go to the new force field or be dropped.

## B. Ranked levers (10)

Format per lever: mechanism; expected gain; cheapest test with the criterion fixed before the measurement; risk; boundary to the new field.
Core hours are estimates unless a measured time is named.

### B1. React-mode energy/gradient consistency at stretched bonds (defect, not a parameter)

- Mechanism: M4 fixed the per-call Phase-2 EEQ of the plain path (hybridisation before the GEODEP promotion). The react slot, the react
  corners and the ensemble variants keep their own hybridisation arrays (M4 "not covered", `TODO.md` line 13). Probe today on the Q14 frame
  (CH3NH- + 25 H2O, r(N-C) 2.00 A, 6 coordinates of N1 and C2, h = 1e-4 A, script copy of `test_cases/revgfnff_q14/q14_fd_probe.py`):

  | arm | before M4 (md5 b7e83126) | after M4 (`release_m4/curcuma`, md5 ae12cc12) |
  |---|---|---|
  | static revgfnff | 1.92e-4 Eh/A | 1.08e-8 |
  | react, react + B0 | 9.72e-5 | 9.72e-5 |
  | react + ensemble (three arms) | 5.96e-4 | 5.96e-4 |
  | react + ensemble + heavy-split blend | 1.12e-4 | 1.12e-4 |

  At r(N-C) 1.47 A all arms give 4.3e-9 in both binaries. With finite differences from fresh single points (8 printed digits, resolution
  about 5e-5 Eh/A) the react arms give 1.3e-4 and 6.2e-4 in both binaries, so the error is not an artefact of the batch run (n = 1 frame).
  The cause in react mode is a hypothesis (same GEODEP class in the slot inputs); it was not isolated.
- Expected gain: FD error at bond-breaking frames 1e-4 to 6e-4 -> below 1e-6 Eh/A. Effect on NVE drift unknown; in M5 the analogous
  plain-path fix reduced the Etot slope 14 to 160 times on 4 molecules (n = 4). Every react-MD number of Q13 to Q44 was measured with a
  binary that has this error.
- Cheapest test: one Opus session (scratch build that feeds `rev_hyb_eeq` and the pre-Hueckel pi list into the slot, corner and variant
  inputs), then the probe on 7 arms x r = 1.90, 2.00, 2.10, 2.20 (minutes) and `q46_k1_bitwise.py` (975 x 2). **Rule met if** max
  abs(analytic - FD) <= 1e-6 Eh/A in all 7 arms at all 4 distances (30 coordinates each) and the 1950 single-point energies stay bitwise.
  **Refuting observation:** the react arms stay above 1e-5 Eh/A with the corrected inputs; then the cause is the window blend or the
  ensemble weights and the item becomes a located defect with a frame, not a GEODEP follow-up.
- Risk: react trajectories change, so Q21/Q24/Q44 baselines must be re-run before any comparison; none for the static scorecard.
- Boundary: revgfnff only.

### B2. `rev_over_partner_weight` (PW) as a preset candidate

- Mechanism: a hydrogen shared between two heavy atoms counts by its partner's share in the over-coordination sum instead of 1
  (zero fitted parameters, `gfnff.h:557`). E_over is what makes proton-transfer barriers too high (PX13 mean signed error +95.6, n = 13, today).
- Measured today on b2 (binary md5 b7e83126, 2462 single points, 82 s, same harness as Q37; arms A and B reproduce Q37 to 0.00):
  WTMAD-2 76.92 -> 75.76, difference -1.16 [-2.12, -0.31] (n = 1505, bootstrap seed 1, 20000); PX13 102.52 -> 38.50 (n = 13), MB16-43
  291.12 -> 241.51 (n = 43), W4-11 -0.97, WCPT18 -0.45; only loss above 0.05: BHDIV10 +0.31 (n = 10, 24.63 against gfnff 39.89). 82 of
  2462 structures change; MOR41 0 of 95.
- Expected gain: the static number above; it is the largest single static step still available (1.5 % of WTMAD-2).
- Cheapest test: the react protocol of `REV_GFNFF_COMBINED_2026-11-18.md` (180 runs) b2 against b2 + PW on a HEAD build, about 10 to
  15 core hours (not measured), plus rigid S-H contact scans (minutes). **Rule met if** the paired difference of the collapse fraction has
  an upper 95 % bound <= +0.03 (n = 180), no NH3 system collapses at 2000 K, and no S-H...X contact curve loses more than 2 kcal/mol of
  repulsion at >= 2.2 A against b2. **Refuting observation:** the collapse difference excludes 0 on the positive side, as on Oct 17
  (0.033 -> 0.128).
- Risk: the MD record is contradictory (Oct 17: not acceptable; Nov 18 binary: 0.011 [0, 0.028], n = 180; Nov 27: 0.094 against 0.072,
  n = 180); STAGE3A 1.5.2 reports S-H contacts at 2.3 A losing up to 40 kcal/mol of repulsion (not re-checked). PW was selected on
  GMTKN55 (in-sample selection, no fitted number). Interacts with B1 (measure after the fix).
- Boundary: revgfnff only (E_over does not exist elsewhere).

### B3. `rev_tm_x_depth` for transition-metal X-type bonds (question 1)

- Mechanism: GFN-FF gives every metal-ligand sigma bond the same strength; the switch adds one constant D_X per one-electron valence,
  X/L decided by the electron-count parity of the ligand fragment (STAGE3A 2.11). It exists since Nov 18, fitted on MOR41 (D_X 46.5).
- Measured today on b2 (95 single points per arm): MOR41 MAD 56.21 -> 36.85, mean error +46.60 -> +14.85, paired difference -19.36
  [-31.41, -8.20] (n = 41). Only 14 of 41 reactions move, each by exactly 2 D_X (H2, C3H8, C2H6, MeI, AcI, AcCl, I2, PhOH/PhSH/PhSeH
  additions on Ir 6, Rh 3, Ru 3, Mo 1, Pd 1): mean error +82.6 -> -10.4, MAD 25.9. The 27 untouched reactions have mean +27.9, MAD 42.5.
  No 3d reaction moves (0 of 9). Refit of the constant on the b2 basis: 39.75 (MAD 36.37), leave-one-out 37.73.
- Answer to question 1: an element-pair or ligand-element depth was tried in Nov (four ligand types H/halogen/chalcogen/C: fit 29.78,
  2-fold CV 40.31; D_X + D_L: CV 36.65; D_X + CN term: 38.34; STAGE3A 2.11 table). Only the single constant held (CV 34.07 on b0).
  The residual pattern inside the 14 (H2 +29 and +34, C3H8 +24; I2 -34, -20, -20; MeI -22 and -78) repeats the four-type fit that failed
  CV, so a pair table is not supported at n = 14. Q39's own kill criterion (held-out MAD below 38.7) is passed by the constant, narrowly.
- Expected gain: MOR41 -19 (in-sample), nothing on GMTKN55 (no transition metal there). Pt4 + H2: +110.0 -> -5.1 against GFN2 -10.7
  (n = 1, with `sigmapi`, `TODO.md` line 62) is the only out-of-sample hint.
- Cheapest test: 12 to 20 constructed oxidative additions outside MOR41 (Vaska-type and 3d complexes with H2, MeI, Cl2), geometries and
  energies with native `gfn2` (MOR41 MAD against DLPNO about 15, `MOR41_VALIDATION.md`; effect size 2 D_X = 93), a few core hours, no ORCA.
  **Rule met if** MAD against GFN2 with the switch <= 0.6 x MAD without (n >= 12, of which >= 4 with a 3d metal) and the mean signed error
  with the switch lies within +-20. **Refuting observation:** 3d additions over-corrected (mean signed error below -30) or a gain under 20 %.
- Risk: in-sample on the only transition-metal set; blind spot X2 ligands (reactions 4, 40, 41: +154.1, +65.1, -20.0 untouched); 9 sign
  flips (today). The X/L rule is a switch on a ligand-fragment property with one constant, not a table; the operator should confirm that
  this is inside the design rule.
- Boundary: revgfnff only; the reference set would transfer.

### B4. MD hygiene lines for a revgfnff MD preset (inventory A6, A3)

- Mechanism: exact HB/XB lists (`hb_update_force_every 1`, `hb_min_pair_energy_eh 0`) and `dgam_pi_membership true`; b2 sets neither (INV section 0).
- Expected gain: NVE drift -6.9e-4 -> -2.6e-5 Eh/ps (n = 6 against 4, 432 H2O, plain gfnff, INV A6); order invariance on 492 of 2557
  structures (max 1.3, n = 4 orders, INV A3). No accuracy gain.
- Cheapest test: 432 H2O NVE with revgfnff, 4 seeds, with and without the two HB flags, about 1 core hour. **Rule met if** abs(drift)
  falls at least 5 times and the step time rises by at most 10 %. **Refuting observation:** drift unchanged within the seed scatter
  (then revgfnff's drift has another carrier, see B1).
- Risk: cost per step unmeasured; single points unchanged.
- Boundary: shared code, belongs to plain gfnff as well.

### B5. Plan jumps of the react charge ensemble: measure relevance before building V4 (question 3)

- Mechanism: discrete jumps are heavy-atom merges/cuts of the fragmentation (543.7 of 708.3, Q44 arm A, n = 30 runs) and three-partner
  hydrogen swaps (164.6); `react_frag_heavy_split_blend` removes 81 % of the first class but only 3 of 30 runs contain such an event, so
  the registered rule is not met (Q44). V4 (proton partition, Q43) would address the second class and is not built.
- Expected gain: unknown at production temperature; all evidence is from 2000 K, 2 ps. Corner-blend angle/torsion terms carry about
  1 % of the Q21 sum (Q41), so a bond-order-continuous angle or torsion ("topology instead of bond order") has no leverage there.
- Cheapest test: existing binary after B1, cl_w30 and h3o_w30 at 300 and 600 K, 20 ps, 4 seeds, verbosity 3, evaluated with
  `test_cases/revgfnff_q43/q43_discrete.py`; about 5 to 10 core hours. **Rule met (build V4, propose the blend) if** the discrete plan sum
  is >= 1 kcal/mol per 10 ps in at least 2 of 4 cells or a single event exceeds 20. **Refuting observation:** below 0.1 per 10 ps and no
  event above 5 in all cells; then the jump line is closed for revgfnff below 600 K.
- Risk: frequency against yield (largest single plan jump 106.2, Q41; one seed carries 362 of the 442 removed in Q44): judge by sum
  and maximum, never by the median.
- Boundary: the ensemble is revgfnff/gfnff code; the new field has no ensemble.

### B6. Counter-ion placement (question 4)

- Finding: the two registered misses of Q56 are thin. K-c fails in the plain-gfnff S30L-CI cell (9.71 against 9.57); both revgfnff cells
  pass (IL16 33.45 <= 38; S30L-CI 7.592 <= 7.6, margin 0.008). K-e 42 of 44 is one structure (IL16/008) counted in two arms, and there
  the blend lowers the pair error (+9.6 against +16.6).
- Energy level: not wholly unchecked. For the 6 IL16 chloride pairs the same upward shift (+113.8 to +146.2, revgfnff) turns errors of
  -97 to -137 into +9 to +19 against the reference (Q55 4.2, n = 6): the ion-pair description is right against separated ions within the
  known +20 residual. Unchecked is the other side, ion pair against the covalent neutral complex (R3N...HCl); the 7 constructed pairs
  (+99.3 to +174.6) have no reference.
- Is it a revgfnff lever: as an opt-in placement rule yes (charges 8 of 8, IL16 71.07 -> 33.45, S30L-CI 8.68 -> 7.59). Not as a preset
  until the transfer scan below exists. `ion_q2_k` on top is not supported out of sample: after the placement the six S30L-CI chloride
  systems have errors +38.2, -16.1, -0.1, +0.6, -5.9, -4.4 (Q55; 25 and 26 become -3.4, -3.0 in Q56), so at least three of six are
  already over-bound and one attractive constant per ion pair would worsen them (prediction by sign, not run).
- Cheapest test: N...H...Cl transfer scan of (CH3)3N + HCl, 9 points, model with the switch (binary of the worktree `rev_cp`), minutes;
  reference r2SCAN-3c or DLPNO, about 2 core hours (ORCA is an operator decision). **Rule met if** no step above 5 between neighbouring
  points and the ion-pair end within 15 of the reference. **Refuting observation:** a step of 50 or more where Cl becomes an isolated atom.
- Performance side (not checked in code): with the rule the plan has one variant with fixed group charges; the host-side GPU refusal
  (Q55 K9) could then be lifted for static topologies. Charged systems with a multi-variant ensemble fall back to the CPU today (RO 5.2).
- Boundary: the common energy scale of charge states is closed in revgfnff (charge-state line) and belongs to the new field.

### B7. Hybrid interface, receptor + 12 waters (question 5)

- Measured today (`test_cases/revgfnff_q52/geoms/rezeptor_wasser/`, binary md5 b7e83126, per-water pair energies, n = 12 waters, 1 frame each):

  | geometry | method | total | water-water only | sum of 12 receptor-water pairs | rest |
  |---|---|---|---|---|---|
  | r12 (FF-MD) | GFN2 | -30.06 | -1.59 | -29.54 | +1.07 |
  | r12 (FF-MD) | gfnff | -70.41 | +0.34 | -70.57 | -0.18 |
  | r12 (FF-MD) | b2 | -67.14 | +0.34 | -70.39 | +2.90 |
  | r12.opt (GFN2) | GFN2 | -100.06 | -35.31 | -61.12 | -3.63 |
  | r12.opt (GFN2) | gfnff | -99.23 | -30.11 | -68.47 | -0.65 |
  | r12.opt (GFN2) | b2 | -107.29 | -33.95 | -68.57 | -4.76 |

- Cause as far as the data carry: the 37 is pairwise (b2 - GFN2: pairs -40.9, water-water +1.9, rest +1.8). The 8 waters with an O-H...N contact below 2.45 A carry
  -35.2 (86 %; -2.8 to -8.2 each), the 4 without -5.7. b2 equals gfnff in every pair to 0.2; the b2 - gfnff differences of Q52 are
  the water-water part and the non-pairwise rest. At the FF-MD frame 11 of 12 waters have a non-H-bond contact below 2.2 A (water H to a
  C-H or N-H hydrogen or to a carbon), at the GFN2 geometry 1 of 12; the b2 H-bond term sums to -48.6 against +27.9 non-bonded repulsion.
- Tested and refuted today: a general soft wall at water-H...H-C contacts. Rigid scans H2O on CH4 and on a benzene H (n = 2 curves,
  GFN2 reference): gfnff and b2 within 0.2 of GFN2 from 1.8 to 3.0 A. Water H on an aromatic C: b2 1.5 deeper than GFN2 at 2.2 to 2.6 A
  (n = 1 curve), but S66 benzene-water has b2 4.09 against CCSD(T) 3.28 (n = 1, Q37 energies), so most of that gap is GFN2.
- Reference share: GFN2 under-binds O-H...N by 1.55 +- 0.42 per contact at minima (n = 22, SY 2.5): 8 contacts give about 12 of the 37
  (assumes the bias holds off the minimum; not checked). The remaining roughly 25 to 29 have no assigned cause. At the GFN2 geometry the
  N-bound waters are 1.7 too bound per water against GFN2 (n = 6), i.e. about 0 after the same correction.
- Lever: none inside the design rule today. The N basicity and valence-state lines are closed for equilibrium dimers (Q54, Q57); what is
  new is that the gap per N-bound water is 2.5 times larger at the geometry the force field samples (-4.4 against -1.7), with two waters
  bridging two or three N at 2.2 to 2.45 A (-4.8, -8.2). A donor-side saturation of the H-bond sum is a change of functional form.
- Cheapest test: DLPNO pair energies for the 12 waters of r12 on cut-out site models (30 to 40 atoms, protocol of Q49), 20 to 30 core
  hours (operator decision). **Rule met (a geometry-specific defect exists) if** the mean error of the 8 N-bound waters is <= -2.0 and
  correlates with E_HB,int (r >= 0.7) while the 4 others stay within +-1. **Refuting observation:** the error at the FF-MD frame equals the
  equilibrium-dimer error (-1.06 +- 1.65, n = 22) within 1; then the 37 is GFN2 bias plus the known dimer error and the line stays closed.
- Side results: lever-matrix criterion K1, which Q52 left open, holds (water-water gap at r12.opt 5.2 -> 1.4 with b2, 74 %, n = 1); the
  `HB cooperativity` line per receptor-water pair is at most 0.19 (n = 24 pairs), so B12 is harmless for single waters.
- Boundary: the operator decided on Dec 22 not to pursue receptor-water (`TODO.md` section 6). In the hybrid method the practical remedy
  is a system definition (first-shell waters in the QM region), not a force-field parameter. Acceptor response belongs to the new field.

### B8. Sugar conformers: the two repulsion levers of Nov 28 (inventory B9)

- Mechanism: non-bonded repulsion of 1,4 O...O pairs off (rule-clean: sugar Spearman train/test 0.686/0.414 -> 0.736/0.481, n = 174/171,
  SCONF -0.13, UPU23 -0.11) and geminal C...O repulsion x 0.5 (0.788/0.602, SCONF -0.76 with n = 17, UPU23 +0.66 = rule B);
  both emulated on B1s, neither built, the inventory does not list them. Element pair x topological distance, as GFN-FF's own classes.
- Expected gain: the sugar axis only; nothing on WTMAD-2.
- Cheapest test: repeat the emulation on b2 (pair dumps of 345 + 40 structures, one Sonnet session). **Rule met if** test Spearman
  >= 0.48 and no rule A/B violation with n >= 10. **Refuting observation:** the gain disappears on b2 or UPU23 exceeds +0.05.
- Risk: leave-one-sugar-out was 4 of 4 folds for the geminal lever only; UPU23 conflict.
- Boundary: revgfnff; the sugar set transfers.

### B9. X-H tail match (Q38, pre-registered, DLPNO not run)

- Mechanism: the b2 well of X-H bonds is too soft between 1.2 and 1.6 r_e (slope 0.36 to 0.84 of the reference at 1.4 r_e, n = 8 curves,
  energetics review). Costs seen in Q16: AHB21 +0.33, PT +0.12/+0.19.
- Expected gain: unbelegt. PX13 and WCPT18 barriers are too high already (+95.6, +11.7 mean signed, today), which E_over causes (B2); a
  stiffer tail raises them further. So this lever must be judged after B2, not before.
- Cheapest test: the Q38 emulator on b2 + PW (minutes); DLPNO only if the emulation passes (28 core hours, Q38). **Rule met if** PX13,
  WCPT18 and the 36 H-transfer barriers of BH76 (b2 MAD 19.24) do not get worse by more than 0.05 each. **Refuting observation:** any of
  the three rises by more than 1.
- Boundary: functional form of the well; the new field has its own.

### B10. TAUT15 and the three PArel cations

- Mechanism: TAUT15 is a uniform signed error (b2 mean -19.2, the eight largest -27 to -43, n = 15, today), 4.00 of WTMAD-2; PArel
  (5.15 of WTMAD-2, the only large loss against gfnff, +8.46) is carried by four reactions (h2s2o7 +191.7, two c2cl4+ +108.5 and +60.8,
  c2h2f4+ -91.8: 73 % of the error sum, n = 20, today), three of them the cations already named in `TODO.md` (PArel item).
- Expected gain: at most 2 (TAUT15 halved) plus 2 (three cations) of WTMAD-2. Candidates measured Nov 28 on B1s: C(sp2)-N(sp3) depth
  (TAUT15 +13.8, 5 sets worse), X-H hybridisation (10 sets worse): no rule-clean form.
- Cheapest test: term decomposition of the 3 cations (b2 against gfnff, minutes) and the Nov 28 single-lever emulation repeated on b2.
  **Rule met if** leave-one-set-out gain >= 15 (sum of set MADs) with no rule A/B violation. **Refuting observation:** as on B1s.
- Risk: the SIGMA_DEPTH_CV trap (one set carries the gain); three molecules are not a rule.
- Boundary: none; if it fails, drop.

## C. What revgfnff cannot solve

| Point | Evidence | Goes to |
|---|---|---|
| Electron-count sets (G21EA 16.85, SIE4x4 5.40, PA26 5.33, G21IP 3.83, DIPCS10 0.88 of WTMAD-2 76.9) | Q37 table, n = 1505; G21IP/DIPCS10 are a Coulomb class mismatch (Q39) | nothing |
| Radicals: RSE43, W4-11, radical part of BH76RC and BH76 | no spin; free valence closed (Q33: BDE better, RSE43 +16.3) | new field |
| Common energy scale of charge states: ion pair against neutral, coupling w, proton affinities, SN2 Coulomb barrier | Q55 (+99 to +178, n = 7), Q31, EVB line stopped | new field |
| Acceptor response of the H-bond term, curve shape, C-H donors | Q54, Q57 (best factor R2 0.57, n = 22), SY 2.6 | new field |
| MOR41 L-type scatter (27 reactions, MAD 42.5) and X2 ligands | today; D_L and CN laws fail CV (STAGE3A 2.11); no second transition-metal set | nothing until a second set exists |
| D4 transfer (operator idea) | ideal CN from D4 references dead (Q42); the references are hydride and cluster dispersion models, not coordination ideals; dispersion agrees with GFN2 within 0.2 per water (INV C7); full ATM not supported by sign: S30L-CI neutral complexes 1 to 22 have mean error -0.60, MAD 3.18 (today, n = 22), a repulsive three-body term would not lower that (ATM itself not computed) | nothing |
| Angle term 3 times too soft at the SN2 transition state (INV B5, n = 1 scan) | not caused by the rev bond-order weights: `rev_term_weights false` changes 49 of 2462 structures and no set MAD by more than 0.05 (today, n = 1505) | new field (GFN-FF's own damping) |
| MB16-43 (291.1, 1.03 of WTMAD-2) | artificial clusters, engines miss published values by 380 to 400 (Q39) | nothing |
| Cl-H wall (5.2 to 8.3 at 2.0 A, n = 4, Q53) | closed by the operator; the only form is an element-pair term (SY H3) | pair term later or the repulsion of the new field, tested on the Q53 curves |

Inventory status (question 6; INV numbering, levers of this report in brackets):
- Realised in b2 or answered: A1, A2, A13, A20 (Q52), B10, C6 (Q49/Q54).
- Open and cheap: A3 and A6/A7 (lever B4), A8, A10, A11, A21, C3, C8.
- Open with a lever above: INV B2 (lever B3), INV B9 (lever B8), INV B3 (lever B9), INV B11 (lever B5), A4 in part (lever B6).
- Dead or closed on the evidence: A12, A15, A16, A17 as an H-bond factor, A18 as a factor, B1, B4, B7 as a constant (B6), B8, B12, B13.
- No lever known: A5, A9 (plain gfnff only), A14, A19, B5, B6. C1, C2, C4, C5, C7 are reference questions without a revgfnff consequence.

Topology as a lever: for metals the X/L topology rule is the lever that works (B3); for react the relevant topology is the fragmentation
of the charge ensemble (B5), not angles or torsions. The thin EEQ changes speed, not energies (dense = thin to 7e-12 Eh, n = 996, Q48).
Lead time and performance were not measured here (F).

## D. Contradictions and numbers that do not match

1. Q39 ("no lever in b2's current switches") and INV row B2 ("switch: none") against RO row `rev_tm_x_depth` (MOR41 58.49 -> 33.93,
   CV 34.07, n = 41) and today's 56.21 -> 36.85. Q39, Q40 and Q42 do not mention the switch.
2. Q40 ("the error is a common offset, median +46.9, plus scatter") against STAGE3A 2.11 and today: two classes (+82.6, n = 14;
   +27.9, n = 27); Spearman of the b2 error with the change of X valences 0.50, with the coordination change 0.21 (today, n = 41). The
   registered Q40/Q42 verdicts stand for their predictor; the summary sentence does not. That D_X (46.5) is close to the median (46.9)
   is coincidence: D_X acts twice per oxidative addition.
3. STAGE3A 2.11 counts 18 oxidative additions and 20 reactions with no X change (38 of 41); the binary moves 14 reactions today. Not reconciled.
4. Q41 headline (plan changes carry 83 to 100 % of the jump sum) against Q43 (93 to 100 % of that is one-step weight drift, not a
   discontinuity). INV B11 and later texts quote Q41 alone.
5. M4 states that single points are unchanged; that was shown for plain-gfnff gradients (P1) and revgfnff energies (K1). The revgfnff
   `-sp` gradient does change at the stretched C-N frame (error 2.0e-4 -> 3.8e-5 Eh/A with fresh single points, today). The `TODO.md`
   entry "revgfnff FD-Fehler an gedehnter C-N-Bindung, Ursache offen" is therefore explained for the static arm (M4) and open for react.
6. `release_m/curcuma` on disk (md5 c00d1ac8, Dec 22 22:14) still shows the pre-M4 error (1.92e-4, today) and predates commit
   `c7a4cd17`; it is not a build of HEAD. `release_m4/curcuma` has the fix. Measurements should name the binary by md5 and commit.
7. IL16 with ion-pair groups: 19.56 (RO, INV; older binary) and 17.44 (energetics review, `ionpair_aromatic`, b2); SY quotes 17.44
   against 71.07, INV 19.56 against 71.24, neither names the variant.
8. "Ion-pair energy level unchecked" (Q55 briefing, Q56) against Q55 4.2: checked for 6 IL16 pairs against separated ions, unchecked
   against the covalent neutral state (B6).
9. Q56 "K-c failed in 1 of 4 cells" reads as a revgfnff miss; the failed cell is plain gfnff. "K-e 42 of 44" is one structure twice.
10. Q52 reports the receptor set as n = 4 with MAD 12.28 -> 13.43; r12 and r12.opt are one system at two geometries, and the b2 - gfnff
    difference is not in any receptor-water pair (<= 0.2, today) but in the water-water part and the rest.
11. LV W5 quotes the water-water part at the receptor as -31 against -39 (REV_GFNFF_TODO 47); the 12 waters alone at the r12.opt
    geometry give -30.11 (gfnff), -33.95 (b2), -35.31 (GFN2) today. Different definitions probably; not reconciled.
12. Q37 calls ACONF, PNICO23, BUT14DIOL, BHROT27 "worse" (differences <= 0.02); of the 7 "worse" subsets only G21EA (+2.71), C60ISO
    (+2.42) and ICONF (+0.18) are material, and the largest loss by weight, PArel (+1.41 of WTMAD-2), is formally "not distinguishable".

## E. Own calculations

Scripts and small results: `test_cases/revgfnff_restpotential/` (untracked; run directories were in the session scratch). All runs 1
thread, serial. Binaries: `test_cases/revgfnff_q51/curcuma_release_m` (md5 b7e83126) unless stated.

| File | What | n |
|---|---|---|
| `mor.py`, `mor_an.py`, `mor_an.out` | MOR41 b2, b2 + `rev_tm_x_depth 46.5`, b2 + PW; b2 equals Q37 arm B to 0 | 95 x 3 single points, 41 reactions |
| `pw.py`, `pw_an.py`, `pw_an_PW.out`, `pw_an_TW.out` | GMTKN55 with b2 + PW and b2 + `rev_term_weights false`; arms A, B of Q37 re-evaluated (92.52, 76.92) | 2462 x 2 |
| `r12.py`, `r12t.py`, `r12.log`, `r12t.log` | receptor + 12 H2O: per-water pair energies (3 methods), water-only cluster, b2 term split per pair | 2 geometries x 12 waters |
| `hh.py`, `hh.log` | rigid scans of a water H on CH4-H, benzene-H, benzene-C, 9 distances, 3 methods | 3 curves |
| `fd_fresh.py`, `fd_probe.out` | FD probe at r(N-C) 2.00 A, batch and fresh single points, three binaries | 1 frame, 6 coordinates, 7 arms |

## F. Not checked

- The cause of the react FD error (B1); other frames, other bonds, MD consequences. One frame, 6 coordinates.
- PW in any MD, on the sugar set and S30L-CI; the S-H contact statement of STAGE3A 1.5.2.
- `rev_tm_x_depth` with `rev_tm_l_depth`, on any structure outside MOR41, in MD; why 14 and not 18 reactions move.
- The GFN2 bias off the minimum; any correlated reference for the receptor frames; a second frame (n = 1 per geometry).
- Counter-ion branch: nothing was run (no binary of that worktree used); the GPU single-variant argument is a reading of RO 5.2.
- Sugar levers, X-H tail, TAUT15/PArel: quoted from the Nov 28 and Dec 19 documents, not re-measured on b2.
- ATM energies; pprcht or xtb for any item; GPU and ROCm for any lever; lead time, set-up time and step time of revgfnff.
- Q49, Q53, Q54, the energetics review and the lever search were read in part; Q1 to Q36, Q45 to Q48, Q50, Q51, Q58 to Q60 only through
  the changelog lines and RO; the vault was not opened.
- All new numbers come from one machine and one binary per arm; none is human-reviewed.
