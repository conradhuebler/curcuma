# RWP-Q Q15: bond-stretch quality of V1a against DLPNO, and `rev_anion_hyb_bond_keep` (option b) (Dec 21, 2026)
AI-generated, machine-tested only, not reviewed. Date in the file name follows the RWP-Q series (Q14 = Dec 20).
Base B0 = Q12b combination (`react_contact_window_pair true`, `_skip F-H`, `react_corner_consistent true`, `react_undo_energy_consistent true`) on the Q7 react base
(`topology_mode react`, `react_frag_charge_ensemble`, `react_frag_proton_assign`, `disp_c6_fused false`); V1a = `rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P`;
S = `react_frag_heavy_split_blend true`; V1k = V1a + `rev_anion_hyb_bond_keep true`. Binaries: REF = HEAD f3748db8 unchanged (md5 6d92977a), NEW = this change (md5 e8651df6, all
numbers below). Scripts and small results `test_cases/revgfnff_q15/` (run directories `runs_*` not for commit), ctest `cli_gfnff_35`.

**Answer (plain).** Measured against DLPNO-CCSD(T) on rigid gas-phase stretches, V1a makes the anionic C-N bond about 2.8 times too soft at 1.25 Re (CH3NH-: rise
7.9 kcal/mol against 22.1; (CH3)2N- 9.7 against 24.5), which is outside the factor 1.5 band and larger than the GFN2-DLPNO scatter (abs ln ratio 0.92-1.03 against 0.15-0.36).
Most of the softness is not V1a: revgfnff b2 itself (static or react B0) reaches only 0.27-0.78 of the DLPNO rise on the N-C, O-C and N-N curves, neutral or anionic
(N2H3- excepted), because its curves flatten and turn over between 1.15 and 1.25 Re; plain gfnff (0.87-1.43) and GFN2 (1.16-1.43) are within the band there. V1a adds a factor 0.55-0.60 on top. Up to 1.15 Re all
force fields including V1a stay within the band (post hoc, below). The direction of V1a is right: DLPNO puts the anion C-N rise 10-19 % below its neutral acid
(0.81 CH3NH-/CH3NH2, 0.90 (CH3)2N-/(CH3)2NH), b2 puts it 2-28 % above, V1a 44 % / 23 % below (overshoot for CH3NH-). Option (b) keeps the well but loses the PA gain:
hold-out-3 MAD ratio 0.961 instead of 0.702, because the rule acts on the PA almost only through the bond term.

## 0. Pre-registration (written before any Q15 number was computed; unchanged)

### Part 1: bond-stretch curves
- Species (14, gas phase, closed shell): CH3NH-, CH3NH2, CH3PH-, CH3PH2, CH3O-, CH3OH, CH3S-, CH3SH, (CH3)2N-, (CH3)2NH (stretched bond X-C);
  N2H3- / N2H4 (N-N, a heavy-atom bond without C at the site where V1a acts on hydrazides); CH2=CH-NH- / CH2=CH-NH2 (N-C in conjugation; the rule is not
  expected to fire there because the vinyl carbon is not saturated, a control). Agent choice: vinylamide instead of a ring anion, because a ring bond cannot be
  stretched rigidly; a ring case (pyrrolidide) is not covered.
- Geometry: r2SCAN-3c minimum (Q0 jobs A8/A8b/A1/A1n/A9/H13/H13b reused, vinyl species new with the same keywords). Rigid stretch: the fragment on the far side
  of the bond (CH3, the second NH2, the vinyl group) is translated along the bond axis; f = r/Re = 0.90, 0.95, ..., 1.60 (15 frames), Re = r2SCAN-3c distance.
  Reason for rigid instead of constrained relaxation: every method sees identical geometries, so curve differences are energetic only; a constrained DLPNO
  optimisation is not affordable; relaxed react scans would add method-specific topology histories. Cost: rigid curves rise more steeply than relaxed ones,
  for reference and models alike.
- Reference: ORCA 6.1.0 DLPNO-CCSD(T)/aug-cc-pVTZ (aug-cc-pVTZ/C, RIJCOSX AutoAux, TightPNO, TightSCF), RHF, the protocol of the PA references (F1.4),
  so diffuse functions for the anions and the same basis for the neutrals. T1 diagnostic reported; a frame with T1 > 0.03 is flagged (kept, not dropped).
  Second line: GFN2 (`curcuma -method gfn2`).
- Models: `gfnff`; `b2` = `revgfnff` default (static topology); B0; B0+V1a; B0+V1a+S; and the part-2 arms B0+V1k, B0+V1k+S (V1k = V1a + `rev_anion_hyb_bond_keep true`);
  static context arms b2+V1a, b2+V1k. Static arms: one fresh `-sp` per frame. React arms: topology carried forward from f = 0.90 (`-batch_reuse_topology`,
  `react_check_every 1`, what an MD stretch sees) = counted; fresh frames reported.
- Metrics per curve (kcal/mol): M1 rise = E(1.25) - min E over f <= 1.25; M2 inflection f_infl = position of the largest dE/dr (central differences, parabolic
  refinement), and E(1.60) - min E (dissociation-region proxy); M3 RMS of E - E_ref after shifting both curves to their own minimum = 0, over all 15 frames and
  over f <= 1.25; M4 rise(arm)/rise(DLPNO), and for V1a the ratio rise(B0+V1a)/rise(B0) against the ratio rise(DLPNO)/rise(B0) that B0 would need.
- **Criterion "acceptable" (per arm and species):** 1/1.5 <= rise(arm)/rise(DLPNO) <= 1.5. A failing cell is "inherited" if plain gfnff fails the same species in
  the same direction, otherwise "new". An arm is acceptable overall if it has no "new" failure. Reported with it: |ln(rise/rise_DLPNO)| of the arm against
  |ln(rise_GFN2/rise_DLPNO)| (the GFN2-DLPNO scatter), median over species, with n.

### Part 2: `rev_anion_hyb_bond_keep` (opt-in, default false)
- Design (agent decision): with the switch on, the bond-parameter function (`getGFNFFBondParameters`: bsmat bstrength, N sp3/sp2 rule, bbtyp, hyb r0 shift)
  sees the hybridisation of a fired site from before the rule; every other consumer (EEQ dgam/pi detection, angles, torsions, HB) sees the rule's sp3.
  The literal "only EEQ/self-energy/charge" (angles and torsions also at the old value) is not built; the energy-term split of V1a's PA effect is reported instead.
- Counted, part 2:
  - P1 hold-out 3 (n = 20 N/P, F1.24 protocol, element constants of the new arm recomputed on the 69 tuning anions via the scorecard): MAD ratio V1k/off <= 0.85
    (B1 threshold); B2-B4 reported; ratio against V1a 0.702 and off 1.0, and the remaining MAD gain in kcal/mol and kJ/mol, reported.
  - P2 part-1 curves: B0+V1k (+S) acceptable by the part-1 rule on every species where the rule fires.
  - P3 CH3NH- + 25 H2O, Q13 NVT protocol (800 / 1000 K, 2 ps, seeds 42-44, n = 6), B0+V1k+S: max r(N-C) <= 1.7 A in 6 of 6; plan changes <= 20 per run (K1 limit),
    reported twice: all, and without changes that only move a proton between the amide N and a water O (N...H-O bridge).
  - P4 FD gate of the assembled surface (central differences, h = 1e-4 A, all coordinates): max |ana - FD| <= 1e-6 Eh/A at the r2SCAN-3c minima of CH3NH-,
    (CH3)2N- and N2H3- (static revgfnff + V1k) and at f = 1.00 and 1.20 of CH3NH- (B0+V1k+S, carried).
  - P5 `ctest -R cli_gfnff_` with CURCUMA=release_m/curcuma: 100 %. P6 switch off (false or absent) bitwise equal to HEAD f3748db8 (md5 of energy + gradient).

## 1. Part 1 result (`q15_orca.py`, `q15_models.py`, `q15_eval.py`; `q15_ref.json`, `q15_models.json`, `q15_eval.out/.json`)
210 DLPNO single points, all normal termination, 0 SCF warnings (8 parallel 1-core jobs, 3.5 h wall). T1 <= 0.029 for f <= 1.30 in all 14 curves; T1 > 0.03 only at
f >= 1.35 (N2H3-, max 0.057) or f >= 1.50 (CH3NH-, CH3O-, vinylamide, CH3OH, CH3SH, CH3PH-), so M1 (f <= 1.25) is in the reliable range, E(1.60) less so.
One curve per cell (n = 1); summaries give n = 14 species.

| rise to 1.25 Re (kcal/mol), counted modes | DLPNO | GFN2 | gfnff | b2 | b2+V1a | B0 | B0+V1a | B0+V1a+S | B0+V1k | B0+V1k+S |
|---|---|---|---|---|---|---|---|---|---|---|
| CH3NH- (V1a fires) | 22.1 | 31.7 | 31.6 | 14.4 | 7.9 | 14.4 | **7.9** | 7.9 | 14.9 | 14.9 |
| CH3NH2 | 27.3 | 33.2 | 27.3 | 14.1 | 14.1 | 14.1 | 14.1 | 14.1 | 14.1 | 14.1 |
| (CH3)2N- (fires) | 24.5 | 28.5 | 31.0 | 16.3 | 9.7 | 16.3 | **9.7** | 9.7 | 17.1 | 17.1 |
| (CH3)2NH | 27.2 | 31.7 | 24.7 | 12.7 | 12.7 | 12.7 | 12.7 | 12.7 | 12.7 | 12.7 |
| CH3PH- (fires) | 21.4 | 29.2 | 98.2 | 74.2 | 65.9 | 96.2 | 87.9 | 24.4 | 97.7 | 27.5 |
| CH3PH2 | 24.8 | 29.3 | 53.7 | 49.7 | 49.7 | 16.4 | 16.4 | 16.4 | 16.4 | 16.4 |
| CH3O- / CH3OH | 24.9 / 27.2 | 35.4 / 32.3 | 22.3 / 33.2 | 6.7 / 19.0 | = b2 | 6.7 / 14.8 | = B0 | = B0 | = B0 | = B0 |
| CH3S- / CH3SH | 24.0 / 26.5 | 29.3 / 29.0 | 173.1 / 55.2 | 133.7 / 44.9 | = b2 | 162.3 / 18.5 | = B0 | 29.2 / 18.5 | = B0 | 29.2 / 18.5 |
| N2H3- (fires) | 18.9 | 25.0 | 92.4 | 33.9 | 20.4 | 103.8 | 107.6 | 0.7 | 116.5 | 2.3 |
| N2H4 | 26.4 | 30.9 | 23.0 | 8.6 | 8.6 | 8.6 | 8.6 | 8.6 | 8.6 | 8.6 |
| vinylamide / vinylamine | 30.2 / 29.0 | 38.5 / 34.1 | 32.5 / 34.8 | 18.0 / 22.5 | = b2 | = b2 | = b2 | = b2 | = b2 | = b2 |
| acceptable (n of 14); "new" failures | - | 14; 0 | 9; - | 2; 7 | 3; 7 | 2; 9 | 2; 9 | 4; 10 | 4; 7 | 6; 8 |
| median abs ln(rise/DLPNO) | - | 0.184 | 0.216 | 0.623 | 0.730 | 0.634 | 0.843 | 0.634 | 0.634 | 0.465 |

- **Criterion: no force-field arm is acceptable overall; only GFN2 passes all 14.** B0+V1a fails CH3NH- (ratio 0.358) and (CH3)2N- (0.397) as "new" (gfnff 1.43 / 1.26 pass),
  but B0 alone fails the same two cells "new" too (0.653 / 0.664), and 7 further cells (all neutral N-C, O-C, N-N and CH3O-, vinylamide). The V1a part: rise(B0+V1a)/rise(B0)
  0.548 (CH3NH-), 0.598 ((CH3)2N-), 0.914 (CH3PH-), 1.036 (N2H3-); DLPNO would need B0 x 1.53 / 1.51 / 0.22 / 0.18, so for the two N-C anions V1a moves away from the reference.
- GFN2-DLPNO scatter against V1a, abs ln(rise/DLPNO), anions where V1a fires: CH3NH- GFN2 0.36, b2 0.43, B0+V1a 1.03; (CH3)2N- 0.15 / 0.41 / 0.92; CH3PH- 0.31 / 1.24 / 1.41 (gfnff 1.52);
  N2H3- 0.28 / 0.58 / 1.74 (gfnff 1.59). The V1a deviations are 2.9-6.2 times the GFN2 scatter; b2's own are 1.2-4.0 times it.
- At S-C, P-C and N-N (all arms of the GFN-FF family) the rise to 1.25 Re measures a topology cut at f = 1.20 (jump of 60-170 kcal/mol), not the well; S removes it
  (CH3S- 162.3 -> 29.2, CH3PH- 87.9 -> 24.4). The heavy-split blend makes N2H3- flat (0.7) because the revgfnff N-N well is already gone at f = 1.10-1.20 (b2: -1.0 / -2.2 kcal/mol).
- Shape: revgfnff curves (b2 and every react arm) reach a maximum near 1.20 Re and fall afterwards before the cut (CH3NH- b2 15.2 at 1.20, 14.4 at 1.25); DLPNO rises
  monotonically to 62 at 1.60. M3 rms over f <= 1.25: CH3NH- GFN2 5.9, gfnff 5.1, b2 3.8, B0+V1a 5.9; (CH3)2N- 2.5 / 3.4 / 3.5 / 6.3.
- Anion/neutral rise ratio (DLPNO; b2; B0+V1a; B0+V1k): CH3NH- 0.81; 1.02; 0.56; 1.06. (CH3)2N- 0.90; 1.28; 0.77; 1.34. GFN2 0.95 / 0.90. V1a turns the contrast
  in the reference direction and overshoots at CH3NH-.
- **Post hoc (not pre-registered, chosen after seeing the S-C/P-C cut):** rise to f = 1.15 (below every topology cut), factor 1.5 band: GFN2 11/14 (CH3NH- 1.67, CH3PH- 1.55,
  CH3O- 1.64 out), gfnff 11/14, b2 12/14, b2+V1a 12/14 (median ratio 0.854; CH3NH- 7.7 vs 9.8 = 0.79, (CH3)2N- 7.8 vs 11.3 = 0.69), both revgfnff exceptions N2H3- (0.10, V1a 0.00) and
  N2H4 (0.65). The deficit of V1a and of revgfnff sits between 1.15 and 1.25 Re.
- Estimate (arithmetic, not run): the V1a factor 0.548 applied to the gfnff CH3NH- curve would give 17.3 (ratio 0.79, inside the band); on revgfnff b2 it gives 0.36.

## 2. Part 2: `rev_anion_hyb_bond_keep`
- Code: PARAM `gfnff.h` after `rev_anion_hyb_co_fix`; new topology member `hybridization_bond` (per atom the pre-rule hyb of a fired site, -1 elsewhere, empty when off), filled
  in the rule (`determineHybridizationFortran`, new optional out-argument), read by `getGFNFFBondParameters` (lambda `hyb_bond`); cache key `|anionhyb_bk=1`; topology JSON
  export/import. sizeof(GFNFF) changes through `m_cached_topology`: **plugin ABI 46 -> 47**. GPU: host topology and host bond parameters, no device code; not run on a GPU.
- Fault found and fixed during the work: the first build copied the whole hyb vector at the rule, so later topology steps (GEODEP sp2 -> sp3 promotion of pyramidal group-4
  atoms) did not reach the bond term with the switch on (SiH3 radical +18 kcal/mol, scorecard f-axis 389/390). Found by the scorecard before any counted number was used;
  every part-2 number was recomputed with the fixed build (first-build runs in `runs_build1/`); `cli_gfnff_35` carries a methanide check for it (not run against the faulty build).

| | criterion | result | met |
|---|---|---|---|
| P1 | hold-out 3 MAD ratio V1k/off <= 0.85 (n = 20) | **0.961** [0.893, 1.017]; MAD 18.00 -> 17.30 kcal/mol (75.3 -> 72.4 kJ/mol): gain 0.70 kcal/mol (2.9 kJ/mol) against V1a 5.36 (22.4 kJ/mol, ratio 0.702); B2 4.46 <= 4.80 yes, B3 0.821 yes, B4 N 0.938 / P 1.030 yes; verdict of the F1.24 table: not decidable | no |
| P2 | B0+V1k (+S) acceptable on the fired species | B0+V1k: CH3NH- 0.673, (CH3)2N- 0.695 ok; CH3PH- 4.57, N2H3- 6.17 inherited (gfnff 4.59 / 4.89) -> met; B0+V1k+S: CH3PH- 1.285 ok, N2H3- 0.123 "new" | B0+V1k yes, +S no |
| P3 | CH3NH- + 25 H2O, B0+V1k+S, n = 6: r(N-C) <= 1.7 A, plan changes <= 20 | r max 1.590 / 1.612 (s42 800 / 1000 K), 1.531 / 1.568 (s43), 1.640 / 1.581 (s44); plan changes 0 in all 6 (so 0 bridge, 0 other); Q14 B0+V1a+S: 1.614-1.898 A, 30-739; Q13 B0: 1.536-1.622 A | yes |
| P4 | FD <= 1e-6 Eh/A | static V1k: CH3NH- 6.7e-9, (CH3)2N- 1.1e-8, N2H3- 1.3e-8; B0+V1k+S CH3NH- f 1.00 6.7e-9, f 1.20 2.7e-8 | yes |
| P5 | `cli_gfnff_*` + `gfnff_param_fallbacks` | 42 passed, 1 GPU test skipped (43 registered incl. new `cli_gfnff_35`); `check_gfnff_fallbacks.py` 379 literals, no mismatch | yes |
| P6 | off bitwise vs REF | `q15_bitwise.py` (q14 gates): 975 SP REF == NEW == NEW + bond_keep false == NEW + bond_keep true without protonated; V1a REF == NEW + V1a + bond_keep false 975/975; 15 x 2 SP; react MD 20/250 fs (4 systems incl. methylamide-water25 B0+V1a) all equal | yes |

- Why the gain vanishes (`q15_terms.py`, n = 20 hold-out-3 species, mean PA change against off, kcal/mol): V1a Bond -29.04, Angle +0.57, Dihedral +0.64, Inversion -0.07,
  Coulomb +0.08, total -27.81; V1k Bond +0.75 (max 12.6, N2H3-: the pi-system perception moves fpi of other bonds), the rest as V1a, total +1.97. The anionic valence
  state reaches the energy almost only through bstrength (C-N at the site: 1.2896 at sp2, 1.0 at sp3, F1.19); EEQ and charges do not read the hyb of a saturated site.
  The PA gain of V1a and the weakened C-N well are the same parameter.
- Scorecard `test_cases/revgfnff_scorecard/q15_V1k.md` (static axes; not counted): PA anion LOO 28.47 (off 28.46), hold-out 1 32.88 (ratio 1.005), hold-out 2 23.71 (1.006),
  sentinels and PT scans unchanged, neutral bitwise 390/390, anions changed 2/80 (G21EA EA_12/EA_18, as V1a).
- Not run: GPU, react NVE drift axis, P anions in water.

## 3. Reading and options (agent; decisions are the operator's)
- V1a is about 2.8x too soft at 1.25 Re for the two fired N-C anions, but the larger part of the deficit is the revgfnff stage-1 curve shape (N-C/O-C/N-N curves,
  neutral too, 0.27-0.78 of DLPNO, N2H3- excepted; gfnff 0.87-1.43). A judgement of V1a in react depends on whether that curve shape is fixed first.
- Option (b) as built is a clean negative: it keeps the C-N well (and P3) but the PA ratio is 0.961. With the switch on the rule changes mainly the dihedral and the
  pi-perception; a variant that keeps bstrength cannot carry the PA effect in this model. `rev_anion_hyb_bond_keep` stays opt-in; no preset or default proposed.
- Possible next steps (not done): the source of the turnover between 1.15 and 1.25 Re in revgfnff (stage-1 continuous bond order) against these DLPNO curves; V1a on a
  corrected well; or a site-local bond-strength factor between 1.0 and 1.2896 for the anion (per element and valence state) fitted to PA and to the anion/neutral rise ratio
  (would be a new parameter, needs its own hold-out).
- Late decisions: post hoc rise to 1.15 Re (labelled); the "inherited" test uses gfnff as the only yardstick, so a revgfnff-wide deficit counts as "new" for every revgfnff arm;
  P4 frames as fresh single points (below s = 1 the carried topology is the fresh one); vinylamine minimum from a second optimisation (the first ended on the planar NH2
  saddle, one imaginary mode, 0.96 kcal/mol higher); scorecard-based constants for V1k (no prereg table value exists for this arm).
