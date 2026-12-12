# RWP-Q Q17: `rev_well_tail_match_skip_h`, the Q16 tail match without bonds to hydrogen (Dec 23, 2026)
AI-generated, machine-tested only, not reviewed. Date in the file name follows the RWP-Q series (Q16 = Dec 22; written Dec 12, 2026).
Operator decision (after Q16): build a variant of `rev_well_tail_match` that leaves every bond to hydrogen unchanged (no tail match for X-H pairs),
so that AHB21 and the proton-transfer scans stay untouched by construction. Element-pair restriction, allowed by the design rule (no group parameter).
Scripts and small results `test_cases/revgfnff_q17/` (run directories `runs_*` not for commit).

**Answer (plain).** Yes, on the measured data the variant meets the registered scorecard rule: AHB21 and both PT scans are unchanged to the last
printed digit (AHB21 +0.000 kcal/mol MAD, PT largest steps +0.00), no counted axis gets worse (largest increase PA26 +0.004 kcal/mol), and BH76 keeps
-0.328 of the -0.382 kcal/mol gain of the Q16 switch (-1.37 of -1.60 kJ/mol). The curve gains stay complete: every energy on the 14 Q15 stretch curves
is bit-identical to the Q16 tail match, so 7/7 neutral curves are in the band in react mode (median |ln ratio| 0.106), 5/7 static (the 2 failures are
the inherited P-C/S-C topology cut), and V1a with the variant keeps hold-out 3 at 0.702 and CH3NH-/(CH3)2N- at 0.94/0.86 of the DLPNO rise. What is
given up relative to Q16: the WCPT18 (-0.211) and PArel (-0.152) improvements, which came from X-H bonds. In the two react NVE systems the variant does
nothing at all (energies equal to B0 at every printed step, n = 6), which also means K3 says nothing about its MD behaviour beyond "unchanged".

## 0. Pre-registration (written before the switch was built and before any number of it was computed)

### Design (fixed here)
- Opt-in `-gfnff.rev_well_tail_match_skip_h` (Bool, default false; PARAM in `gfnff.h` and the `m_parameters.value(..., false)` fallback agree).
  Only read by the form-6 kernel (`prepareWellForms()`, well forms `sigmapi` and `strength`, i.e. preset b2), like `rev_well_tail_match`.
- Rule per form-6 bond: the Q16 tail-match range a = -ln(1 - sqrt(1 - exp(-alpha x_e^2))) / x_e is used if
  (`rev_well_tail_match` or `rev_well_tail_match_skip_h`) and not (`rev_well_tail_match_skip_h` and one end of the bond is H, Z = 1).
  So `skip_h true` alone = tail match on every bond without an H end; `skip_h true` together with `rev_well_tail_match true` = the same (skip_h wins);
  `skip_h false` = the Q16 behaviour bit for bit. Arm name below: **Xh** (`-gfnff.rev_well_tail_match_skip_h true`), X = Q16 switch.
- H-O is already outside form 6 (`rev_well_mixed_pairs` default H-O keeps the `mixed` core), so in b2 the bonds touched by X and not by Xh are
  C-H, N-H, S-H, P-H, F-H, Cl-H, ... and H-H. No new numerical parameter, nothing fitted.
- RevSettings gets one bool: plugin ABI 48 -> 49. The CUDA rev hybrid evaluates the bond wells on the host (`prepareWellForms`), so the switch reaches
  it by construction; not run on a GPU.

### Predictions (written before the run)
- P1: on the 14 Q15 curves the stretched bond has no H end and every X-H bond stays at u < 0.20, so every Xh curve energy equals the X energy of
  Q16 (|dE| <= 1e-9 Eh per frame); K1s/K1r/K7-curves therefore repeat the Q16 X numbers.
- P2: the AHB21 change of X (3B HF +5.9, 8B +0.9 kcal/mol) and the PT-scan change are X-H bonds, so Xh gives AHB21 change 0.000 and PT largest
  steps equal to b2. BH76 keeps the SN2 part of the X gain (fch3fts, hoch3fts, clch3clts are C-F/C-O/C-Cl), loses the H-transfer part.
- P3: PA and hold-outs are equilibrium properties (Q16: X left them unchanged apart from one species each); Xh: same or fewer changed species.
- Refutation: any curve energy differing from X by more than 1e-9 Eh, or any AHB21/PT change, refutes the reading that Q16's K2 failure is only
  X-H bonds; then the term decomposition below names the source.

### Criteria (counted; K1-K6 as Q16 section 0, applied to Xh)
- **K1s** static b2 + Xh, fresh `-sp` per frame, 7 neutrals CH3NH2, (CH3)2NH, CH3OH, CH3SH, CH3PH2, N2H4, vinylamine: all in the factor-1.5 band
  (rise = E(1.25) - min E(f <= 1.25), Q15 metric M1). Expected failure CH3SH/CH3PH2 (topology cut at f = 1.20, inherited from gfnff) as in Q16;
  counts as not met in the strict reading, labelled inherited.
- **K1r** react B0 + Xh (topology carried from f = 0.90, `react_check_every 1`): all 7 neutrals in band, median |ln ratio| reported.
  None of the 14 curves stretches an X-H bond, so the K1r set has no X-H curve to remove; all 7 count.
- **K2** scorecard (`scripts/revgfnff_scorecard.py`, base = `release_m` with `-method revgfnff` = b2, variant b2 + Xh), the Q16 K2 rule unchanged:
  no sentinel set (AHB21, CHB6, IL16, PA26, PArel, BH76, W4-11, S66, PCONF21, SCONF) worse than base by more than +0.05 kcal/mol MAD;
  PA anion and cation LOO-MAD and hold-out 1/2 MAD not larger than base x 1.005; PT largest step of no system larger than base + 0.01 (fwd and bwd);
  sugar train Spearman not below base. PX13, WCPT18, G21EA, G21IP reported as information rows.
- **K3** react MD, Q13 NVE protocol, `amide_w30` and `mamide_w25`, seeds 42-44 (n = 6): B0 + Xh against B0 (same new binary): collapses not more
  than B0; |median drift| per system not larger than B0's + 0.5 kcal/mol/ps (n = 3 per system).
- **K4** FD gate of the assembled surface (central differences, h = 1e-4 A, all coordinates): max |ana - FD| <= 1e-6 Eh/A for b2 + Xh at CH3NH2
  f = 1.00 and 1.20, CH3NH- f = 1.25, B0 + Xh at CH3NH2 f = 1.20 (fresh, as Q16), plus two cases added here: BH76 `fch3fts` (q -1, heavy bonds beyond
  u = 0.20, Xh acts) and AHB21 `3B` (HF, X acted there, Xh must not).
- **K5** `ctest -R "cli_gfnff_|gfnff_param_fallbacks"` with CURCUMA=release_m/curcuma: 100 % (GPU tests skipped), incl. the new `cli_gfnff_37`;
  `check_gfnff_fallbacks.py` 0 mismatches.
- **K6** switch off bitwise against the HEAD ae05139d binary built in a worktree (REF): the 975 single points of the Q16 gate (REF == NEW absent ==
  NEW + skip_h false), REF + X == NEW + X (+ skip_h false) on the same 975, the 15 x 2 single points and the react MD gates of `q16_bitwise.py`.
- **K7** (reported, compared with Q16): V1a with Xh (b2 + Xh + V1a): hold-out 3 PA ratio (Q16 b2 + X + V1a: 0.702, MAD 12.64 kcal/mol) with element
  constants from the scorecard of b2 + Xh + V1a (69 tuning anions), and the anion curves CH3NH-, (CH3)2N- (Q16: 0.94 / 0.86 of the DLPNO rise).
  Every deviation from the Q16 numbers is named.
- If K2 fails: term decomposition (verbosity-2 term table, Xh - b2) of every scorecard structure that changes on a failing axis, measurement only.

## 1. Code
- PARAM `rev_well_tail_match_skip_h` in `gfnff.h` after `rev_well_tail_match`; `RevSettings::well_tail_match_skip_h` (`ff_workspace.h`), read in
  `gfnff_method.cpp` next to `rev_well_tail_match` with fallback false; form-6 branch of `FFWorkspace::prepareWellForms()` (`ff_workspace_gfnff.cpp`):
  the Q16 range is used if `(tail_match || skip_h) && !(skip_h && (z_i == 1 || z_j == 1))`. Plugin ABI 48 -> 49 (RevSettings layout).
- ctest `cli_gfnff_37_rev_well_tail_match_skip_h` (dimethylamide anion, two frames built in the script: C-N at 1.25 r_e, one C-H at 1.35 r_e):
  off == absent, skip_h + tail_match == skip_h (md5), Xh == X on the C-N frame and > b2 by >= 8 kcal/mol, X != b2 and Xh == b2 on the C-H frame,
  FD on both frames.
- Binaries: NEW `release_m` md5 939aadfd (copy `runs_ref/curcuma_new`, all measurements); REF = HEAD ae05139d built in the worktree
  `../q17_ref` with the `release_m` options (md5 548cd50f); hold-out 3 off arm = frozen b2 `/tmp/curcuma_frozen_f113` (md5 a8c2bedf, as Q16).

## 2. Results

| | criterion | result | met |
|---|---|---|---|
| K1s | static b2 + Xh, 7 neutrals in band | 5 of 7: CH3NH2 0.97, (CH3)2NH 0.88, CH3OH 1.12, N2H4 0.79, vinylamine 1.08; CH3SH 1.69, CH3PH2 2.01 (topology cut, gfnff 2.08 / 2.17: inherited, as predicted); identical to Q16 X | no (strict), inherited only |
| K1r | react B0 + Xh, 7 neutrals in band | 7 of 7: 0.97, 0.88, 0.99, 1.19, 1.11, 0.79, 1.08; median abs ln ratio 0.106 (gfnff 0.182, b2 0.661); identical to Q16 X | yes |
| K2 | scorecard vs b2 (`revgfnff_scorecard/q17_Xh.md`) | AHB21 8.751 -> 8.751 (+0.000, 0 changed); PT largest step fwd 24.16 -> 24.16, bwd 28.11 -> 28.11; BH76 -0.328, W4-11 -0.017, PA26 +0.004; CHB6, IL16, PArel, S66, PCONF21, SCONF equal; PA anion LOO 28.46 =, cation 24.58 =, hold-outs 1/2 ratio 1.000; sugar Spearman 0.686 = | **yes** |
| K3 | B0 + Xh NVE, n = 6 | collapses 0/6 (B0 0/6); median drift amide_w30 +0.12 (B0 +0.12), mamide_w25 -0.30 (B0 -0.30); every step of the six `md.csv` files has the same epot/etot/temperature as B0 (4001 rows each; only the wall-time column differs) | yes (no effect) |
| K4 | FD <= 1e-6 Eh/A | CH3NH2 f 1.00 1.0e-8, f 1.20 2.1e-8; CH3NH- f 1.25 4.6e-9; B0 + Xh CH3NH2 f 1.20 2.1e-8; BH76 fch3fts 9.4e-9; AHB21 3B 8.9e-8 | yes |
| K5 | ctest | 44 passed, 1 GPU skipped (45 incl. `cli_gfnff_37`); fallbacks 0 mismatches (section 4) | yes |
| K6 | switch off bitwise vs REF | `q17_bitwise.py`: 975 SP REF == NEW == NEW + skip_h false == NEW + bond factor without the rule; protonated, V1a (+ factor N:1.0,P:1.0), V1a + bond_keep REF == NEW; **REF + X == NEW + X + skip_h false** 975/975; 15 x 2 SP equal; react MD 20/250 fs on 4 systems equal: ALL EQUAL | yes |
| K7 | V1a with Xh vs Q16 V1a with X | hold-out 3 MAD 18.00 -> 12.64 kcal/mol (75.3 -> 52.9 kJ/mol), ratio 0.702 [0.544, 0.930], B1 met; all 20 species values identical to Q16; CH3NH- 0.94, (CH3)2N- 0.86, CH3O- 0.91, N2H3- 1.49, vinylamide 0.92 (identical energies on all 14 curves) | reported: no deviation in the counted numbers |

- P1 confirmed: on all 14 curves x 15 frames, |E(Xh) - E(X)| = 0 exactly in the arms b2, B0 and b2 + V1a (`q17_curves.json`).
- P2 confirmed: Xh changes 12 of 1402 scorecard single points (`q17_changed_Xh.out`; X changed 47): BH76 fch3fts +22.9, hoch3fts +21.2, clch3clts +12.0,
  fch3clts +1.0, hfch3ts +0.9; G21EA EA_20 +10.0, EA_25 +7.2, EA_21 +0.5; W4-11 cloo +2.1, fo2 +0.3; PX13 hf_2_ts +0.28 (information row, +0.021 MAD);
  PA26 c2f6p +0.12. All of them have a heavy-atom bond beyond u = 0.20 (C-X in the SN2 TSs, O-O/O-Cl/O-F, F...F in the HF-dimer TS); no AHB21 and no
  PT-scan structure moves.
- Deviations from Q16 named: the PA constant of C in the V1a tuning set differs by 1e-7 kcal/mol (one C anion moved by X at the 1e-6 level, not by Xh);
  role-constant ratio 0.42773147 vs 0.42773147 (difference 2e-10). PA cation LOO 24.57 (X) vs 24.58 (Xh = base). WCPT18 -0.211 and PArel -0.152 of X
  are not kept (0.000 with Xh), PX13 +0.316 of X falls to +0.021.
- The display of the scorecard marks the bitwise axis R (neutral 386/390 equal): the four neutral structures that change are W4-11 cloo/fo2, BH76 hfch3ts,
  PX13 hf_2_ts; this axis is a control display and not part of the registered rule.

## 3. Reading and options (agent; decisions are the operator's)
- The Q16 K2 failure was entirely the X-H bonds: removing them leaves every AHB21 and PT energy bit-identical while every stretch-curve energy is
  unchanged. Xh is therefore a preset candidate by the registered rule (all counted axes within, BH76 better by 0.33 kcal/mol), with the V1a curve/PA
  combination of Q16 intact.
- What K3 does not show: in `amide_w30`/`mamide_w25` no heavy-atom bond reaches u = 0.20 within 1 ps, so Xh is inactive there; MD behaviour of the
  tail match on a heavy-atom bond that does stretch (C-N under V1a, SN2) is untested. The Q13 C-N dissociation case is the obvious next MD test.
- X-H stretch curves (N-H, C-H, F-H) keep the flattening of the b2 `strength` well; none of the 14 DLPNO curves measures an X-H bond, so whether X-H
  bonds would need their own treatment is open (no data).
- Not run: GPU (host side, ABI 49), the scorecard MD axis, react MD with V1a + Xh.

## 4. K5 and late decisions
- **K5 met**: `ctest -R "cli_gfnff_|gfnff_param_fallbacks"` with CURCUMA=release_m/curcuma: 44 passed, 1 GPU test skipped (45 registered incl. the new
  `cli_gfnff_37`; log `ctest_gfnff.log`); `check_gfnff_fallbacks.py` 388 literals, 0 mismatches.
- Binary after the CMake re-run for the test registration: md5 796ddf66 (same source as 939aadfd); ctest ran on it; the 28 curves b2 + Xh / B0 + Xh
  are identical on both binaries (max |dE| 0).
- REF: the Q16 REF worktree no longer existed; REF was built again from ae05139d in a worktree (`../q17_ref`, `external/` symlinked to the main
  checkout, FetchContent disconnected; removed after the copy). During the work HEAD moved to 82043f84 (Q18, documents and `test_cases/revgfnff_q18`
  only, no source change), so REF still equals the source state below this change.
- K3 numbers equal B0 to every printed digit; the K3 criterion is met formally, but carries no information about the tail match in MD (section 3).
- Date in the file name: the RWP-Q series uses consecutive dates (Q16 = Dec 22, Q18 = Dec 24); the work was done on Dec 12, 2026.
- `check_docs.py`: 2 known errors (root CLAUDE.md line length, ff_methods CLAUDE.md budget) and 2 "link target not tracked" for this file (no commit).
