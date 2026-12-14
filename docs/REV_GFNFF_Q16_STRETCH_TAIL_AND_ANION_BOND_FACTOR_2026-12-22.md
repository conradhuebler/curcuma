# RWP-Q Q16: source of the flat revgfnff stretch curves, `rev_well_tail_match` (way 1) and `rev_anion_bond_factor` (way 2) (Dec 22, 2026)

> PARAM `rev_well_tail_match` (Weg 1, alle Bindungen) am 2026-12-14 entfernt (Betreiber); der Codepfad bleibt über `rev_well_tail_match_skip_h` (Q17, Preset b2) erreichbar. Befunde unverändert; reproduzieren mit Commit 48919c52.

AI-generated, machine-tested only, not reviewed. Date in the file name follows the RWP-Q series (Q15 = Dec 21). Operator decision: both ways, 1 and 2.
Data: the 14 rigid gas-phase stretch curves of Q15 (`test_cases/revgfnff_q15/q15_ref.json`, DLPNO-CCSD(T)/aug-cc-pVTZ, frames `frames/`), hold-out 3 of F1.24
(n = 20 N/P anions), the 69 tuning anions of the scorecard. Scripts and small results `test_cases/revgfnff_q16/` (run directories `runs_*` not for commit).

**Answer (plain).** The flattening of the revgfnff b2 stretch curves between 1.15 and 1.25 Re comes from the stretched bond's own well in the
`strength` form: its Morse tail, pinned to the Gaussian's curvature, has recovered at the switch end (u = 0.40) only about two thirds of the depth share the
GFN-FF Gaussian has there (CH3NH2 0.29 against 0.45), and the C2 blend walks onto it; Coulomb and nonbonded repulsion fall by 2-6 kcal/mol over that interval
in gfnff and b2 alike and are not the cause; the preset depth parts (pi 0.555, ring4 0.074, ionic 8) change these rises by at most 0.5 kcal/mol. The
parameter-free opt-in `rev_well_tail_match` (Morse range matched to the Gaussian's depth share at the switch end) puts all 7 neutral curves in the factor-1.5
band in react mode (static: 5 of 7, the 2 failures are the inherited P-C/S-C topology cut), and with it V1a holds PA and curves at the same time:
hold-out 3 ratio 0.702 (MAD 18.00 -> 12.64 kcal/mol, 75.3 -> 52.9 kJ/mol) with CH3NH-/(CH3)2N- at 0.94/0.86 of the DLPNO rise. The way-2 factor fit
therefore returns f = 1.0 (= V1a); without the tail match no factor keeps both. Cost: the tail match fails the scorecard rule on AHB21 (+0.33 kcal/mol)
and the PT scans (+0.12/+0.19 largest step), both from X-H bonds of shared-proton structures; BH76 improves by 0.38.

## 0. Pre-registration (written after the step-1 measurement of section 1 and before the correction was built or any number of it was computed)

### Way 1 step 1 (measurement only, done before this section was written)
`q16_terms.py` / `q16_terms_eval.py`: 19 arms x 14 species x 15 frames, static topology, one fresh `-sp` per frame, verbosity-2 term table plus the
`CURCUMA_WELLDUMP` line of the stretched bond. Result in section 1. It names the stretched-bond well of the `strength` form (Gaussian core, C2 switch
at u = (r - r0)/R_cov = 0.20 ... 0.40 into a curvature-pinned Morse tail) as the term that flattens the curves; the design below follows from that
reading, so way 1 is not blind to the 14 curves.

### Way 1 correction (design fixed here)
- Opt-in `-gfnff.rev_well_tail_match` (Bool, default false; false = bit for bit the state of HEAD df1afa39). Only read by the form-6 kernel (well forms
  `sigmapi` and `strength`, i.e. b2). With the switch on the Morse range of the tail is no longer pinned to the Gaussian's curvature
  (a = sqrt(alpha |k_b| / D)) but chosen so that the tail has recovered at the switch end x_e = u2 R_cov the same share of its depth as the GFN-FF
  Gaussian recovers there: (1 - exp(-a x_e))^2 = 1 - exp(-alpha x_e^2), i.e. a = -ln(1 - sqrt(1 - exp(-alpha x_e^2))) / x_e.
- Inputs: alpha = the GFN-FF bond exponent of the pair (pair constant of the reference), R_cov = rcov_i + rcov_j (atomic constants), u2 =
  `rev_well_switch_end` (existing, 0.40). **No new numerical parameter, nothing fitted.** HB softening as now (a_eff = a sqrt(f)). Core (u < 0.20) unchanged,
  so every bond with u < 0.20 keeps its energy and force exactly; per-bond constant, no new derivative.
- Known risk stated before the run: transition-state bonds with u > 0.20 become less bound (barriers rise); BH76, PX13, WCPT18 may move.
- Hold-out: with zero fitted parameters every curve is test data in the fitting sense; but the design was chosen after the decomposition of all 14
  curves (section 1), so the 14 curves are not an independent test of the design choice. Leave-one-species-out is not applicable (nothing to refit).

### Way 1 criteria (counted)
- **K1 curves** (Q15 metric M1, rise = E(1.25) - min E(f <= 1.25), factor-1.5 band 1/1.5 <= rise/rise_DLPNO <= 1.5), the 7 neutral species
  CH3NH2, (CH3)2NH, CH3OH, CH3SH, CH3PH2, N2H4, vinylamine:
  - K1s static arm b2 + X (fresh `-sp` per frame): all 7 in band. Prediction written here: CH3PH2 and CH3SH fail high already in b2 (49.7, 44.9) because of
    the topology cut at f = 1.20 (plain gfnff fails the same way, 53.7 / 55.2); if K1s fails only on these two the cells are labelled "inherited" by the
    Q15 rule and reported, but K1s still counts as not met in the strict reading of the task.
  - K1r react arm B0 + X (Q15 counted mode: topology carried from f = 0.90, `react_check_every 1`): all 7 in band.
  - The 7 anions reported with the same metric, not counted for way 1.
- **K2 scorecard** (`scripts/revgfnff_scorecard.py`, static axes pa, holdout, sentinel, pt, sugar, bitwise; base = `release_m` with `-method revgfnff`):
  no sentinel set (AHB21, CHB6, IL16, PA26, PArel, BH76, W4-11, S66, PCONF21, SCONF) worse than base by more than +0.05 kcal/mol MAD (rule-B tolerance);
  PA anion and cation LOO-MAD and hold-out 1/2 MAD not larger than base x 1.005; PT largest step of no system larger than base + 0.01 (scorecard rule);
  sugar train Spearman not below base. PX13, WCPT18, G21EA, G21IP reported (information rows, as in the scorecard).
- **K3 react MD** (Q13 NVE protocol, `amide_w30` and `mamide_w25`, seeds 42-44, n = 6): B0 + X against B0 run with the same new binary: collapses not more
  than B0 (B0 0/6 in Q13); |median drift| per system not larger than B0's + 0.5 kcal/mol/ps (n = 3 per system; tolerance set here because the seed scatter
  is about 0.5-1 kcal/mol/ps).
- **K4 FD gate** of the assembled surface (central differences, h = 1e-4 A, all coordinates, `-dump_gradient` vs `-sp`): max |ana - FD| <= 1e-6 Eh/A for
  static b2 + X at CH3NH2 f = 1.20 and CH3NH- f = 1.25 (inside the switch window) and f = 1.00; B0 + X carried at CH3NH2 f = 1.20.
- **K5** `ctest -R "cli_gfnff_|gfnff_param_fallbacks"` with CURCUMA=release_m/curcuma: 100 % (GPU tests skipped); `check_gfnff_fallbacks.py` 0 mismatches.
- **K6** switch off (false or absent) bitwise against the HEAD df1afa39 binary (md5 e8651df6): the 975 single points of `q15_bitwise.py` and its MD gates.

### Way 2 design (fixed here)
- Opt-in `-gfnff.rev_anion_bond_factor` (String, default "" = off = bit for bit), e.g. `N:1.15,P:1.05`; only read with `rev_anion_hyb_protonated true`;
  refused together with `rev_anion_hyb_bond_keep true`; elements N, P, O, S allowed (a listed element only acts where the rule fires, i.e. it must also be
  in `rev_anion_hyb_elements`); an unlisted element keeps the V1a value.
- Effect: the rule keeps its sp3 for every consumer (as V1a); only the bond strength of the bonds of a fired site X is interpolated between the V1a
  value (rule hyb) and the reference value (pre-rule hyb): bstrength = b_rule + lambda_X (b_pre - b_rule), lambda_X = (f_X - 1)/(1.2896 - 1). f_X is the
  bond strength the anionic C-N bond gets (1.0 = V1a, 1.2896 = b2 value, the sp3-N/sp2 rule bstren(2) x 1.04 of F1.19, verified in the code). Everything
  else of the bond parameters (r0 shift, bond type, alpha except through bstrength) follows the rule hyb as in V1a. A parameter per element (atom species
  element x valence state x charge state); no group parameter.
- Arm for all way-2 numbers: b2 + V1a (`rev_anion_hyb_protonated true`, `rev_anion_hyb_elements N,P`) + Y(f_N, f_P), counted with X on (b2 + X + V1a + Y),
  reported without X too. O and S are not scanned (V1a does not fire there; F1.23: O/S firing worsens the O/S PA).

### Way 2 fit and criteria
- **Tuning data only**: the 69 tuning anions (35 PA + 14 hold-out 1 + 20 hold-out 2, errors from the scorecard axes pa and holdout) and, for f_N, the
  N-C anion curves. Grid f in {1.00, 1.05, 1.10, 1.15, 1.20, 1.25, 1.2896}; f_N scanned with f_P = 1.0 and f_P with f_N = 1.0 (N and P anions are
  separate element constants; separability checked at the chosen pair).
- Objective: within-element leave-one-out MAD with one constant per element (the scorecard's LOO) over the 69 tuning anions.
- Curve constraint for f_N: rise of CH3NH- and (CH3)2N- (static b2 + X + V1a + Y) inside the factor-1.5 band. Rule: f_N* = the grid value with the
  smallest tuning objective among those that satisfy the constraint on the tuning curve. Leave-one-species-out over the two N-C curves: choose with
  CH3NH- only and test on (CH3)2N-, and the reverse (n = 2 folds); the final f_N uses both curves. f_P* = argmin of the tuning objective alone (the only
  P curve, CH3PH-, is dominated by the static topology cut at f = 1.20 and cannot constrain the bond term).
- **Test data**: hold-out 3 (n = 20 N/P, F1.24 protocol, element constants recomputed on the 69 tuning anions for each arm), the N2H3- and vinylamide
  curves (N, not used in the fit), CH3PH-, CH3O-, CH3S-, and the neutral curves.
- **W1 (counted)**: hold-out 3 MAD ratio against off (frozen b2) at (f_N*, f_P*), with the retained share of the V1a gain
  (MAD_off - MAD_Y)/(MAD_off - MAD_V1a); B1 threshold of F1.24 (<= 0.85) reported as met or not.
- **W2 (counted)**: anion curves CH3NH-, (CH3)2N-, CH3PH-, CH3O-, CH3S- inside the band (static b2 + X + V1a + Y); cut-dominated cells labelled inherited
  as in Q15.
- **W3 (counted)**: does a range of f_N exist on the grid that keeps both N-C anion curves in band and gives hold-out-3 ratio <= 0.85? Answered from
  the full scan (hold-out 3 evaluated at every grid point after f* was fixed; the scan is reported, not used to choose).
- W4 as K4-K6 for Y (FD at the r2SCAN-3c minima of CH3NH-, (CH3)2N-, N2H3- and at CH3NH- f = 1.20, static b2 + X + V1a + Y).

## 1. Way 1 step 1: what flattens the b2 curves (`q16_terms.py`, `q16_terms_eval.py`; `q16_terms_eval.out`)
3990 single points (19 arms x 14 species x 15 frames), binary `release_m` md5 dd006aa9 (switches off = HEAD, section 2 K6). n = 1 curve per cell.

| rise to 1.25 Re, kcal/mol (E(1.25) - E(1.15) in brackets) | DLPNO | gfnff | b2 | b1s | b0 | b2 + well form `gauss` | b2 + `mg3` | b2 + `sigmapi` |
|---|---|---|---|---|---|---|---|---|
| CH3NH2 | 27.3 (14.8) | 27.3 (15.2) | 14.1 (3.4) | 14.1 | 23.9 (12.7) | 24.1 (12.9) | 23.9 | 14.0 |
| (CH3)2NH | 27.2 (14.7) | 24.7 (14.5) | 12.7 (3.7) | 12.7 | 21.2 | 21.6 (12.3) | 21.2 | 12.6 |
| CH3OH | 27.2 (14.7) | 33.2 (20.3) | 19.0 (8.3) | 19.0 | 26.9 | 25.6 (15.1) | 26.9 | 18.6 |
| N2H4 | 26.4 (14.0) | 23.0 (12.5) | 8.6 (0.6) | 8.6 | 11.1 | 19.8 (10.3) | 11.1 | 8.6 |
| vinylamine | 29.0 (16.2) | 34.8 (20.4) | 22.5 (8.6) | 22.8 | 30.2 | 32.6 (18.6) | 30.2 | 22.8 |
| CH3NH- / (CH3)2N- | 22.1 / 24.5 | 31.6 / 31.0 | 14.4 / 16.3 (1.5 / 3.6) | = b2 | 27.6 / 27.1 | 28.5 / 28.3 | 27.6 / 27.1 | 14.3 / 16.2 |
| CH3O- | 24.9 (13.9) | 22.3 | 6.7 (-1.5) | 6.7 | 18.2 | 18.7 | 18.2 | 6.2 |

- **The flattening is the stretched bond's own well in the `strength`/`sigmapi` form (form 6), not the depth, not another term.** Taking the form back
  (`gauss`, or `mg3` = preset b0) restores 6.7-14.1 kcal/mol (28-59 kJ/mol) of the rise on every N-C, O-C and N-N curve; `sigmapi` (same core and tail,
  other depth law) changes it by -0.1 to -0.5. Taking back each other part of b2 one at a time changes these rises by at most 0.5 kcal/mol:
  `rev_well_strength_pi` 0.555 -> 0.40 and `_ring4` 0.074 -> 0 (0.00 on these curves; +0.24/+0.42 on the vinyl pair), `rev_well_strength_ionic` 8 -> 0
  (-0.1 to -0.5), K2, P1-P3, `rev_frag_soft_charge`, `hb_qassist`/`hb_coop_term`, `rev_bond_weight`, `rev_term_weights`, `rev_valence_share`, `rev_over_coord`,
  `rev_blend_repulsion` (all 0.00 on N-C/O-C/N-N). On P-C and S-C the rise is the static topology cut at f = 1.20 (Q15); there `rev_blend_repulsion`
  (+3 to +11) and, for the anions, `rev_frag_soft_charge` (+22 to +29) act on the cut, not on the well.
- Term split (CH3NH2, term(1.25) - term(f_min), gfnff / b2): stretched well 33.75 / 20.61; all other bonds 2.34 / 2.33; nonbonded repulsion -5.19 / -5.19;
  Coulomb -2.26 / -2.26; angle -0.38 / -0.38. Between 1.15 and 1.25 Re: well 16.84 / 5.06, Coulomb -1.78 both, nonbonded repulsion -1.32 both. So the
  "turnover" is the well rising by only 2-6 kcal/mol over that interval while Coulomb and nonbonded repulsion fall by the same 2-6 in both models
  (CH3NH-: well 6.40, Coulomb -4.53, repulsion -1.09, total +1.5; CH3O-: total -1.5).
- Well alone, 1.00 -> 1.25 (offline split with the WELLDUMP r, r0, k_b, alpha of each frame): gfnff Gaussian 32.2-54.3; the same Gaussian at the b2 r0 1.2-7.5
  lower (the r0 part: stage 3a(i) keeps the partner in the CN, so the b2 r0 grows by 0.001-0.016 Bohr where the gfnff r0 shrinks by 0.01-0.12; deliberate,
  roadmap decision 5); b2 well a further 7.9-25.8 lower (form part). Mechanism (read from the kernel, consistent with the numbers): u = (r - r0)/R_cov
  crosses the switch window 0.20-0.40 between f = 1.10 and 1.30 (CH3NH2: R_cov 2.759 Bohr, u = 0.24 at f 1.15, 0.35 at 1.25); the curvature-pinned
  Morse a = sqrt(alpha |k_b|/D) has recovered a smaller share of the depth there than the Gaussian (CH3NH2, g = 1: share at u = 0.40 is 0.29 against 0.45,
  at u = 0.30 0.20 against 0.29; computed from alpha 0.4962 Bohr^-2), and the C2 blend (1 - S) Eg + S Em walks from the steeper curve onto the flatter
  one. With X the same bond gets a = 1.014 instead of 0.704 Bohr^-1.
- Counter-check asked by the method rule ("which measurement would refute this?"): if another term caused the flattening, `gauss`/`mg3` would not restore the
  rise; they restore it, and the tail-match correction (section 2), which changes nothing but the Morse range, restores it too.

## 2. Way 1 correction `rev_well_tail_match` (X)
- Code: PARAM `gfnff.h` after `rev_well_switch_end`; `RevSettings::well_tail_match` (`ff_workspace.h`), read in `gfnff_method.cpp` next to
  `rev_well_switch_end`; `FFWorkspace::prepareWellForms()` form-6 branch (`ff_workspace_gfnff.cpp`): p1 = a = -ln(1 - sqrt(1 - exp(-alpha x_e^2)))/x_e.
  RevSettings layout changes: **plugin ABI 47 -> 48**. GPU: the CUDA rev hybrid evaluates the bond wells on the host (same `prepareWellForms`), so the
  switch reaches it by construction; not run on a GPU. No per-element or per-pair number.

| | criterion | result | met |
|---|---|---|---|
| K1s | static b2 + X, 7 neutrals in band | 5 of 7: CH3NH2 0.97, (CH3)2NH 0.88, CH3OH 1.12, N2H4 0.79, vinylamine 1.08; CH3SH 1.69, CH3PH2 2.01 (topology cut, gfnff 2.08 / 2.17: inherited, as predicted); 0 new failures | no (strict), inherited only |
| K1r | react B0 + X (carried), 7 neutrals in band | 7 of 7: 0.97, 0.88, 0.99, 1.19, 1.11, 0.79, 1.08; median abs ln ratio 0.106 (gfnff 0.182, b2 0.661, B0 0.608) | yes |
| K2 | scorecard vs b2 (`revgfnff_scorecard/q16_X.md`) | AHB21 8.751 -> 9.077 (+0.327 > +0.05); PT largest step fwd 24.16 -> 24.28, bwd 28.11 -> 28.30 (> +0.01); all other counted axes within: BH76 -0.382, PArel -0.152, W4-11 -0.017, PA26 +0.043, CHB6/IL16/S66/PCONF21/SCONF/sugar/hold-outs 1-2 equal, PA anion LOO 28.46 = , cation 24.58 -> 24.57 | **no** |
| K3 | B0 + X NVE, n = 6 | collapses 0/6 (B0 0/6); median drift amide_w30 +0.00 (B0 +0.12), mamide_w25 -0.40 (B0 -0.30, +0.10 < 0.5); plan changes amide 1604 vs 2244 (sum of 3); B0 reproduces the Q13 numbers run by run | yes |
| K4 | FD <= 1e-6 Eh/A | b2 + X CH3NH2 f 1.00 1.0e-8, f 1.20 2.1e-8; CH3NH- f 1.25 4.6e-9; B0 + X CH3NH2 f 1.20 2.1e-8 | yes |
| K5 | ctest | `ctest -R "cli_gfnff_|gfnff_param_fallbacks"` with CURCUMA=release_m/curcuma: 43 passed, 1 GPU test skipped (44 registered incl. new `cli_gfnff_36`); `check_gfnff_fallbacks.py` 387 literals, 0 mismatches | yes |
| K6 | switch off bitwise vs HEAD | `q16_bitwise.py`: 975 SP REF == NEW == NEW + tail_match false == NEW + bond factor without the rule; protonated, V1a (also + factor N:1.0,P:1.0), V1a + bond_keep REF == NEW 975/975; 15 x 2 SP; react MD 20/250 fs on 4 systems: all equal | yes |

- K2 sources (per structure, X - b2, kcal/mol): 47 of 1403 scorecard single points change, all with a bond beyond u = 0.20: BH76 TS fch3fts +22.9,
  hoch3fts +21.2, clch3clts +12.0 (these move BH76 towards the reference), WCPT18 TS +2.1 to +11.5, AHB21 3B +5.9 and 8B +0.9 (complexes with a shared
  proton), PX13 nh3_3_ts +3.8, G21EA EA_20 +10.0. The two failing axes come from X-H bonds of shared-proton structures (AHB21, PT scans); BH76 improves.
- Shape: E(1.25) - E(1.15) with X 10.4-19.2 (DLPNO 14.0-16.7) on the N-C/O-C/N-N curves; no turnover below 1.25 Re in any of them. E(1.60) unchanged in
  static b2 (pure Morse tail region beyond u2 has the same D), so the curves now rise faster up to 1.25-1.30 and approach the same plateau.

## 3. Way 2 `rev_anion_bond_factor` (Y)
- Code: PARAM `gfnff.h` after `rev_anion_hyb_bond_keep`; `GFNFF::parseAnionBondFactor` (static, `gfnff.h`/`gfnff_method.cpp`); the rule fills
  `hybridization_bond` (pre-rule hyb of a fired site) also when Y is set, the `hyb_bond` substitution stays `rev_anion_hyb_bond_keep`'s alone; block after
  the bridge rules in `getGFNFFBondParameters`; constructor check (refusal with bond_keep, range [1.0, 1.2896]); cache key `|anionbf=`. No new member,
  host topology only, no ABI change of its own. 1.2896 = bstren(2) x 1.04 = 1.24 x 1.04 (code read, as F1.19).
- Scan (`q16_w2_scan.sh`, `q16_w2_eval.py`; `q16_w2_eval_X.out`, `_noX.out`; scorecards `revgfnff_scorecard/q16_w2_*`; hold-out 3 `q16_pa_*.json`):

| f_N (f_P = 1.00) | tuning LOO, 69 anions (LOO n = 65) | curve ratio CH3NH- / (CH3)2N-, with X | same without X | hold-out 3 MAD (ratio vs off, 95 % CI) | share of V1a gain kept |
|---|---|---|---|---|---|
| 1.00 (= V1a) | 22.14 | 0.94 / 0.86 | 0.36 / 0.40 | 12.64 (0.702 [0.544, 0.930]) | 1.00 |
| 1.05 | 22.29 | 1.02 / 0.93 | 0.41 / 0.45 | 13.35 (0.742) | 0.87 |
| 1.10 | 22.50 | 1.11 / 1.01 | 0.47 / 0.50 | 14.07 (0.782) | 0.73 |
| 1.15 | 22.99 | 1.20 / 1.09 | 0.52 / 0.55 | 14.79 (0.822) | 0.60 |
| 1.20 | 23.64 | 1.29 / 1.17 | 0.58 / 0.60 | 15.50 (0.861) | 0.47 |
| 1.25 | 24.33 | 1.38 / 1.25 | 0.63 / 0.65 | 16.22 (0.901) | 0.33 |
| 1.2896 | 24.88 (= off) | 1.45 / 1.31 | 0.68 / 0.70 | 16.90 (0.939) | 0.21 |

  f_P (f_N = 1.00): tuning LOO 22.15-22.33, rising with f_P; hold-out 3 P ratio 0.898 (f_P 1.00) -> 1.034 (1.2896); CH3PH- curve 3.08-3.52 (cut, inherited).
  Hold-out 3 off MAD 18.00 kcal/mol (75.3 kJ/mol); tuning and hold-out PA are equilibrium properties, X leaves them unchanged (same numbers with and without X).
- Choice by the registered rule: with X every grid value meets the curve constraint, so **f_N* = 1.00 and f_P* = 1.00, i.e. Y reduces to V1a**; LOSO over the
  two N-C curves gives 1.00 in both folds, test curve in band (0.858, 0.936). Without X only f_N = 1.2896 meets the constraint (0.675 / 0.695), which keeps
  0.21 of the V1a gain (hold-out 3 ratio 0.939).

| | criterion | result | met |
|---|---|---|---|
| W1 | hold-out 3 at (f_N*, f_P*) = (1.00, 1.00) with X | MAD 18.00 -> 12.64 kcal/mol (75.3 -> 52.9 kJ/mol), ratio 0.702 [0.544, 0.930], V1a gain kept 100 %; B1 (<= 0.85) met | yes |
| W2 | anion curves in band, b2 + X + V1a | CH3NH- 0.94, (CH3)2N- 0.86, CH3O- 0.91 in band; CH3PH- 3.08, CH3S- 5.57 (topology cut, gfnff 4.59 / 7.21, inherited); test-only N curves: N2H3- 1.49 (in band, edge), vinylamide 0.92 | inherited only (3 of 5 strict) |
| W3 | a range of f_N with both N-C curves in band and hold-out 3 <= 0.85 | with X: f_N 1.00-1.15 (ratios 0.702-0.822); without X: none (only 1.2896 keeps the curves, ratio 0.939) | yes with X, no without |
| W4 | FD, bitwise, ctest | FD (Y = N:1.15,P:1.15, b2 + X + V1a): CH3NH- 6.4e-9, (CH3)2N- 1.1e-8, N2H3- 1.3e-8 at f 1.00, CH3NH- f 1.20 2.4e-8 Eh/A; end point N:1.0,P:1.0 = V1a 975/975 md5; ctest as K5 | yes |

## 4. Reading and options (agent; decisions are the operator's)
- The b2 curve shape and the PA/curve conflict of V1a have one source: the Morse tail of the `strength` well. With X the conflict disappears on the
  measured data: b2 + X + V1a keeps the full hold-out-3 gain (0.702) and puts CH3NH-, (CH3)2N- (0.94, 0.86) and all five measured N-C/O-C/N-N neutrals in
  band; way 2 is then not needed (its registered fit returns V1a). Without X the conflict is real: no f_N on the grid meets both.
- X fails K2 on two counted axes, both from X-H bonds of shared-proton structures (AHB21 +0.33 kcal/mol MAD, PT largest step +0.12/+0.19) while
  BH76 improves by 0.38; it is therefore not a preset candidate by the registered rule. A variant restricted to bonds without hydrogen (element-pair
  restriction, allowed by the design rule) would leave AHB21/PT/WCPT18 untouched by construction; not built, needs its own pre-registration.
- K1s will not pass in static mode while the P-C/S-C topology cut at f = 1.20 exists (inherited from gfnff); in react mode (B0 + X) all 7 neutrals pass.
- Not run: GPU (X is host-side, reaches the CUDA hybrid by construction; ABI 48), react MD with V1a + X, O/S factors of Y, the scorecard MD axis.

## 5. Late decisions and deviations (named, criteria unchanged)
- REF binary: `release_m` was rebuilt before a copy of the HEAD binary had been made, so REF was rebuilt from df1afa39 in a git worktree with the release_m
  CMake options (md5 395e8f5b, not the Q15 md5 e8651df6; build path and time differ); K6 compares energies and gradients (md5 of `-dump_gradient`).
- K4 B0 + X at CH3NH2 f = 1.20 ran as a fresh single point (Q15 convention: below s = 1 carried = fresh), the pre-registration said carried.
- Way-2 scorecards use the frozen b2 binary as base (the F1.24 constants code checks its md5), as in F1.24/Q15; the K2 scorecard uses `release_m` with
  `-method revgfnff` as base, as registered.
- `q16_w2_eval.py` first printed every cut-dominated failure as "new" because its curve file lacked the gfnff arm; the gfnff curves were merged in and the
  labels changed to "inherited"; no number changed.
- Tuning LOO runs over 65 of the 69 tuning anions (elements with one member have no leave-one-out constant).
- W1 needed no separate joint run: (f_N*, f_P*) = (1.00, 1.00) is V1a bitwise (K6 gate).
- Binaries: all measurements with the build md5 dd006aa9 (copy in `runs_md/`); the CMake re-run for the test registration gave md5 c76342b1 with the same
  source; on it K6 was re-run (975/975 and all MD gates equal) and 28 curves (b2 + X, B0 + X) are identical to dd006aa9; ctest ran on c76342b1.
- `check_docs.py`: 2 known errors (root CLAUDE.md line length, ff_methods CLAUDE.md budget) and 2 "link target not tracked" for this file (no commit).
