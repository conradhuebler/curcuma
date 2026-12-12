# Q18 pre-registration: generalised Lennard-Jones (n,m) bond well vs gauss / mg3 / strength (b2) / tail_match
Written before any LJ curve was fitted or evaluated (only file layouts and the code formulas were read). AI-generated, machine-tested only.

## Data and definitions
- Reference: `test_cases/revgfnff_q15/q15_ref.json` (DLPNO-CCSD(T), 14 species x 15 frames f = r/Re = 0.90 ... 1.60). Rigid gas-phase stretch.
- Model curves: `test_cases/revgfnff_q16/q16_terms.json` (static, fresh -sp per frame; arms gfnff, b2 = strength, b2_gauss, b2_mg3; per frame the stretched-bond
  well, fc, alpha, r0) and `q16_curves_final.json` (arm `b2+X` = tail_match, static). Energies Eh -> kcal/mol (627.5094740631).
- Metrics exactly as Q15 (`q15_eval.py`): rise = E(1.25) - min E(f <= 1.25) on the 15-frame grid; ratio = rise/rise_DLPNO, band 1/1.5..1.5;
  RMS_form = RMS over all 15 frames of (E - E_min) of the curve minus the same for DLPNO (kcal/mol, shift to own grid minimum), "f = 0.9..1.6".
  Floor: a ratio <= 0.05 (rise <= 0 or tiny) counts as ratio 0.05 (|ln| = 3.0) and is reported.
- Generalised LJ: E(r) = D [ m/(n-m) x^-n - n/(n-m) x^-m ], x = r/r0; minimum -D at x = 1 (normalisation checked numerically in the script);
  curvature at the minimum E''(r0) = D n m / r0^2.
- Element pairs (bond of the stretched pair): N-C n=6 (CH3NH2, CH3NH-, (CH3)2NH, (CH3)2N-, vinylamine, vinylamide), O-C n=2, S-C n=2, P-C n=2, N-N n=2.
  Pairs with n < 3 get no statement; only N-C is evaluated per pair.

## Readings
- A (shape only, against DLPNO): r0 = Re of the DLPNO curve (parabola vertex through the 3 lowest grid points), D from the DLPNO curvature at the
  minimum (parabola, same 3 points): D = k r0^2/(n m). Pure LJ curve, no other terms. A2 (secondary, in-sample amplitude): D least squares on f = 0.9..1.6.
- B1 (primary, like for like): model total with its stretched-bond well replaced: E = E_total(b2) - well_b2(f) + LJ(r; r0_frame, D), r0_frame = the model's dynamic r0
  of that frame (last available r0 after a topology cut), curvature identical to the Gaussian core, D = 2 alpha |k_b| r0^2/(n m) (implied depth reported).
- B2 (secondary): same replacement, D = model strength depth D6, r0 model, curvature free.
- Frames after a topology cut (stretched bond absent from the model): model total unchanged, LJ added with last r0 (inherits the cut; 4 species S-C/P-C cut at f<=1.20).

## Model forms
gauss (k_b exp(-alpha x^2), rebuilt), strength (b2: Gaussian core, C2 switch u = x/R_cov 0.20..0.40, curvature-pinned Morse tail, D = |k_b| g; rebuilt, g from the f = 0.9 frame),
tail_match (a from (1-exp(-a x_e))^2 = 1 - exp(-alpha x_e^2), rebuilt), mg3 (table-driven, not rebuilt: the code arm `b2_mg3` of Q16 is used).
Plausibility: rebuilt total vs recorded arm total, neutrals, relative to the energy rise E(f)-E(0.9) per frame <= 1e-3, else the deviation is named.
The model forms are not fitted (n = 14 curves each; strength/tail_match design saw all 14 curves: not independent, favours them).

## Grids and selection
(a) one (n,m) for all pairs: n in 3..12, m in 2..8, n > m (49 combinations). Selection on the training curves = minimise the mean |ln ratio| over training species,
ties broken by the mean RMS_form. Leave-one-species-out over the 14 species (13 train, 1 test); the 14 test results give the LOSO numbers; the (n,m) chosen per fold are listed.
(b) per element pair: N-C only, LOSO within the pair (5 train, 1 test). Other pairs in-sample, no statement.

## Success rule (fixed)
A form is "better" than tail_match iff median |ln ratio| over its LOSO test curves < median |ln ratio| of tail_match over the same species AND median RMS_form over the same
curves <= that of tail_match. Evaluated separately for A(a) and B1(a) (primary), B1(b), B2 and A2 are information. Verdict "yes" only if A(a) and B1(a) both meet it;
"only in reading X" otherwise; "no" if neither. Also reported without the 4 species with the inherited S-C/P-C cut (n=10).
Counter-question: the rule is refuted if the LOSO median is not below tail_match; the data exist (this analysis). tail_match was built after seeing the 14 curves
(its median is in-sample), the LJ numbers are out-of-sample: stated, not corrected.
Late decisions get a section "Late decisions" in the report.
