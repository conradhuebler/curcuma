# Q20 pre-registration: two-term power-law bond well with one curvature factor kappa per element (pair)
Written before any kappa or any two-term curve was fitted or evaluated. Read before writing: Q18 report/script/PREREG, q15_ref.json structure, file layout of the ORCA
Hessians. Seen before writing (model data, not DLPNO fits): nothing beyond the Q18 report numbers (Gaussian core = 0.51 of the DLPNO curvature, median, n = 14). AI-generated, machine-tested only.

## Data, metrics, replacement
- Same 14 DLPNO curves, same static Q16 arms and same rebuilt-well machinery as Q18 reading B1/B2 (`q18_lj.py`): E(f) = E_total(b2)(f) - well_b2(f) + W(f), frames after a topology cut
  inherit the last stretched-bond record. Metrics exactly as Q18/Q15: rise ratio at 1.25 Re (band 1/1.5..1.5, floor 0.05), |ln ratio|, RMS_form f = 0.9..1.6 (kcal/mol, own minimum).
- Per frame (model records): r0 = dynamic r0, D = |fc| g (strength depth D6, g from the f = 0.9 frame), k_g = 2 alpha |fc| (curvature of the Gaussian core). Re and D are fixed by the model.
- New well W(r) = a LJ(n1,m1; r0, D) + (1 - a) LJ(n2,m2; r0, D), same r0 and D in both terms (minimum -D at r0 for any a). Curvature at r0: D (a n1 m1 + (1 - a) n2 m2) / r0^2.
  The single free parameter is kappa: target curvature k = kappa k_g, so a = (kappa k_g r0^2 / D - n2 m2) / (n1 m1 - n2 m2) (per frame, a follows from kappa; no second freedom).
  a outside [0,1] is allowed but flagged ("extrapolated"); the curve must have one minimum at r0 and rise monotonically up to 3 r0, else it is "invalid" (counted, reported).
- Exponent grid (small, fixed): P1 (4,2)+(8,4), P2 (3,2)+(6,3), P3 (4,2)+(12,6). One pair is chosen for all elements (training objective below); no per-pair exponents.
- Control "Morse with free curvature" (same freedom): W = -D (2y - y^2), y = exp(-a x), a = sqrt(kappa k_g / (2 D)); kappa fitted by the same procedure. Reference rows quoted from Q18 (not
  re-fitted): tail_match median |ln| 0.245, median RMS 21.5 kcal/mol (n = 14); B2 (free curvature through (n,m), Q18 LOSO) 0.227 / 25.3.
- kappa per species kappa_i*: the value giving rise ratio exactly 1 (bisection in ln kappa over 0.2..10; no root = reported, species excluded from spreads).

## Fit and validation
- Pooled kappa on a training set: grid ln kappa in [ln 0.25, ln 8], 241 points; objective = mean |ln ratio| of the training curves, ties by mean RMS_form. With the exponent pair
  P1/P2/P3 chosen in the same step by the same objective (so 3 x 241 candidates).
- (G) Global kappa (one for all elements), leave-one-species-out, 14 folds, 13 train, n = 14 test curves. PRIMARY.
- (E) kappa per heteroatom element X in the stretched bond (N: C-N, N-N, n = 8; O 2; S 2; P 2), LOSO within the element: only N is evaluable (7 train); O, S, P: no statement (n < 3).
- (P) kappa per element pair (C-N n = 6 LOSO with 5 train; others n = 2: no statement).
- Also reported without the four species with the inherited S-C/P-C topology cut (n = 10).

## Success rule (fixed)
The two-term well "helps and is universal" iff ALL hold:
 (1) (G) LOSO median |ln ratio| < 0.245 (tail_match, n = 14);
 (2) (G) LOSO median RMS_form <= median RMS_form of tail_match on the same 14 curves (21.5 kcal/mol, Q18);
 (3) kappa spread between element pairs <= factor 2: max/min of the in-sample per-pair medians of kappa_i* over C-N, C-O, C-S, C-P, N-N (n = 6, 2, 2, 2, 2). With n = 2 per pair this
     cannot be resolved statistically; (3) is evaluated numerically and the result is labelled "not decidable" if only n = 2 pairs drive a violation or a pass. Also reported: spread of
     the per-species kappa_i* (max/min, central 80 percent) and spread of the pooled kappa between P1/P2/P3 (information).
Verdict: "yes" if (1)-(3) numerically met; "not met" if (1) or (2) fails; "(1),(2) met, (3) not decidable / violated" is named as such.
Extra question (two-term vs Morse, same freedom): the two-term form shows something additional only if, for the pooled-kappa LOSO AND for the rise-matched kappa_i* curves, its median
|ln ratio| is lower than Morse's AND its tail RMS (f = 1.30..1.60, curves shifted by own minimum over f <= 1.25, kcal/mol) is lower in at least 11 of 14 species (one-sided sign test p = 0.029).
Otherwise: "no evidence for more than Morse". Freedom: 1 kappa per group against 14 curves (or 13 in training) is stated in the report; (E)/(P) have 5-7 training curves per kappa.

## Hessian / frequency part (information)
Reference Hessians: r2SCAN-3c Opt Freq files (`_q0_orca/jobs/*/inp.hess`, `runs_orca/opt_vinyl*/inp.hess`). Rigid-fragment force constant k_rr = u^T H u with u = unit shift of the moved atoms of q15_ref.json along the bond
(the same displacement as the DLPNO scan), compared with the DLPNO curvature (3-point parabola, as Q18 Section 5) and k_g (b2 records, frame f = 1.0). Model frequencies: not available (no curcuma Hessian run here); only
the ratio sqrt(kappa) is stated. No frequency estimate for a model number that does not exist.

Late decisions and post hoc analyses get their own section in the report.
