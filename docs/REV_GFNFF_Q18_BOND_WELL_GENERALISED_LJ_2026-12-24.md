# RWP-Q Q18: generalised Lennard-Jones (n,m) bond well against the DLPNO stretch curves (Dec 24, 2026)
AI-generated, machine-tested only, not reviewed. Analysis of existing data only (no new ORCA run, no src change). Criteria: `test_cases/revgfnff_q18/PREREG.md`, written before any LJ curve was fitted.
Script and results: `test_cases/revgfnff_q18/q18_lj.py`, `q18_lj.out`, `q18_results.json`. Data: 14 rigid gas-phase curves of Q15 (DLPNO-CCSD(T)/aug-cc-pVTZ, 15 frames, f = r/Re = 0.90 ... 1.60), static Q16 arms.

**Answer (plain).** Question of the operator: does a generalised LJ well (the QMDFF bond form, powers below 12-6) follow the DLPNO curves better than gauss, mg3, strength or tail_match?
Two readings give different answers. (A) With r0 and the curvature taken from the DLPNO curve of each species, a pure LJ curve with n = 4, m = 2 (chosen out of sample in 14 of 14 folds) reproduces the
rise to 1.25 Re within 6 % (ratio 0.94-1.06, n = 14) and the whole shape within a median 1.5 kcal/mol (6.4 kJ/mol); tail_match has median 21.5 kcal/mol (90 kJ/mol) on the same curves. By the pre-registered rule LJ is "better" there.
But it needs two numbers per species taken from DLPNO, the implied depth is 141-254 kcal/mol (median 2.2 times the model depth, about twice a C-N or C-O bond energy), and a plain Morse well with the same two DLPNO numbers fits
as well (median RMS 0.40 kcal/mol, depth 102 kcal/mol, post hoc control). So the curves do not single out LJ. (B1) Replacing only the stretched bond's well in the model, with the curvature of the Gaussian core, LJ is far worse:
median |ln ratio| 1.23 against 0.245 for tail_match; the pinned curvature is the problem (the Gaussian core has 0.51 of the DLPNO curvature, median, n = 14), not the form. Verdict by the rule (both readings must pass): **only in reading A**; no case for replacing the b2 well by LJ.

## 1. Forms (from `ff_workspace_gfnff.cpp`, form-6 kernel and Gaussian)
- gauss: E = k_b exp(-alpha x^2), x = r - r0 (k_b < 0, r0 dynamic).
- strength (b2): E = (1 - S)(E_g - dD) + S E_m; E_m = -D (2y - y^2), y = exp(-a x), a = sqrt(alpha |k_b| / D), D = |k_b| g, dD = D - |k_b|; S = 10 t^3 - 15 t^4 + 6 t^5, t = clamp((u - 0.20)/(0.40 - 0.20)), u = x / R_cov, R_cov = rcov_i + rcov_j (atomic radii C 0.75, N 0.71, O 0.64, P 1.09, S 1.04 Angstrom).
- tail_match: same, a = -ln(1 - sqrt(1 - exp(-alpha x_e^2))) / x_e, x_e = 0.40 R_cov.
- mg3: y = exp(-(a x + beta x^2)), table keyed on element pair and bond order (`rev_well_table_v2.h`); not rebuilt, the recorded Q16 arm `b2_mg3` is used.
- LJ(n,m) = D [m/(n-m) x^-n - n/(n-m) x^-m], x = r/r0: minimum -D at x = 1 (numerical check in the script), curvature D n m / r0^2.

Plausibility (rebuilt well plus the recorded rest against the recorded arm total; shape deviation after removing the f = 0.9 offset, relative to the energy span; n = 14, `q18_lj.out` section 1): the well values match the recorded `well`
to 1e-6 Eh for u below the switch. Rebuilt totals within 1e-3 relative: gauss 11 of 14, strength 11 of 14, tail_match 12 of 14 (n = 14). Not met: neutrals CH3OH (gauss 2.8e-2 with a 1.6 kcal/mol drift, strength 4.1e-3, tail_match 3.0e-3; cause not traced) and vinylamine (gauss 0.12 and vinylamide gauss 0.15: the Gaussian arm differs in the other bonds of the vinyl group, not traced; strength 1.4e-3, tail_match 8e-4 meets); anion N2H3- (strength 2.8e-2, tail_match 1.6e-2, frames at f = 1.25-1.30 just before the cut, 2.0 / 1.1 kcal/mol, cause not traced). Per-frame k_b is used because k_b changes after the first topology change. The requested 1e-3 on the neutrals is therefore met for 5 of 7 (gauss, strength) and 6 of 7 (tail_match), not for all. The rise ratios used below are always the recorded arms, not the rebuilt ones.

## 2. Model forms against DLPNO (static, n = 14; metric of Q15: rise to 1.25 Re, band 1/1.5 ... 1.5; RMS_form after shift to the own minimum, f = 0.9 ... 1.6)
| form | median abs ln ratio (n = 14 / 10 without the S-C/P-C cut) | median RMS_form kcal/mol | in band |
|---|---|---|---|
| gfnff | 0.216 / 0.159 | 44.8 | 9/14 |
| gauss (b2_gauss) | 0.272 / 0.188 | 30.9 | 9/14 |
| mg3 | 0.283 / 0.178 | 24.2 | 8/14 |
| strength (b2) | 0.623 / 0.552 | 21.0 | 2/14 |
| tail_match | 0.245 / 0.121 | 21.5 | 9/14 |
The forms are not fitted; strength and tail_match were designed after the same 14 curves (Q16), so these numbers are in-sample for the design.

## 3. LJ (n,m): 49 combinations n 3..12, m 2..8; leave-one-species-out (13 train, 1 test), n = 14 test curves
Training objective: mean abs ln ratio of the training curves, ties broken by mean RMS. Rule: LJ better iff median abs ln ratio < tail_match's AND median RMS <= tail_match's on the same curves.
| reading | picked (n,m) | LOSO median abs ln | tail_match | LOSO median RMS kcal/mol | tail_match | in band | rule |
|---|---|---|---|---|---|---|---|
| A (r0, curvature from DLPNO) | (4,2) in 14/14 folds | 0.036 (n10 0.041) | 0.245 (n10 0.121) | 1.54 (n10 2.34) | 21.5 | 14/14 | met |
| B1 (well replaced, curvature of the Gaussian core, r0 model) | (3,2) in 14/14, grid edge | 1.233 | 0.245 | 25.4 | 21.5 | 1/14 | not met |
| A2 (D least squares, in-sample amplitude, secondary) | (4,3) 14/14 | 0.016 | 0.245 | 0.83 | 21.5 | 14/14 | information |
| B2 (D = model depth, free curvature, secondary) | (5,4) 8, (7,3) 6 | 0.227 | 0.245 | 25.3 | 21.5 | 8/14 | not met (RMS) |
- Element pairs (n per pair: C-N 6, C-O 2, C-S 2, C-P 2, N-N 2; pairs with n < 3 get no statement): reading A within C-N, LOSO (5 train): (4,2) in all folds, median abs ln 0.036 vs tail_match 0.106, RMS 2.31 vs 23.40 (n = 6); B1 within C-N: (3,2), 1.233 vs 0.106 (n = 6). The other pairs agree with the pooled pick in-sample ((4,2) or (3,2) for A), n = 2 each: no statement. A per-pair exponent is not supported: the pooled (4,2) already fits every pair.
- In-sample, reading A (n = 14): (4,2) mean abs ln 0.038 / mean RMS 2.20; (3,2) 0.050 / 6.15; (6,3) 0.217 / 9.20; (8,4) 0.409 / 16.4; (9,6) 0.606 / 21.8; (12,6) 0.770 / 24.8. 12-6 is far off; the useful region is n m = 6 to 12 with small m.
- B1 fails because the curvature is pinned to the Gaussian's: the Gaussian core 2 alpha |k_b| is 0.51 of the DLPNO curvature (median, range 0.39-0.88, n = 14); the total model curve (b2) has 0.80 of it (median, n = 14, one species 12.4 after a topology change). With D = 2 alpha |k_b| r0^2/(n m) the implied LJ depth at (3,2) is 81-139 kcal/mol, close to the strength depth D6 (62-126), so B1 is a fair like-for-like replacement of the b2 well; ratios at 1.25 Re are 0.05-3.3 (one in band).
- S-C and P-C species (4 of 14) inherit the Q15/Q16 topology cut at f = 1.20; all verdicts are the same with and without them (n = 10).

## 4. What the LJ result means
- Reading A is a shape statement about DLPNO: after fixing Re and the curvature, the curve up to 1.6 Re is LJ-like with small powers (n m about 8). Morse is as good (post hoc control, Section 7 of the output: median RMS 0.40 kcal/mol with D 102 kcal/mol; Gaussian well 5.1 kcal/mol; LJ(4,3) with free D 0.83 kcal/mol, D 140 kcal/mol; n = 14 each). The 1.6 Re window is far from the dissociation limit, so it cannot fix the LJ tail power; the implied LJ depth (about 200 kcal/mol for (4,2)) would be wrong by a factor 2 if the curve were extended to dissociation.
- The tail of the model is not the limiting piece in B1; the curvature of the core is. A different form with the Gaussian curvature cannot repair the 0.51 ratio. Whether a curvature correction would pay off is a separate question (the Gaussian curvature balances the repulsion terms of GFN-FF, which were not changed here).

## Late decisions and caveats
- Post hoc, not in PREREG: m = 1 grid extension (in-sample best (5,1) 0.033 / 3.20 over (4,2) 0.038 / 2.20, LOSO pick (5,1) in all folds, median abs ln 0.033), the curvature diagnostics and the Morse/Gaussian control. None changes the verdict. Reading A used a three-point parabola on the 0.05 f grid for r0 and the curvature (anharmonic bias not quantified).
- The shape comparison of reading A is not like for like with the model forms: A uses two DLPNO numbers per species, tail_match none. B1 is the like-for-like test and fails.
- tail_match design saw the 14 curves; the LJ numbers are out of sample for (n,m) only (D and r0 in A come from the curve itself). The (3,2) pick in B1 is on the grid edge; (2,1) was not run for B1.
- The Gaussian core vs DLPNO curvature compares a bond-term curvature with a total-energy curvature; only Section 5b (total) is like for like (0.80).
- Not tested: relaxed scans, other bond types (C-C, C-H, O-H), cations, any real-bond-energy curve beyond 1.6 Re, the QMDFF parameter values themselves (only the functional family was tried), MD behaviour of an LJ well.
