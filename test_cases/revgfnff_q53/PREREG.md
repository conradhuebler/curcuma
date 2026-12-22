# Q53 pre-registration: Cl contacts of CHCl3 and chlorides against DLPNO-CCSD(T) (Dec 21, 2026)

Written before any energy was read and before any optimisation or scan. Only a cost probe was run before this file
(see Cost); its energies were not read. Criteria below are not changed afterwards; late decisions are listed in the report.

## Question

Do two GFN2-only findings of the hybrid branch (TODO entries 44 and 45; n = 1 curve, reference GFN2) hold against a
correlated reference: (a) the O-H...Cl(CHCl3) well is 2.1 kcal/mol deeper in gfnff/revgfnff than in GFN2
(-3.05 against -0.99 at 2.5 A); (b) at C-H...Cl 1.9 to 2.0 A GFN2 is 6.1 to 9.4 kcal/mol more repulsive than gfnff.

## Systems (n = 7, small model complexes built here, not from the hybrid frames)

| name | A | B | scan coordinate (H...acceptor) |
|---|---|---|---|
| chcl3_oh2 | CHCl3 | H2O | O-H...Cl (Cl acceptor) |
| ch3cl_oh2 | CH3Cl | H2O | O-H...Cl |
| ch2cl2_oh2 | CH2Cl2 | H2O | O-H...Cl |
| chcl3_chcl3 | CHCl3 | CHCl3 | C-H...Cl |
| chcl3_nh3 | CHCl3 | NH3 | C-H...N (control) |
| hcl_oh2 | HCl | H2O | H-Cl...O (control, bound Cl as donor) |
| h2o_h2o | H2O | H2O | O-H...O (control) |

- Start geometries by `q53_build.py` (Open Babel monomers, linear H...acceptor start), optimum: ORCA 6.1.0 r2SCAN-3c TightSCF Opt, 1 core, neutral singlets.
  An optimum counts only if its H...acceptor distance is < 3.0 A (else a second start is built); the actual contact is reported.
- Scan: B moved rigidly along the H...acceptor line, A and B internally rigid, 9 points 1.6 to 3.2 A in steps of 0.2 A,
  plus the optimum geometry itself (10 geometries per system, 70 in total).
- Reference: DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF (default frozen core), counterpoise
  E_int = E(AB) - E(A in AB basis) - E(B in AB basis), as in Q49 (`q49_orca.py`), 3 jobs per geometry, aug-cc-pVTZ on every atom including Cl.
- Models: gfnff (plain), revgfnff (default preset b2), gfn2; binary copy of `release_m/curcuma` (md5 b7e831264bca42be8f73596ca0e79eeb,
  `binary_md5.txt`), `-sp -verbosity 2 -threads 1`, E_int = E(AB) - E(A) - E(B) on the rigid complex geometry (no CP, no relaxation),
  HB and XB terms from `[RESULT] H-bonds` / `X-bonds`. All energies kcal/mol (1 kcal/mol = 4.184 kJ/mol).

## Metrics and rules (fixed)

- M1: error e = E_int(model) - E_int(DLPNO) per geometry. Reported separately (a) at the optimum geometry, (b) at the scan point 2.0 A
  ("short"; the grid has no 1.9 A, 1.8 A is reported as a second short point), (c) as the minimum of the natural cubic spline over the
  10 points of each curve (well depth, each method at its own minimum), mean +- sd with n.
- M2 ("Cl-H bridge too deep" confirmed) iff, over the O-H...Cl systems (chcl3_oh2, ch3cl_oh2, ch2cl2_oh2; n = 3), the mean well depth
  of gfnff AND of b2 is >= 1.0 kcal/mol deeper than DLPNO AND GFN2 is within 1.0 kcal/mol of DLPNO (mean of |difference|, n = 3).
  Else "not confirmed"; the per-system numbers are reported either way. The mean over 3 systems is a small sample and is stated as such.
- M3 ("repulsion too weak") confirmed iff, at the scan point 2.0 A, gfnff lies >= 3.0 kcal/mol below DLPNO (e <= -3.0) in >= 3 of the
  4 Cl...H systems (chcl3_oh2, ch3cl_oh2, ch2cl2_oh2, chcl3_chcl3). The 1.8 A point is reported as a robustness check, not as the rule.
  Also reported: same for b2, and whether GFN2 is within 3 kcal/mol of DLPNO at 2.0 A (separates "gfnff too attractive" from "GFN2 too repulsive").
- M4 (emulation of `-gfnff.hb_basicity_scale "Cl:f"` from the branch, f = 0.5 and 0.3): the branch binary is not used. The H-bond term of the
  Cl-acceptor triples is scaled: E_int(new) = E_int - (1 - f) * E_HB,int, with E_HB,int = E_HB(AB) - E_HB(A) - E_HB(B). It is exact for the
  three O-H...Cl systems only if E_HB,int comes from Cl-acceptor triples alone (checked: no other acceptor in those complexes except the
  water oxygen as acceptor of the CHCl3 hydrogen, which GFN-FF does not treat as a donor; the check is E_HB of the monomers = 0 and the
  triple list printed at -verbosity 3 where available). For chcl3_chcl3, chcl3_nh3, hcl_oh2 and h2o_h2o no Cl-acceptor triple exists
  (E_HB,int is not scaled); they are listed as unchanged. Outcome: mean e and mean |e| over the three O-H...Cl systems at the optimum and
  at 2.0 A and as well depth, before and after, per f, with n = 3. "hb_basicity_scale Cl helps" iff mean |e| of the well depth over
  the three systems falls for gfnff and b2 and the 2.0 A errors do not worsen by more than 1.0 kcal/mol on average. This emulation
  scales only the HB term; any other effect of the real branch option (for example coupling to cooperativity) is not tested.
- Sample sizes: curves n = 7 (one per system); no statistical test is claimed, the rules are descriptive.

## Cost (from Q49 timings and a cost probe, 1 core each, aug-cc-pVTZ)

Probe on the unoptimised start geometries (energies not read): chcl3_oh2 ab 582 s, a 442 s, b 50 s (398 basis functions);
chcl3_chcl3 a 518 s (ab expected about 1300 s). Per geometry (ab + a + b): chcl3_oh2 0.30 core-h, chcl3_chcl3 about 0.65, chcl3_nh3
about 0.35, ch2cl2_oh2 about 0.2, ch3cl_oh2 about 0.1, hcl_oh2 about 0.05, h2o_h2o about 0.03. Times 10 geometries:
about 17 core-h plus r2SCAN-3c optimisations (< 0.5 core-h). That is <= 25 core-h, so aug-cc-pVTZ is used for all scans
(no aug-cc-pVDZ fallback). Wall time with 4 jobs: about 4.5 h. Rule: stop and report if the estimate exceeds 25 core-h after the first system.
Operating rules: <= 4 of my ORCA jobs at a time, disk free checked before each job (guard 30 GB), stop and report at > 90 % use,
scratch removed after each job, bulky files deleted after the analysis (energies and out.log kept).
