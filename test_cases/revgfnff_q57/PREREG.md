# Q57 pre-registration: does one factor of the GFN-FF H-bond term explain the N-acceptor error? (Dec 22, 2026)

Written before any regression of a factor against the error was run. Not changed afterwards; later analyses are marked "post hoc" in the report.
State at writing: the driver `q57_hbdump.cpp` ran on the 22 geometries; the CSV files with per-triple energies and factors exist and were looked at only as a
list of non-zero triple energies (which triple dominates), not against the error e. No new ORCA job; reference data from Q49 and Q54 (`q49_ref_T.json`, `q54_ref_T.json`).

## Data
- n = 22 N...H-OH complexes (6 of Q49, 16 of Q54), geometry = r2SCAN-3c optimum used in Q49/Q54, model gfnff (decisive) and revgfnff b2 (control).
- e_i = E_int(model) - E_int(DLPNO), kcal/mol, as in Q54 (`q54_analyse.py` definitions, same JSON).
- Per complex the "main triple" = the triple with water O as donor A and N as acceptor B with the largest |E| in the list of `getLastHBonds()`
  (`GFNFF::setRecordHBondEnergies`, binary lib = `release_m/libcurcuma_core.a`, the build of the `release_m/curcuma` b7e83126; check: sum of triples = H-bond term of the energy decomposition to 1e-9 Eh, product of the recomputed factors = recorded triple energy to 1e-6 relative).
- Factors of the main triple (kernel `FFWorkspace::calcHydrogenBonds`, cases 2 and 4: E = -rdamp * Q_H * damp_outl * outl_nb * outl_lp * acidity_A * basicity_B * Q_A * Q_B * scale_case):
  f_bas = basicity_B (acceptor basicity); f_QB = Q_B (acceptor charge term); f_acc = basicity_B*Q_B (acceptor side);
  f_aci = acidity_A (donor acidity); f_QA = Q_A; f_QH = Q_H; f_don = acidity_A*Q_A*Q_H (donor side);
  f_rad = rdamp (distance function with short/long damping, uses r_HB, r_AB); f_ang = damp_outl*outl_nb*outl_lp (out-of-line and neighbour factors); f_geo = f_rad*f_ang.
  Not accessible as separate factors: hb_coop and qassist (off in gfnff; for revgfnff the difference to gfnff is reported as a control, the cooperative/charge-assisted terms are separate energy components in the decomposition, `hbcoop`, `hbq`).
  Case scale (0.268 for cases 2 and 4) is constant over the set and not a candidate; the case type (2 or 4) enters only through f_ang/f_rad/f_bas.
- A factor with standard deviation < 1e-9 over the 22 complexes is excluded from the test (its variance share is 0 by construction) and listed.

## Question and criterion (fixed)
One factor "explains" the error if all four hold for the same factor (single linear regression e = a + b f, n = 22, gfnff):
1. R^2 >= 0.70 (in sample);
2. leave-one-out Q^2 = 1 - PRESS/SS_tot >= 0.60;
3. bootstrap (2000 resamples of the 22 complexes, seed 1) 2.5 % quantile of R^2 >= 0.50;
4. selection control: with K tested factors (K after exclusion), the permutation p of max_k R^2 (permute e, 20000, RandomState seed 1) <= 0.05.
If no factor meets all four: verdict "no single factor explains the error"; N acceptors are closed for revgfnff (no parameter change on this evidence). If exactly one meets all four it is named; if several, the one with the highest Q^2, and the remainder reported (collinear factors).
revgfnff b2 is run as control (same table); its verdict must equal that of gfnff, otherwise reported as divergence.

## Reference quantities (not candidates, reported for context)
- R^2 of e on E_HB,int (total intermolecular HB term, as Q54) and on the main-triple energy.
- Share of the sum of squares of e that lies in the non-HB part: e - (E_HB,int - E_HB,int(DLPNO-equivalent unknown)) cannot be formed; only R^2 on the HB term is reported.
- Spearman rank correlation of each factor with e (n = 22).

## Not part of the test
Two- or multi-factor models, log transforms and class-wise fits are post hoc analyses and are marked as such.
Power: at n = 22 a single regression has a null R^2 of about 0.045 on average; R^2 = 0.70 is reached by chance with probability below 1e-4 for one factor (K factors: see criterion 4).
