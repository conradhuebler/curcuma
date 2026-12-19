# RWP-Q Q40: does the MOR41 error of revgfnff b2 depend on the change of metal coordination? (pre-registration)

Registered 2026-12-19 before any coordination number or correlation of this campaign was computed. Source code
unchanged. Criteria below are not edited after the first run; late decisions go to the report section "Late decisions".

## Data
MOR41, 41 reactions (`test_cases/MOR41-testset/reactions.dat`, DLPNO reference), energies of `test_cases/revgfnff_q37/energies_A.json`
(gfnff) and `energies_B.json` (b2, binary md5 477e49a0, no new single points unless a structure is missing). Errors = calc - ref,
kcal/mol (1 kcal/mol = 4.184 kJ/mol).

## Quantities per reaction
(a) error b2, (b) error gfnff, (c) b2 - gfnff,
(d) dCN_M = sum over coefficient-weighted products of the coordination numbers of all metal atoms minus the same for reactants
    (coordination number = number of atoms j with d_ij < 1.3 * (r_cov,i + r_cov,j), Cordero 2008 covalent radii, geometry from
    `mol.xyz` of the MOR41 structure; metal-metal neighbours count; metal = element list of `analyze_q37.py`),
(e) dN(M-L) = same difference for the number of metal-nonmetal pairs inside the same cutoff,
(f) metal element and period (3d, 4d, 5d; Al, if present, listed separately),
control: heavy atoms (non-H) on the product side.
Cutoff factors 1.2 and 1.4 are a robustness check only; the 1.3 result is the registered one.

## Statistics
Spearman rank correlation (average ranks for ties) of (a) and (b) with dCN_M and with dN(M-L); two-sided permutation test, 20000
permutations, seed 1; bootstrap 95 % interval (percentile, 20000 resamples, seed 1, reactions as units) of the Spearman value.
Whole set (n = 41) and per period (n stated; n < 8: no statement). OLS regression error ~ dCN_M: slope in kcal/mol per
coordination step with bootstrap 95 % interval. Residual scatter after regression (MAD of residuals, in-sample, plus leave-one-out
residual MAD) against 38.7 kcal/mol (b2 MAD after median subtraction, Q39, n = 41); report the fraction of MAD explained.
Same correlation with heavy atoms as size control.

## Decision rules (fixed in advance)
- "Lever supported": |Spearman| >= 0.5 and permutation p < 0.01 for the whole set and a consistent sign in every period with n >= 8.
- "Lever dead": |Spearman| < 0.3 or p >= 0.05 (whole set).
- Otherwise "not decidable".
Rule applied to error (a) b2 vs dCN_M as the primary question; (b), dN(M-L) and (c) are reported with the same rule as secondary.
Counter-question stated before the data: what would refute the dependence is |rho| < 0.3 on n = 41; it is measured here.
