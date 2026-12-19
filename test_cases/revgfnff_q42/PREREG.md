# RWP-Q Q42: does an ideal coordination number per element (from D4 references) order the MOR41 error? (pre-registration)

Registered 2026-12-19 before any ideal-number table was applied to a reaction and before any per-centre coordination number was computed.
Source code unchanged. Criteria are not edited after the first run; late decisions go to the report section "Late decisions".
Errors are calc - ref in kcal/mol (4.184 kJ/mol per kcal/mol); n = reactions, MOR41 n = 41.

## (a) Source of the reference coordination numbers
D4 data are present locally (no network). `src/core/energy_calculators/dispersion/d4_reference_data_fixed.cpp` holds `d4_refn` (number of
references per element) and `d4_refcovcn` (covalent reference CN of dftd4, the quantity weighting the D4 CN-Gaussian; auto-extracted from
dftd4 `reference.inc`); `d4_reference_cn_fortran.cpp` holds `refcn` (EEQ-type CN, same references, larger values). The repository tables were
compared with the dftd4 `reference.inc` of a local xtb 6.6.1 build tree (`/home/conrad/order671/xtb-6.6.1/_build/_deps/dftd4-src`): no difference
in 365 of 367 refcovcn entries of Z = 1-86; the 2 differences are Sr and Ba (4th entry, not found by the parse of the local file; neither is a MOR41 metal)
(check run before this file was written). Used for the decision: `refcovcn`, first `refn` entries (the first entry of
every metal is the free atom, CN 0.0, and is part of the list). `refcn` is only reported as a sensitivity table, not tested.
Numbers of references of the MOR41 metals (refn): Ru 3, Rh 4, Ir 5, Mo 4, Pt 3, Cr 4, W 3, Co 4, Mn 3, Fe 3, Ni 4, Pd 3, Ti 4, Al 4 (table
`d4_ref_tables.json`, made by `extract_tables.py`). D4 references are small molecules and hydrides/clusters for dispersion weighting, not
coordination environments of complexes (e.g. Ru 0 / 1.82 / 8.72); whether they can serve as an "ideal" CN is the question, not an assumption.

## (b) Tables CN_ideal(element) for every atom in the metal list of `analyze_q37.py` (same list as Q40)
- T1 = 6 for every metal (control; the present placeholder valence)
- T2 = median of the refcovcn entries of the element (free atom 0.0 included)
- T3 = maximum of the refcovcn entries of the element

## Coordination number (two definitions, per metal atom)
- CN_C (primary, decides): count of atoms j with d_ij < 1.3 (r_i + r_j), Cordero 2008 radii, `mol.xyz` geometry, metal-metal neighbours counted;
  identical to Q40 (`analyze_q40.py`), integer.
- CN_G (secondary, reported with the same statistics, does not decide): the continuous GFN-FF CN of curcuma printed at `-sp -verbosity 3`
  (`D4_GW_DIAG: atom i (Z=..) CN=` line per atom, first occurrence, 4 decimals; the first source tried, the EEQ-block `CN =` line, lists only the first 3 atoms, so it was dropped before any analysis; both agree on ED01 Cr, 3.96218 vs 3.9622), binary copy `test_cases/revgfnff_q37/curcuma_b2` (md5 477e49a0), method revgfnff (b2), one single
  point per unique MOR41 structure, `-threads 1`, up to 4 in parallel. Chosen as secondary because it needs 100-odd new single points
  and its metal values were not inspected beforehand.

## (c) Features per reaction (coefficient c_s of each structure s, products +, reactants -)
- D = sum_s c_s sum_{metal atoms m in s} (CN_ideal(m) - CN(m))   (signed deficit)
- A = sum_s c_s sum_{metal atoms m in s} |CN_ideal(m) - CN(m)|   (absolute deviation)
Derived before computing, stated here as an expectation to be checked numerically: for a balanced reaction every element occurs equally on both
sides, so sum_s c_s sum_m CN_ideal(m) = 0 and **D = -dCN_M identically for every table** (Q40's dCN_M with reversed sign, Spearman -0.21 for
b2, the same for T1, T2, T3). D therefore carries no information about the table; only A can. This is not a result, it follows from
the definition; the numerical check (D + dCN_M = 0 for all 41 reactions, all tables) is part of the run.

## (d) Statistics
Spearman rho (average ranks), two-sided permutation test (20000, seed 1), bootstrap 95 % interval (20000 resamples, seed 1, reactions as
units), errors b2 and gfnff (primary: b2), whole set (n = 41) and per period 3d (n = 9), 4d (n = 21), 5d (n = 10); n < 8: no statement
(reaction 40, Al + Ti, in no period group, as in Q40). Same functions as Q40 (`analyze_q40.py`).
Number of tests: decision family CN_C: 3 tables x 2 features x 2 errors = 12 (of which the 6 D tests are one test repeated, see (c));
Bonferroni threshold 0.05 / 12 = 0.0042. With CN_G added: 24 tests, threshold 0.0021. The operator's rule below uses p < 0.01, which is looser
than Bonferroni; the report states both. Per-period tests (3 x 12 further) are descriptive.

## Decision rules (fixed in advance, primary question: b2 error, CN_C, tables T1-T3, features D and A)
- "Lever supported": for at least one table/feature |rho| >= 0.5 and p < 0.01 in the whole set (n = 41) and the same sign of rho in 4d (n = 21) and
  5d (n = 10). The 3d group (n = 9, also n >= 8) is reported; as written by the operator only 4d and 5d enter the sign condition (interpretation,
  3d sign will be stated whichever way it falls).
- "Lever dead": |rho| < 0.3 or p >= 0.05 for all three tables and both features.
- Otherwise "not decidable".
The same rule is applied to the gfnff error and to CN_G as secondary readings.
Counter-question registered: a refutation is |rho| < 0.3 on n = 41 for A (the only informative feature); it is measured here.

## (e) Refit
Only if "lever supported". Then: one CN_ideal parameter per element with >= 3 reactions (from Q40 counts: Ru 10, Ir 6, Rh 6, Cr 3, Ni 3, Pt 3,
Mo 3), fitted by minimising the MAD of (error - median) over A or D, leave-one-reaction-out (n = 41 folds), LOO MAD against 38.7 (median
subtraction), 37.8 / 39.5 (Q40 regression in-sample / LOO); in-sample against LOO reported side by side (overfitting). Otherwise no fit; the
report only states what a fit would need.

## Additional descriptive output (no test)
Observed CN_C per element in MOR41 (min / median / max over metal centres, n centres) against T2 and T3; correlation between T2/T3/T1-rank
orderings of the elements.
