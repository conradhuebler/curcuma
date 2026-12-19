# RWP-Q Q42: does an ideal coordination number per element (D4 references) order the MOR41 error? Dec 19, 2026

AI-generated evaluation, machine-run, no human review. No source change, no ORCA. Pre-registration `test_cases/revgfnff_q42/PREREG.md`
(written before any table was applied). Scripts and small results: `test_cases/revgfnff_q42/` (`extract_tables.py`, `run_cn.py`,
`analyze_q42.py`, `results_q42.md`, `d4_ref_tables.json`, `cn_gfnff.json`, `q42_rows.json`; `runs_cn/` not for commit). Errors calc - ref in
kcal/mol (4.184 kJ/mol per kcal/mol); n = reactions, MOR41 n = 41 (Q37 energies, binary copy md5 477e49a0).

## Answer in plain words
No. An ideal coordination number taken from the D4 reference data does not order the MOR41 error of b2, and a refit is not justified.
With the counted coordination number (as Q40, 12 registered tests, n = 41) the best case is A with the median table T2: Spearman +0.28
(permutation p 0.077); every other table and feature has |rho| <= 0.26 or a larger p. Registered verdict: "lever dead". The only
table-dependent feature is the absolute deviation A; the signed deficit D is Q40's dCN_M with reversed sign by algebra (below), so it adds nothing.
Secondary reading with the continuous GFN-FF/D4 CN (CN_G): A/T2 rho +0.34 (p 0.031, 95 % interval +0.03 to +0.58, n = 41), "not
decidable" by the rule; it does not pass the Bonferroni threshold (0.0021 for 24 tests) and would explain only a small part of a scatter
whose MAD is 38.7 kcal/mol. No fit was made (rule (e)).

## Source of the ideal numbers (checked, no network)
D4 data are in the repository: `src/core/energy_calculators/dispersion/d4_reference_data_fixed.cpp` (`d4_refn`, `d4_refcovcn`; 365 of 367 entries
for Z = 1-86 equal dftd4 `reference.inc` of the local xtb 6.6.1 build tree, the 2 differences are Sr/Ba, not MOR41 metals) and
`d4_reference_cn_fortran.cpp` (`refcn`, EEQ-type, only reported). Per element: Ru 3 references (0, 1.82, 8.72), Rh 4, Ir 5 (0 ... 4.66), Mo 4
(max 10.78), Pt 3 (max 6.47), Cr 4 (max 9.59), W 3 (max 10.45), Co 4, Mn 3, Fe 3, Ni 4, Pd 3, Ti 4, Al 4 (full table in `results_q42.md`). The
first reference of every metal is the free atom (CN 0). These references serve dispersion weighting (small molecules, hydrides, clusters),
not coordination environments of complexes: T3 values such as Mo 10.8, W 10.4, Ru 8.7 exceed the observed MOR41 counts for most centres, and the
T2 median (Ru, Pt, Pd, Fe, Mn, W 1.5-1.9) is the second reference, a low-coordinate fragment. Tables: T1 = 6, T2 = median, T3 = maximum of refcovcn.

## Method (as registered)
Features per reaction, products minus reactants with coefficients: D = sum over metal atoms (CN_ideal - CN), A = sum of |CN_ideal - CN|.
CN_C = Cordero count at 1.3 (Q40, integer, decides). CN_G = continuous D4/GFN-FF CN printed by the b2 binary copy (`D4_GW_DIAG` line,
`-sp -verbosity 3`, 71 single points of the metal-containing structures, 1 thread each, all 71 atom counts verified; secondary). Spearman, permutation 20000 seed 1,
bootstrap 20000 seed 1, per period 3d n = 9, 4d n = 21, 5d n = 10. Tests: 12 decision (CN_C, 3 tables x 2 features x 2 errors), 24 with CN_G;
Bonferroni 0.0042 and 0.0021. The registered p < 0.01 is looser than Bonferroni.

## Results (whole set, n = 41; rho, permutation p)
Identity check: D + dCN_M = 0 for all 41 reactions and all tables (max deviation 8.9e-16), so D is -dCN_M (rho -0.208, p 0.197 for b2, all tables).
| CN | target | feature/table | rho | p |
|---|---|---|---:|---:|
| C | b2 | A/T1 | -0.184 | 0.248 |
| C | b2 | A/T2 | +0.282 | 0.077 |
| C | b2 | A/T3 | +0.258 | 0.102 |
| C | gfnff | A/T2 (smallest p) | +0.309 | 0.050 |
| G | b2 | A/T2 (smallest p) | +0.339 | 0.031 |
| G | gfnff | A/T2 (smallest p) | +0.319 | 0.042 |
Per period (b2, CN_C): A/T2 3d +0.08 (n = 9), 4d +0.24 (n = 21), 5d +0.82 (p 0.0095, n = 10); A/T1 and D reproduce Q40's 5d +0.82 with sign (reversed for
D); A/T3 5d -0.40 (n = 10). The 5d value is the same two-group split of Q40 (Ir oxidative additions against the -2 reactions) and changes sign
with the table, so it is not a table effect. Verdict by rule: CN_C b2 dead, CN_C gfnff dead, CN_G b2 and gfnff "not decidable" (only A/T2 is open: rho >= 0.3, p >= 0.01).
All per-period values, intervals and the remaining rows: `results_q42.md`.

## Why no ideal number can work here (structural, not only statistical)
1. The signed deficit cancels the table: every element appears equally on both sides of a balanced reaction, so sum CN_ideal drops out. Only the
   absolute deviation can carry table information, and in a reaction that adds a ligand the absolute deviation changes by at most the same dCN.
2. The scale mismatch: observed CN_C of Ru is 5-10 (median 6.0, 16 centres, hapto ligands counted per carbon), CN_G of every metal sits at 2.7-4.4 (D4 CN
   saturates, 71 structures), whereas T3 reaches 10.8. CN_G then separates T2 from T1 only through how far a centre is from 6 against from ~1.5-3.8.
3. Q40 showed that the 10 reactions with unchanged metal coordination range from -92 to +110 kcal/mol, so the offset (+46.9 kcal/mol median, n = 41) is not
   made by the number of neighbours of any centre.

## What a fit would need (rule (e): no fit done)
One CN_ideal per element needs a set where the same element appears with several coordination numbers and a known reference error per bond, e.g. per
metal-ligand bond energies (the Bond term carries the error, Q39, n = 12) instead of one reaction error; with 41 reactions and only Ru 10, Ir 6, Rh 6 and
four elements with 3 reactions, a leave-one-reaction-out fit of 7 parameters has no power (Q40 regression: 37.8 in-sample, 39.5 leave-one-out, against 38.7).

## Late decisions
- CN_G source: the first choice (EEQ block `CN =` line) lists only the first 3 atoms; replaced by the `D4_GW_DIAG` line before any correlation was computed (PREREG states it).
- Rule interpretation: support needs the same sign in 4d and 5d (n >= 8, as written); 3d (n = 9) is reported but does not enter. Not needed, no case reached the whole-set threshold.
- The `refcn` (EEQ-type) tables were not tested (listed as sensitivity; T2/T3 values differ from refcovcn by <= 1.1 for the MOR41 metals except Ti T3, +2.2).
- Reaction 40 (Al + Ti) is in no period group (n = 1), as in Q40.

## Not tested
Oxidation-state- or spin-dependent ideal numbers; ideal numbers per element and valence state (the registered table has one per element); a fit; bond-order
weighted CN; per-bond error decomposition; a second transition-metal set; b2-relaxed geometries (MOR41 gas-phase structures used). Human review pending.
