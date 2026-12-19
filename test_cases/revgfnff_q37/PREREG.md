# RWP-Q Q37: static overall balance of revgfnff against gfnff (pre-registration)

Registered 2026-12-19 before any energy of this campaign was computed. Pure measurement, no success threshold.
Source code: unchanged. Nothing in this file is edited after the first run; late decisions go to the report
section "Late decisions".

## Question
Where does revgfnff (preset b2, defaults) stand against plain gfnff on GMTKN55 (WTMAD-2 and per subset),
MOR41 and S30L-CI? Reference: October 2026 values (vault Labor/curcuma rev-gfnff.md, 2026-10-17):
WTMAD-2 gfnff 92.59; revgfnff 122.39 (default then), 103.90 (over-coordination option A), 102.59 (onium rule),
100.37 (partner weighting, opt-in).

## Arms (all `-sp`, defaults otherwise, `-threads 1`, 8 parallel processes, `-gfnff.cache_topology false`,
fresh working directory per structure and arm)
- A: `-method gfnff`
- B: `-method revgfnff` (preset b2, with rev_well_tail_match_skip_h by the preset)
- C: `-method revgfnff -gfnff.rev_preset b1s`
- D: `-method revgfnff -gfnff.rev_preset b0`
Binary: copy of release_m/curcuma, md5 477e49a06c8d398cd3efd451e046e5a5 (not committed).

## Data and measures
- GMTKN55: 55 subsets in 54 directories as on disk (BH76 and BH76RC share a directory), every structure of
  `test_cases/GMTKN55-testset`, charge from .CHRG, spin from .UHF as in scripts/gmtkn55_compare.py (GFN-FF has
  no spin variable; open-shell reactions stay in the totals as in October and are also reported as closed-shell
  only). Reactions and references via scripts/gmtkn55_reactions.py (.res plus upstream CSV, 1505 reactions).
  WTMAD-2 as in that script (upstream statistics.py formula, mean |reference| over subsets fixed from the full
  reference set). Measures: WTMAD-2 total; MAD per subset (kcal/mol) with n = reactions of the subset;
  subset WTMAD-2 contribution; MAD of the 1074 closed-shell reactions.
- MOR41: 41 reactions from 95 structures (reactions.dat, DLPNO reference); MAD, MD, max |error| (kcal/mol).
  Every MOR41 structure is metal-organic; the metal split is therefore the whole set (reported as such).
- S30L-CI: 30 complexes, 90 structures (A, B, AB; coord Bohr to Angstrom, .CHRG honoured), DE = E(AB)-E(A)-E(B)
  against reference_s30lci; MAD, MD, max (kcal/mol).
- Metals: a reaction counts as metal-containing if any participating structure contains an element of
  groups 1-2, d block, f block, Al, Ga, In, Tl, Sn, Pb or Bi. GMTKN55 and S30L-CI are reported with and without
  such reactions (n each). Metals-only statistic of MOR41 = all 41.
- Failed or missing single points: the reaction is unavailable; the count is reported per arm and the paired
  statistics use reactions available in both arms. WTMAD-2 of an arm uses its available reactions per subset
  (as the script does); the count of missing reactions is stated next to it.

## Paired difference B minus A
Per GMTKN55 subset: MAD(B) - MAD(A); total: WTMAD-2(B) - WTMAD-2(A); MOR41 and S30L-CI: MAD(B) - MAD(A).
Bootstrap, fixed seed 1, 20000 repetitions, reactions (or complexes) as units, the same resampled indices for A
and B, stratified by subset for the GMTKN55 total. 95 % interval = 2.5 and 97.5 percentiles. The same difference
is also given for C minus A and D minus A and for B minus C, B minus D (secondary, no separate decision).
No multiplicity correction; with 55 subsets about 3 intervals are expected to exclude 0 by chance.

## Verdict rule (fixed now)
"revgfnff better (worse) than gfnff" on a set or subset means: the 95 % interval of B minus A (MAD or WTMAD-2)
lies entirely below (above) 0. An interval that contains 0 is reported as "not distinguishable". There is no
success threshold. Subsets with n < 10 reactions are listed but their verdict carries the label "n < 10".

## Not covered (stated in advance)
Static single points on reference geometries only (no optimisation, no gradients, no MD, no barrier-specific
analysis beyond what the subsets BH76, BHDIV10, BHPERI, BHROT27, PX13, WCPT18, INV24, RC21 contain); one binary,
one build configuration (FMA contraction as built); no external reference method is run here (xtb not needed).
October numbers come from other binaries and are quoted, not re-derived.
