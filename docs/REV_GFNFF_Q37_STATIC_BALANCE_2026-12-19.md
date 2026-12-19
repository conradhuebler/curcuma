# RWP-Q Q37: static overall balance of revgfnff (b2) against gfnff, Dec 19, 2026

AI-generated measurement, machine-run, no human review. Pre-registration: `test_cases/revgfnff_q37/PREREG.md`
(written before the first energy). Scripts: `run_q37.py`, `analyze_q37.py`; per-structure energies
`energies_{A,B,C,D}.json`; all tables `results_q37.md` (same directory). No source change.

## Setup
Arms (`-sp`, defaults, `-threads 1`, fresh directory per structure, `-gfnff.cache_topology false`): A gfnff,
B revgfnff (b2, includes `rev_well_tail_match_skip_h`), C revgfnff `-gfnff.rev_preset b1s`, D revgfnff
`-gfnff.rev_preset b0`. 2647 single points per arm (GMTKN55 2462, MOR41 95, S30L-CI 90), 0 failures in all
four arms. Binary: copy of `release_m/curcuma`, md5 477e49a0 (its version string reads
`ci-feature-delta-ml-754-g0c1c265b`, i.e. built before HEAD 36d49dd4 (Q36); whether the Q36 commits change b2 results
was not tested). A second run of arm B reproduced all 2647 energies bit for bit. Bootstrap: seed 1, 20000
repetitions, reactions (complexes) as units, same resampling for both arms, GMTKN55 total stratified by subset.
Verdict rule as registered: interval of the difference excludes 0.

## Result (kcal/mol; n = reactions)
| set | n | gfnff (A) | b2 (B) | b1s (C) | b0 (D) | B - A [95 %] |
|---|---:|---:|---:|---:|---:|---|
| GMTKN55 WTMAD-2, all reactions | 1505 | 92.52 | 76.92 | 78.02 | 99.97 | -15.60 [-18.83, -12.34] |
| GMTKN55 WTMAD-2, closed-shell reactions only (factors of the full set) | 1074 | 76.48 | 59.18 | 60.77 | 84.26 | -17.30 [-22.48, -11.62] |
| GMTKN55 MAD, all reactions | 1505 | 93.90 | 82.64 | 83.52 | 92.75 | |
| GMTKN55 reactions without a metal element | 1400 | 81.79 | 72.98 | 73.90 | 82.97 | -8.81 [-10.49, -7.18] |
| GMTKN55 reactions with a metal element | 105 | 255.47 | 211.57 | 211.75 | 223.28 | -43.90 [-81.54, +0.23] |
| MOR41 MAD (all 41 are metal-organic) | 41 | 62.58 | 56.21 | 57.03 | 58.49 | -6.37 [-15.74, +1.25] |
| S30L-CI MAD | 30 | 10.46 | 8.68 | 9.21 | 10.23 | -1.77 [-5.78, +0.36] |
| S30L-CI MAD, 28 complexes without metal | 28 | 6.14 | 6.20 | 6.20 | 6.70 | not tested separately |
| S30L-CI MAD, 2 complexes with metal (29, 30) | 2 | 70.91 | 43.42 | 51.40 | 59.67 | n = 2, no statement |

Secondary pairs, GMTKN55 WTMAD-2: C - A -14.50 [-17.42, -11.59]; D - A +7.44 [+1.82, +13.85]; B - C -1.10
[-2.17, +0.02] (not distinguishable); B - D -23.05 [-28.67, -18.11]. MOR41 and S30L-CI: all pairs among A-D not
distinguishable (intervals contain 0), see `results_q37.md`.

Comparison with October (other binaries, quoted not re-derived): gfnff 92.59 then, 92.52 now (n = 1505 both);
revgfnff 122.39 (default then), 103.90, 102.59, 100.37 (partner weighting, opt-in) then; b0 now 99.97, b1s 78.02, b2 76.92.
Arm D reproduces the October range, so the improvement comes from the later presets, not from a changed harness.
Arm A differs from the old cache `_run/energies.json` in 243 of 2462 structures (largest 0.21 Eh) while WTMAD-2
agrees to 0.07; the cause of those 243 was not investigated.

## GMTKN55 by subset (B - A of the MAD, 95 % interval excludes 0; full table with n and C, D in `results_q37.md`)
Verdict counts over 55 subsets: better 21, worse 7, not distinguishable 27 (about 3 intervals are expected to
exclude 0 by chance; no correction). Largest gains: DARC -107.7 [-110.6, -105.0] (n = 14), MB16-43 -98.3 (interval
contains 0), DC13 -55.3 (n = 13), CHB6 -48.9 (n = 6), W4-11 -20.9 (n = 140), BH76 -21.5 (n = 76), FH51 -20.4 (n = 51),
ISOL24 -30.0 (n = 24), WATER27 -14.6 (n = 27), RSE43 -10.7 (n = 43), PA26 -25.3 (n = 26). "Worse" subsets: G21EA +2.71 (n = 25),
C60ISO +2.42 (n = 9), ICONF +0.18 (n = 17), PNICO23 +0.01, BUT14DIOL +0.01, BHROT27 +0.02, ACONF +0.00 (the last
four are below 0.03 kcal/mol, formally excluded zero, practically no change). PArel +8.46 [-0.06, +19.60] (n = 20)
is not distinguishable but is the largest loss (WTMAD-2 contribution 3.74 to 5.15). Barrier subsets BH76 and BHPERI
improve (BHDIV10 and BHROT27 / WCPT18 / PX13 not distinguishable or unchanged). Official categories (WTMAD-2): small reactions
157.89 -> 144.67, large reactions 113.45 -> 79.14, barrier heights 100.50 -> 65.05, intermolecular NCI 29.26 ->
23.80, intramolecular NCI 29.57 -> 28.36 (A -> B).

## Reading
- WTMAD-2 of b2 is below gfnff, and the interval of the paired difference excludes 0 (n = 1505 reactions).
  The October ranking (revgfnff worse than gfnff) is reversed for b2 and b1s; b0 is worse than gfnff.
- b2 and b1s are not distinguishable on the total (B - C interval touches 0).
- The WTMAD-2 is dominated by subsets that no force field without spin and charge-transfer can describe
  (G21EA 16.8, PA26 5.4, SIE4x4 5.4, BH76 7.6 for gfnff); these are unchanged within the intervals except BH76.
- MOR41 and S30L-CI: lower point estimates for b2, but the intervals contain 0 (n = 41, n = 30); the S30L-CI
  difference comes from the two metal complexes (29: error 133 -> 75 kcal/mol); the 28 metal-free complexes show
  no difference (6.14 vs 6.20).

## Not covered / caveats
Single points on reference geometries only; no xtb or external method; one binary (possibly older than HEAD);
open-shell reactions in the totals use closed-shell GFN-FF energies as in October; metal flag is element based
(groups 1-2, d, f, Al, Ga, In, Tl, Sn, Pb, Bi) and fixed in the pre-registration; bootstrap resamples reactions
and ignores that reactions share structures; the subset verdicts are uncorrected. Preset b2 was not tuned on this
campaign, but its parameters (rev_well_strength_pi, ring4) were fitted on GMTKN55 reactions (see
`REV_GFNFF_RWP2_BOND_FORMING_2026-12-05.md`), so the GMTKN55 improvement is partly in-sample; MOR41 and S30L-CI are
the only sets outside the fit and show no distinguishable change. Human production testing pending.

## Late decisions
None. Criteria, arms and bootstrap as registered; the verdict label "worse" is applied literally also to differences
below 0.03 kcal/mol (noted above).
