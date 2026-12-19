# RWP-Q Q44: react_frag_heavy_split_blend on the Cl-/water box, n = 30 paired seeds (Dec 19, 2026)

Status: AI-generated (Claude), machine-run, not reviewed. Registration: `test_cases/revgfnff_q44/PREREG.md` (written before the runs, criteria unchanged).
Scripts and small results: `test_cases/revgfnff_q44/` (`q44_run.py`, `run_q44.sh`, `q44_analyse.py`, `q44_results.json`, `q44_analyse.out`, `q44_pairs.out`);
run directories `runs_A`, `runs_B` (verbosity-3 logs, about 55 MB each) and `curcuma_copy` are not committed.

## Setup
cl_w30 (Cl- + 30 H2O), 2000 K NVT csvr 10 fs, 2 ps, dt 0.25 fs, Q21 protocol (as `q43_q21rerun.py`), seeds 100-129 (n = 30 pairs), 1 thread per run, 8 at once.
Binary: copy of `release_m/curcuma`, md5 477e49a06c8d398cd3efd451e046e5a5. Arm A: b2 + B0 bundle (skip_h from the preset). Arm B: A + `-gfnff.react_frag_heavy_split_blend true`.
All 60 runs ended with rc 0 and 2 ps. Arm A reproduces the Q21 B0Xh raw plan sum (1269.9 kcal/mol, n = 30 runs).

## Result (n = 30 pairs; sums over 30 runs; kcal/mol)
| metric | A mean | B mean | B - A, paired bootstrap 95 % interval | reduction | sum A / sum B |
|---|---|---|---|---|---|
| discrete sum (K1c) | 23.61 | 8.90 | -14.71 [-40.80, +0.00] | 62.3 % | 708.3 / 267.1 |
| of it heavy-atom merge/cut | 18.12 | 3.38 | -14.74 [-40.87, +0.00] | 81.3 % | 543.7 / 101.5 |
| of it H-only (three-partner swap) | 5.49 | 5.52 | +0.03 [-0.33, +0.43] | -0.6 % | 164.6 / 165.6 |
| raw sum of plan lines | 42.33 | 28.61 | -13.72 [-38.38, +0.00] | 32.4 % | 1269.9 / 858.3 |
| sum of react-rebuild dE_jump | 46.01 | 31.21 | -14.79 [-40.95, +0.00] | 32.2 % | 1380.2 / 936.4 |
| react rebuilds per run | 453.2 | 453.2 | 0.0 [-6.7, +6.9] | 0 % | 13597 / 13597 |
| Cl-O formations per run | 0.93 | 0.90 | -0.03 [-0.10, +0.00] | | 28 / 27 |

Collapses: A 0 of 30, B 0 of 30.

## Verdict against the registered rules
- Effect (reduction >= 50 % AND the bootstrap interval of mean(B - A) excludes 0): the point estimate is 62.3 % (>= 50 %), but the interval upper bound is +0.00, so
  0 is not excluded. **The rule is not met; the effect is not shown at n = 30.**
- Side effects: Cl-O upper bound +0.00 per run (<= 1.0: met), collapses 0 against 0 (met). No side effect seen in these two metrics.

## Why the interval touches 0 (read before using the 62 %)
- Only 3 of 30 pairs differ at all: seeds 102, 106, 119 (the same seeds as Q43 F5). In the other 27 pairs A and B are identical in every metric
  (discrete, raw, rebuilds, Cl-O): the switch changes nothing unless a heavy-atom merge/cut event occurs inside its window. The paired difference is therefore
  27 zeros and 3 negative values (exact two-sided sign test on 3 non-zero pairs: p = 0.25), and the bootstrap mean difference is <= 0 in 100 % of the
  resamples up to its 97.5th percentile 0.0 (the ties at 0 make the percentile bound exactly 0, not a value that approaches it).
- The whole effect rests on 3 runs and 3 to 4 heavy-atom events. The heavy-atom class falls from 543.7 to 101.5 kcal/mol, identical to Q43 F5 (n = 3 runs, same seeds): this is
  the same three runs again, not an independent confirmation. Seed 106 alone carries 362.1 of the 441.5 kcal/mol reduction of the heavy class sum (82 %).
- Per run (kcal/mol, discrete A -> B): s102 182.3 -> 132.4 (heavy 72.0 -> 25.5, H-only 110.3 -> 107.0), s106 367.9 -> 5.8, s119 110.3 -> 81.2 (heavy 103.7 -> 70.2).
- The discrete class is defined by the entering/leaving weight (>= 0.1), which the blend lowers by construction (registered caveat). The raw sum is
  the check: it falls by 411.6 kcal/mol (32.4 %) against 441.2 for the discrete sum, so the reduction is real in the raw sum too, not only a reclassification.
- The H-only class (three-partner swap) is untouched (164.6 against 165.6 kcal/mol, n = 30 runs), as expected; it is 62 % of the remaining discrete sum in B.
  The discrete sum cannot go much below ~165 kcal/mol (-77 % of A) with this switch alone; the further 50 % target is reachable only through the heavy class, which is
  rare (events in 3 of 30 runs).
- Cl-O: seed 106 has 2 formations in A and 1 in B; with trajectories diverging after the first changed call this is not a systematic effect (n = 1 run).

## Late decisions
- Arm A uses the B0 flags without an explicit `rev_well_tail_match_skip_h` (it is in b2); not an extra deviation from the registration but different from the Q21 B0 logs (see Q43).
- The bootstrap interval is reported as computed by the registered recipe; no alternative interval was substituted after seeing the 27 ties.

## Not tested
Other systems (water-only, protic solutes, other halides), temperatures, longer runs; the H-only class (V4 of Q43 is not built); gradients of the blended surface
under this protocol (the FD gate for the switch belongs to Q14); GPU; human production testing pending.
