# RWP-Q Q44 PREREG: react_frag_heavy_split_blend on the Cl-/water box, n = 30 paired seeds

Status: written Dec 19, 2026, before any run. AI-generated (Claude), not reviewed. Criteria below are not changed after the runs;
late decisions are named in the report.

Question: does `-gfnff.react_frag_heavy_split_blend true` (Q14, V3 of Q43) lower the DISCRETE plan jumps (K1c, Q43) of the Cl-/water
box by at least half, and at what side effects?

System/protocol: as Q21 / `q43_q21rerun.py`: cl_w30 (Cl- + 30 H2O, `test_cases/revgfnff_q7/structs/cl_w30.xyz`), charge -1, 2000 K NVT csvr 10 fs,
2 ps, dt 0.25 fs, harmonic spheric wall (r = max distance + 2 A, wall_temp 3000), react + frag_charge_ensemble + proton_assign,
`-md.rev_dt_cap 0`, 1 thread per run, `CURCUMA_REACT_EVENTLOG=1`, verbosity 3, dump frequency 1 (Q43 F4: trajectory identical to Q21 at
verbosity 1 for the 5 B0Xh seeds checked). Seeds 100-129 (n = 30 pairs).
Arm A: b2 preset + B0 bundle (react_contact_window_pair true, _skip F-H, react_corner_consistent true, react_undo_energy_consistent true;
rev_well_tail_match_skip_h is in b2). Arm B: arm A + `-gfnff.react_frag_heavy_split_blend true` (react_frag_heavy_split_s_max default 1.25).
Binary: copy of `release_m/curcuma`, md5 477e49a06c8d398cd3efd451e046e5a5 (= Q37 b2 copy), `curcuma_copy` here, not committed.
Note: Q43 found that with this binary B0 runs as B0Xh (skip_h by preset), so arm A reproduces Q21 B0Xh, not Q21 B0.

Metrics per run (analysis `q44_analyse.py`, from the verbosity-3 logs):
1. K1c: discrete sum of |dE_jump| (plan-change lines in which a variant set of total weight >= 0.1 enters or leaves in one call;
   `q43_discrete.py` rule), split by the `q43_discrete_kind.py` rule into heavy-atom merge/cut and H-only (three-partner swap); raw sum
   |dE_jump| of all plan lines.
2. Cl-O formations (master `begin` of Cl-O pairs, `q12_events.analyse`, as Q21).
3. Collapse/divergence (q5 rule: rc != 0, NaN, T > 10 T0, t_end < 2 ps); aborted runs count as collapse.
4. Number of react rebuilds (`REACT rebuild #` lines) and their sum |dE_jump|.

Success rules (fixed now):
- Effect: mean over 30 pairs of the discrete sum in B is at least 50 % below that of A, AND the paired bootstrap 95 % interval (percentile,
  numpy default_rng(1), 20000 resamples of the 30 pairs) of mean(B - A) excludes 0. Both must hold; otherwise the effect is not shown.
- Side effects: Cl-O formations: upper 95 % bound (same bootstrap) of mean(B - A) <= 1.0 per run; collapses in B <= collapses in A.
- Reported but not part of the rules: raw sum, heavy / H-only split, rebuild counts, number of runs with a discrete sum of 0.

Caveat registered now: the discrete class is defined by the entering/leaving weight, which the blend lowers by construction (a smoothed
merge no longer enters with weight >= 0.1); the raw sum is therefore reported next to it, and a drop of the discrete sum with an unchanged
raw sum is to be reported as reclassification, not as removal. Trajectories of A and B diverge after the first changed call; pairs share
only the seed.
Expectation from Q43 F5 (n = 3, selected seeds): heavy class -81 %, H-only class unchanged (the blend does not touch three-partner swaps),
so the discrete sum falls by less than 81 %; whether it reaches 50 % depends on the H-only share.
