# RWP-Q Q47 PREREG: react after the large-systems merge, inline EEQ distances (new default) against the old stale read

Status: written Dec 19, 2026, before any run. AI-generated (Claude), not reviewed. The criteria below are not changed after
the runs; late decisions are named in the report.

Question: after the merge of feature/gfnff-large-systems (d52c6bcd) the Phase-2 EEQ solve of a react topology rebuild
reads the CURRENT geometry (inline distances) instead of the distance buffer of the previous step. Operator decision
(Dec 19): keep the new behaviour. Is it, for react MD, not worse than the old path, and is the Q9 switch
`react_undo_energy_consistent` still needed?

Binary: build of branch feature/revgfnff-dev-params (`release_dp/curcuma`, CPU, flags of `release_m`), md5 in the report.
Precondition (checked before the MD): bitwise equal to the merge-state binary (HEAD 33b66046) on 975 structures x
{revgfnff b2, gfnff} single points, and the react event log by `-gfnff.dev_react_eventlog true` gives the same trajectory
as `CURCUMA_REACT_EVENTLOG=1` with the HEAD binary (one cl_w30 run, md5 of the trajectory).
Old path: `-gfnff.eeq_matrix_rebuild_eps_bohr 1e-300` (disables inline distances; merge report K-section: reproduces the
pre-merge trajectory md5 and FD defects, n = 1).

B0 bundle (= Q44 arm A): react_contact_window_pair true, react_contact_window_pair_skip F-H, react_corner_consistent true,
react_undo_energy_consistent true; b2 preset (default).

Arms:
- N  = B0, new default (inline distances)
- O  = B0 + `-gfnff.eeq_matrix_rebuild_eps_bohr 1e-300` (old path)
- NU = B0 without react_undo_energy_consistent (switch false = PARAM default), new default

Parts:
- (a) cl_w30 (Cl- + 30 H2O), Q44/Q21 protocol unchanged (`q47_run.py` = `revgfnff_q44/q44_run.py` with the event log as
  `-gfnff.dev_react_eventlog true`): 2000 K NVT csvr 10 fs, 2 ps, dt 0.25 fs, spheric harmonic wall, verbosity 3,
  1 thread, seeds 100-129 (n = 30 paired seeds), arms N, O, NU.
- (c) NVE drift, Q13 NVE protocol (via `revgfnff_q13/q13_md.py` job, 20 fs csvr 800 K then 1 ps NVE) on amide_w30 and
  mamide_w25, seeds 100-109 (n = 10 per system), arms N, O, NU.
- (f) FD error of the undo calls, protocol of ctest `cli_gfnff_25` (water27-ohm-h2o6, q -1, react + ensemble + proton
  assignment, 800 K csvr, dt 0.25 fs, seed 42, 500 fs, up to 6 checked undo calls, h = 1e-4 A, `-gfnff.dev_react_fd 6
  -gfnff.dev_react_fd_undo true -gfnff.dev_react_fd_every 1 -gfnff.dev_react_fd_h 1e-4`), four arms: new / old path x
  switch on / off. Seeds 43 and 44 are run in addition and reported, not part of the rule.

Metrics:
1. (a) discrete and raw sum |dE_jump| of the plan lines (`q43_discrete.py` rule as in `q44_analyse.py`), rebuild count and
   rebuild sum |dE_jump|, Cl-O formations (master `begin` of Cl-O pairs, `q12_events.analyse`), collapses (q44 rule:
   rc != 0, NaN, T > 20000 K, t_end < 1.99 ps).
2. (c) drift (slope of Etot, kcal/mol/ps, `q13_md.analyse`), collapses (q13 rule).
3. (f) max |g - g_fd| per checked undo call (Eh/A).

Rules (fixed now):
- R1 (new not worse than old, Cl-O): paired bootstrap (percentile, numpy default_rng(1), 20000 resamples of the 30 pairs)
  upper 95 % bound of mean(N - O) Cl-O formations <= 1.0 per run (rule of Q44); collapses N <= collapses O.
- R2 (same for NU against O): upper bound of mean(NU - O) <= 1.0; collapses NU <= collapses O.
- R3 (undo defect gone): new path, switch off, seed 42: max |g - g_fd| <= 1e-6 Eh/A in >= 5 of the 6 checked undo calls.
  Negative control: old path, switch off, seed 42: at least one call > 1e-4 Eh/A (the Q9 defect).
- If R1, R2 or R3 fails: report, no change of defaults.
- Reported without a rule: jump sums, rebuild counts, NVE drifts and their paired differences (bootstrap as above,
  n = 10), NU against N on all metrics.

Proposal derived from the rules (not applied by this work): if R2 and R3 hold and NU does not differ from N in the NVE
drifts beyond the Q24 scatter, propose to mark react_undo_energy_consistent INACTIVE (or remove it).

Caveats registered now: N, O and NU share only the seed; trajectories diverge after the first call where the arms
differ. eps 1e-300 also switches the EEQ off-diagonal matrix cache on (a hit needs max |dr| < 1e-300 Bohr, i.e. an
unchanged geometry inside one call), so O is "the old path" as defined by the merge report, not a minimal toggle of the
distance source alone. n = 10 NVE pairs could not resolve 0.3 kcal/mol/ps in Q24.
