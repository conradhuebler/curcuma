# RWP-Q Q47: revgfnff diagnostics as `-gfnff.dev_*` parameters, react re-measured after the large-systems merge (Dec 19, 2026)

🤖 AI-generated, ⚙️ machine-tested only, human review pending. Branch `feature/revgfnff-dev-params` (from revgfnff
33b66046). Operator decisions of Dec 19: (1) keep the inline EEQ distances of the large-systems branch (a react topology
rebuild reads the current geometry), (2) no environment variables for diagnostics any more.

## A. Environment variables replaced

Mechanism of the large-systems branch (`gfnff_dev_options.h/.cpp`, documented standard in [GFNFF_PME.md](GFNFF_PME.md)):
PARAM `dev_*` in `gfnff.h` (category Developer), name in `known_options`, `loadDevOptions()` fills a process-wide store,
code reads `devopt()` / `devflag()`. Name rule as there: drop `CURCUMA_` and a following `GFNFF_`, lower case. No
compatibility branch: the variables are no longer read. `loadDevOptions()` now also runs at the start of
`GFNFF::loadParameterOverrides()`, because `setupRevSettings()` (which prints `dev_revdump`) runs before the call in the
constructor. Former namespace-scope statics (read at program start) became function-local statics read on first use.

29 names, 26 new PARAMs (Bool/Int/Double with the former built-in default; 3 names already had a `dev_` PARAM from large-systems but still had `getenv` reads in revgfnff or shared code):

| former variable | parameter `-gfnff.` | read in | purpose | used by |
|---|---|---|---|---|
| `CURCUMA_REACT_EVENTLOG` | `dev_react_eventlog` | gfnff_method.cpp | REACT_EV event lines | cli_gfnff_31/32/33; Q7-Q44 campaign scripts |
| `CURCUMA_REACTSCAN` | `dev_reactscan` | gfnff_method.cpp | per-scan trace of stretched bonds (forces full-loop scan) | - |
| `CURCUMA_REACT_SCAN_CHECK` | `dev_react_scan_check` | gfnff_method.cpp | neighbour-list scan vs full loop, bitwise | - |
| `CURCUMA_REACT_FD` | `dev_react_fd` | gfnff_method.cpp | in-MD FD gate, N checks | cli_gfnff_25/30/31 |
| `CURCUMA_REACT_FD_H` | `dev_react_fd_h` | gfnff_method.cpp | FD step (A) | cli_gfnff_25/30/31 |
| `CURCUMA_REACT_FD_H2` | `dev_react_fd_h2` | gfnff_method.cpp | second FD step | - |
| `CURCUMA_REACT_FD_EVERY` | `dev_react_fd_every` | gfnff_method.cpp | calls between checks | cli_gfnff_25/30/31 |
| `CURCUMA_REACT_FD_FORM` | `dev_react_fd_form` | gfnff_method.cpp | only forming metal pairs | - |
| `CURCUMA_REACT_FD_UNDO` | `dev_react_fd_undo` | gfnff_method.cpp | check undo calls | cli_gfnff_25/30 |
| `CURCUMA_REACT_FD_ANY` | `dev_react_fd_any` | gfnff_method.cpp | check any transition | cli_gfnff_25/30/31 |
| `CURCUMA_REACT_FD_AFTER_BEGIN` | `dev_react_fd_after_begin` | gfnff_method.cpp | only k calls after a begin | cli_gfnff_25/30/31 |
| `CURCUMA_REACT_Q10` | `dev_react_q10` | gfnff_method.cpp | Q10UNDO decomposition | cli_gfnff_30 |
| `CURCUMA_REACT_R5_CHECK` | `dev_react_r5_check` | gfnff_method.cpp | R5 slot-set check | - |
| `CURCUMA_REACT_R5_DIFF` | `dev_react_r5_diff` | gfnff_method.cpp | R5 per-event term diff | - |
| `CURCUMA_REACT_R5_PROF` | `dev_react_r5_prof` | react_r5_profile.h | R5 timing profile | - |
| `CURCUMA_REVDUMP` | `dev_revdump` | gfnff_method.cpp | resolved rev settings | - |
| `CURCUMA_BONDDUMP` | `dev_bonddump` (existed) | gfnff_method.cpp (last getenv) | bond dump / BOND_OVERRIDE | scripts/revgfnff_bondgate_sweep.py, revgfnff_wellfit.py |
| `CURCUMA_SHAREDUMP` | `dev_sharedump` | ff_workspace_gfnff.cpp (2) | valence-share table, well depths | scripts/revgfnff_bondgate_sweep.py, revgfnff_wellfit.py |
| `CURCUMA_WELLDUMP` | `dev_welldump` | ff_workspace_gfnff.cpp | runtime well inputs | scripts/revgfnff_pistar_refit.py, revgfnff_x2_jointrefit.py |
| `CURCUMA_BLENDDUMP` | `dev_blenddump` | ff_workspace.cpp | corner blend weights | - |
| `CURCUMA_PAIR_DUMP` | `dev_pair_dump` | ff_workspace(_gfnff).cpp | EEQ pair dump (compile-time gated) | - |
| `CURCUMA_HBCOOP_DUMP` | `dev_hbcoop_dump` | ff_workspace_gfnff.cpp | HB cooperativity per triple | - |
| `CURCUMA_HBQ_DUMP` | `dev_hbq_dump` | ff_workspace_gfnff.cpp | charge-dependent HB factors | - |
| `CURCUMA_IONQ2_DUMP` | `dev_ionq2_dump` | ff_workspace_gfnff.cpp | ion Q2 counts | - |
| `CURCUMA_GFNFF_STEPPHASE` | `dev_stepphase` (existed) | ff_workspace_gfnff.cpp, gfnff_gpu_method_impl.h, d4param_generator.cpp | phase timings | - |
| `CURCUMA_GFNFF_LISTHASH` | `dev_listhash` (existed) | d4param_generator.cpp | D4 list CN hash | - |
| `CURCUMA_FRAGENS_TRACE` | `dev_fragens_trace` | gfnff_frag_charge.cpp | ensemble bookkeeping every N steps | - |
| `CURCUMA_REACT_GPU_SUMMARY` | `dev_react_gpu_summary` | gfnff_gpu_method_impl.h | GPU react summary at verbosity 0 | - |
| `CURCUMA_GFNFF_VIRIAL_DUMP` | `dev_virial_dump` | simplemd.cpp | virial tensor per read | - |

Not converted (not GFN-FF/revgfnff, listed only): `CURCUMA_ENERGY_TRACE` (`energycalculator.cpp`, all methods),
`CURCUMA_MD_STEPPHASE`, `CURCUMA_ADAPTIVE_DEBUG` (`simplemd.cpp`), `CURCUMA_C6DEBUG` (`d4param_generator.cpp`, D4 shared
with gfn2), `CurcumaThreads` (`global.h`), about 150 names of the SQM, GPU-SQM, RI/QM and Vulkan code (`xtb_native.cpp`,
`qm_ri.cpp`, `cuda/xtb_gpu_context.cu`, `rocm/xtb_hip_context.hip`, ...), and system variables (`HOME`, `ORCA_PATH`, ...).
Historical campaign scripts under `test_cases/revgfnff_q*/` and `_log/` still set the variables; they document runs with
their binaries and were not changed.

Checks: (i) 975 structures x {revgfnff b2, gfnff} `-sp` with `-dump_gradient`: 1950 of 1950 bitwise equal to the merge
binary (`merge_lgfnff/release_merge/curcuma`, md5 9bba1ef3..., built from d52c6bcd; HEAD 33b66046 differs only in
TODO.md), new binary md5 1d7dec33...; `q46_k1_bitwise.py`, `test_cases/revgfnff_q47/q47_k1.out`. (ii) For 18 options, a
150 fs react MD (water27-ohm-h2o6) with the variable on the merge binary against the option on the new binary: equal
return code and output line count for all 18 (bonddump, stepphase, listhash with variable plus option on the old binary,
because large-systems had already moved part of their reads). Many dumps print nothing on this system (sharedump,
blenddump, hbq/hbcoop/ionq2 dumps, reactscan, scan check, q10), so for those only "no effect when off" is shown.
`dev_virial_dump`, `dev_react_gpu_summary`, `dev_pair_dump` (needs `-DCURCUMA_PAIR_DUMP_ENABLED`) were not run.
(iii) One cl_w30 2 ps react trajectory: merge binary with `CURCUMA_REACT_EVENTLOG=1` and new binary with
`-gfnff.dev_react_eventlog true`: same trajectory md5, 743 event lines each.

## B. react re-measured: new default (inline distances) against the old read

Pre-registration `test_cases/revgfnff_q47/PREREG.md` (written before the runs). Scripts `q47_run.py` (part a), `q47_nve.py`
(part c), `q47_fd.py` (part f), `q47_analyse.py` (output `q47_analyse.out`, `q47_results.json`); runs untracked. Binary:
`release_dp/curcuma` md5 1d7dec33 (copy `curcuma_copy`, not committed). Arms: N = B0 bundle (b2 preset), O = N +
`-gfnff.eeq_matrix_rebuild_eps_bohr 1e-300`, NU = N without `react_undo_energy_consistent`. Units: jump sums and drifts in
kcal/mol (per run) and kcal/mol/ps; intervals are paired bootstrap 95 % (20000 resamples, default_rng(1)).

**Late finding, before the analysis of parts c/f: O is not the old path under B0.** N reproduces the pre-merge runs of
Q44 arm A (binary 477e49a0, same protocol) bitwise in 30 of 30 trajectories, and the NVE drifts of Q24 arm A seed by
seed. O differs from both; the pre-merge binary with eps 1e-300 gives O's trajectory (seed 100), so eps > 0 changes the
run by itself (it also turns the EEQ off-diagonal matrix cache on). With the Q9 switch on, the stale read never reached
the dynamics. Late arms added (decided after part a, before reading c and f): PN / PNU = pre-merge binary (Q44 copy,
md5 477e49a0, event log by the variable) with the flags of N / NU, part a (PNU; PN = Q44 arm A) and part c.

| part (a), cl_w30 2000 K NVT, n = 30 per arm | N | O | NU | PNU (old, switch off) |
|---|---|---|---|---|
| discrete sum \|dE_jump\| | 23.61 | 22.33 | 27.84 | 34.60 |
| raw sum | 42.33 | 36.94 | 48.97 | 47.58 |
| Cl-O formations per run | 0.93 | 0.87 | 1.07 | 1.03 |
| collapses | 0 | 0 | 0 | 1 (seed 103: react_frag_variant_limit 256 exceeded at 1.17 ps) |
| logged rebuild sum \|dE_jump\| | 86.76 | 40.82 | 94.70 | 57.21 |

Paired differences: Cl-O N - O +0.07 [-0.53, +0.67], NU - O +0.20 [-0.43, +0.80], NU - N +0.13 [-0.10, +0.37],
NU - PNU +0.03 [-0.53, +0.63]; discrete sum N - O +1.3 [-29.6, +38.2], NU - N +4.2 [-12.1, +20.4], NU - PNU -6.8
[-45.7, +32.8]. **R1 met** (upper bound 0.67 <= 1.0, collapses 0 <= 0), **R2 met** (0.80, 0 <= 0); against the true old
path PNU the same rules also hold for NU (0.63; collapses 0 vs 1). The logged rebuild dE_jump changed although the N
trajectories are bitwise the pre-merge ones: the pre-merge log printed 0.000000 at rebuilds where it now prints e.g.
-0.000392 Eh (seed 100, rebuild #1); the logged value of the old binary was itself computed with the stale distances.
Rebuild sums are therefore not comparable across the merge.

| part (c), NVE 1 ps, n = 10, median drift (\|median\|) | N | O | NU | PN | PNU |
|---|---|---|---|---|---|
| amide_w30 | -0.19 (0.38) | = N | -0.14 (0.31) | = N | -2.20 (2.20) |
| mamide_w25 | -0.77 (0.77) | = N | = N in 8/10 | = N | -2.50 (2.50) |

N = O = PN seed by seed (10/10 each system). \|drift\| NU - PNU: amide_w30 -2.25 [-3.34, -1.38], mamide_w25 -1.91
[-2.33, -1.50]; NU - N: amide_w30 -0.43 [-1.38, +0.07] (the N outlier seed 104, +4.69, is +0.06 in NU), mamide_w25 0.00.
No collapse in 100 NVE runs. Reading: without the switch the old read loses about 2 kcal/mol/ps (the Q8/Q9 loss); the
new read without the switch drifts like the switch did.

Part (f), undo-call FD error (Eh/A, `cli_gfnff_25` protocol, 6 calls per run): new path switch off, seed 42:
2.8e-8 3.6e-8 3.3e-8 2.4e-8 3.7e-8 4.0e-8, **R3 met (6 of 6 <= 1e-6)**; seeds 43/44 2.3e-8 to 4.8e-8 (12 of 12). Old
path switch off: 15 of 18 calls 1.9e-3 to 5.0e-3 (negative control met), the others 6.4e-6, 3.6e-8, 3.7e-8. With the
switch on, new and old path give the same 18 values as new path switch off, bit for bit.

## C. Test `cli_gfnff_25` and the switch

`cli_gfnff_25` now checks: switch false == absent (md5); undo-call FD gate with the switch OFF (default) and ON (< 1e-6
Eh/A, n >= 3); negative control: old read (`eeq_matrix_rebuild_eps_bohr 1e-300`), switch off, some call > 1e-4 Eh/A;
formation in flight (unchanged). Q9 document: section 8 "Cause".

**Proposal (not applied): mark `react_undo_energy_consistent` INACTIVE, then remove it.** It is already off by
default. Evidence: undo FD error identical bit for bit with and without it (18 of 18 calls); NVE without it not worse
(\|drift\| NU - N -0.43 [-1.38, +0.07] on amide_w30, 0.00 on mamide_w25 with 8 of 10 runs bitwise equal); NVT cl_w30
Cl-O NU - N +0.13 [-0.10, +0.37] per run, collapses 0 and 0, discrete jump sum +4.2 [-12.1, +20.4]. Open before
removal: NU and N trajectories still differ (cl_w30 30 of 30; NVE mamide_w25 2 of 10, amide_w30 10 of 10), so the switch still acts
somewhere (begin, swap or fading-well regenerations, Q9 section 7); where was not isolated. Campaigns that keep the
B0 bundle would then run without it (their trajectories change).

## Limits

- One system per part, n = 30 / 10 / 3 seeds; one machine (CPU build, flags of `release_m`); no GPU run.
- O (eps 1e-300) was registered as the old path; under B0 it is not (late finding above); the comparison against the
  true old path uses the pre-merge binary 477e49a0, which differs from the merge state in other commits too (Q45-Q46).
- Options not exercised: `dev_virial_dump`, `dev_react_gpu_summary`, `dev_pair_dump`; several dumps were checked only
  for "no output when off" (section A).

## Acceptance

- `ctest -R "gfnff|cli_gfnff|struct|unit"` (664 tests, build dir `release_dp`, CLI tests with `CURCUMA` set because the
  test helper finds only `release/`, `build/`, ... by name): 657 pass, 7 fail = the 7 known structure tests of the new
  library entries (AlCl3 gfn1/gfn2/uff/uff-d3/qmdff, plumbane uff/uff-d3), as with the merge binary. `cli_gfnff_25`,
  `_30` to `_33` (converted to `-gfnff.dev_*`) and `gfnff_param_fallbacks` pass.
- 975 x 2 single points bitwise to the merge binary (section A).
- `scripts/check_docs.py`: 2 errors, 3 warnings, as on revgfnff (root CLAUDE.md line length, ff_methods CLAUDE.md 133 by its count
  lines against 120; the edited lines there were changed in place, no line added).
