# RWP-Q Q32: why `cli_simplemd_18` fails on its plain-gfnff arm (Dec 14, 2026)

AI-generated, machine-tested only. Investigation, no source or test change. Runs and scripts:
`test_cases/revgfnff_q32/` (`run_gfnff_arm.sh`, `run_rev_arm.sh`, `run_rev_arm_default.sh`, `noise.sh`, `slope.py`,
`tabcmp.py`, table of all fits `slopes_all.tsv`; `runs_*` not for commit).

## Answer

The gfnff arm does not drift more than before. Its MD stops after 0.5 of the 2.5 ps: the geometry sanity abort
(`-md.geometry_abort_factor`, default 10, `simplemd.cpp` "MD aborted: the structure spans ...") fires because the
12 H2 of the bath fly apart in vacuum (no wall) and the span passes 10 x 11.0 A = 110 A. The run exits with rc 0 and
the test does not look for the message. The slope is then fitted over 11 rows (0.05 ps buckets) of an Etot printed
to 6 decimals (1e-6 Eh): the fit error is 3.0-3.7e-6 Eh/ps, above the limit of 2e-6. The full window gives
1.95e-7 (old binary) and 2.26e-7 Eh/ps (HEAD).

The guard reached revgfnff with the merge `beb0a378` (Nov 10, 2026, "Merge feature/bulk ... into revgfnff"); it was
written on the confsearch line (`f8d2e7cf`, Aug 6, 2026) and came along because feature/bulk was based on it
(`5492edee`). It applies to every SimpleMD run, not only ConfSearch.

The rev arm is truncated in the same way: the 286 rebuilds and slope 6.85e-4 Eh/ps quoted since Dec 1 for the b0 arm
are 0.5 ps numbers; the full 2.5 ps give 1400 rebuilds and 1.39e-4 Eh/ps, the Oct 31 values
(`docs/MD_SEED_AFTER_DEVEL_MERGE.md`). The B1s/B2 numbers (1227 rebuilds, 2.67-2.86e-3 Eh/ps) are also truncated;
the full window with the default preset gives 6062 rebuilds and 2.83e-3 Eh/ps, so the B2 arm still exceeds 9e-4.

## Bisection (2 builds; Release, GCC, no `-march`, `CURCUMA_FP_CONTRACT_OFF=OFF`, as `release_m`)

First-parent history of revgfnff: the doc trail places the last pass at `014bffd8` (Oct 31, slope 1.95e-7) and the
first recorded failure before `f11cc133` (Nov 10). Between them the first-parent line has only `4f615941`,
`cfa70cb9`, `b111293d`, `f45b8f11`, `beb0a378`. `geometry_abort_factor` occurs 0 times in `simplemd.cpp` at
`f45b8f11` and 5 times at `beb0a378`.

| binary | md5 | gfnff arm, seed 42 | rows / last t | abort message |
|---|---|---|---|---|
| `f45b8f11` | b3cc1413 | +1.9547e-07 +- 4.4e-07 | 3201 / 2.5 ps | no |
| `beb0a378` | 650c2ed8 | +6.3637e-06 +- 3.7e-06 | 704 / 0.50 ps | yes |
| `beb0a378` + `-md.geometry_abort_factor 0` | 650c2ed8 | +1.9547e-07 | 3201 / 2.5 ps | no |
| HEAD `48919c52` (clean worktree) | dcc11ebb | +5.6364e-06 +- 3.6e-06 | 704 / 0.50 ps | yes |
| HEAD + `-md.geometry_abort_factor 0` | dcc11ebb | +2.2624e-07 +- 4.3e-07 | 3201 / 2.5 ps | no |

- `beb0a378` with the guard off prints a table (Time, Epot, Ekin, Etot, T; 3201 rows) identical to `f45b8f11`: the
  merge changed nothing else on this run.
- HEAD differs from `beb0a378` from row 1 on in the last printed digit (Ekin 0.739965 vs 0.739966); this later change moves
  the truncated slope 6.36e-6 -> 5.64e-6 and the full one 1.95e-7 -> 2.26e-7. Not bisected: it fails or passes the
  same way in both windows.
- The `release_m` binary (md5 af2ddea1, copied while no build ran) gives the same table as the clean HEAD build.
- The values 6.364e-6 (Nov 15-24 docs) and 5.6364e-6 (Dec 11-18 docs) are these two binaries; neither is a typo.

## Noise (gfnff arm, `test_cases/revgfnff_q32/runs_noise/`)

Determinism: three repeats of seed 42 give the same table md5 for each of the four binaries (12/12).

| binary | window | seed 1 | seed 2 | seed 3 | seed 42 | fails 2e-6 |
|---|---|---|---|---|---|---|
| `f45b8f11` | full (guard not reached) | -1.50e-07 | +1.29e-07 | +1.52e-06 | +1.95e-07 | 0/4 |
| `beb0a378` | guard default (0.5 ps) | +1.24e-05 | -2.80e-07 | +7.69e-06 | +6.36e-06 | 3/4 |
| `beb0a378` | guard off | -1.50e-07 | +1.29e-07 | +1.52e-06 | +1.95e-07 | 0/4 |
| HEAD | guard default (0.5 ps) | +1.18e-05 | -1.40e-06 | +7.14e-06 | +5.64e-06 | 3/4 |
| HEAD | guard off | -8.33e-08 | +2.17e-08 | +1.53e-06 | +2.26e-07 | 0/4 |

- Truncated window: SE 3.0-3.7e-6 Eh/ps for n = 11-13 rows; the statistic cannot resolve 2e-6 there.
- Full window: SE 3.3-4.5e-7 Eh/ps; Etot moves by 1e-5 Eh over 2.5 ps, i.e. 10 print digits of 1e-6 Eh: the gfnff
  slope sits at the print resolution, not at an integrator limit.
- Seed 3 gives 1.52e-6 in the full window (n = 1 seed of 4): margin 1.3x to the limit. The calibration (Oct 17,
  n = 24, temperature replicates, max 4.56e-7) predates the seed reaching the velocities (Oct 31); with seeds the
  spread is larger. Four seeds are not enough to re-derive the limit.

## Threshold and build configuration

- `GFNFF_SLOPE_MAX=2.0e-6` was set in `425367be` (Oct 23, 2026, recalibration of Oct 17): ~4 x 4.56e-7 from 24 runs of
  2.5 ps at 6000-8000 K, binary `curcuma_branches/curcuma/release` (default build). The rule assumes the 2.5 ps window;
  it was never checked against a shortened run.
- FMA: in this build configuration (no `-march`, generic x86-64) GCC has no FMA instruction to contract to. The HEAD
  builds with `CURCUMA_FP_CONTRACT_OFF=OFF` and `=ON` produce the same binary (md5 dcc11ebb both), so the gfnff
  arm cannot depend on contraction here. `docs/FP_CONTRACTION.md` measured with `-march=native`, where it does.
- CPU paths: `USE_AVX2`/`USE_AVX512`/`USE_MARCH_NATIVE` are OFF in `release_m`; no ISA-specific code is compiled in.
  Runtime-dispatched libm variants (glibc ifunc) were not tested; only one CPU (AVX-512 capable) was available.
- Thread count: the test pins `-threads 1`; Q12 B7 found the same numbers for OMP_NUM_THREADS 1/unset/6.

## Proposed fix (not applied)

1. In `run_one()` of `test_cases/cli/simplemd/18_gfnff_rev_nve_vs_gfnff/run_test.sh` add
   `-md.geometry_abort_factor 0`. This restores the protocol the limits were calibrated on; measured result with
   HEAD: gfnff 2.26e-7 (passes), rev b0 1.39e-4 with 1400 rebuilds (passes), i.e. the documented Oct 31 state.
2. In `validate_results()` fail when the last table time is below ~0.98 x 2.5 ps or when "MD aborted" appears in
   any arm, so a truncated run cannot pose as a short calibrated one again.
3. Separate, operator decision: the guard is a ConfSearch robustness measure (PARAM category "ConfSearch") but is on
   by default in every `-md`. A gas-phase or evaporating system in vacuum trips it silently with rc 0. Options: default
   0 outside ConfSearch, or a non-zero exit/stop reason. Other MD tests without a wall may be truncated too (not
   checked).
4. Not a threshold problem: no change of `GFNFF_SLOPE_MAX` is needed for the full window (4/4 seeds pass, closest
   1.52e-6). A wider seed study would be needed before any re-derivation.

## Fix applied 2026-12-14

Proposals 1 and 2 applied (operator decision), proposal 3 is an open question in `TODO.md` section 6. `run_one()` passes
`-md.geometry_abort_factor "$GEOM_ABORT_FACTOR"` (default 0) to all three arms; a new check fails when an arm prints
"MD aborted" or its table ends before 0.95 x 2.5 ps (0.95, not 0.98: both revgfnff arms run to t = 2500 fs, see the REACT
events, but print no final row, so their table ends at 2.451 ps). Thresholds unchanged. Binary `release_m` md5 431ed077:

| run | gfnff_dt | rev_dt (b0) | rev_info (default preset, INFO) | result |
|---|---|---|---|---|
| guard off (test default) | 2.2624e-07, 3201 rows / 2.500 ps | 1.3916e-04, 1400 rebuilds / 2.451 ps | 2.2426e-02, 5769 rebuilds / 2.451 ps | pass, rc 0 |
| `GEOM_ABORT_FACTOR=10` | 5.6364e-06, 704 rows / 0.501 ps | 6.8508e-04, 286 / 0.501 ps | 1.7863e-02, 1168 / 0.501 ps | fail (truncation check, all arms; gfnff slope), rc 1 |

The gated rev arm is pinned to `rev_preset b0` and passes; the default-preset (B2) value 2.83e-3 above concerns only an
ungated configuration. Survey of the other MD ctests (37 tests: all `cli_simplemd_*`, `cli_sqm_12/17`, `cli_routing_03`,
`cli_gfnff_10/18`, `cli_deltaml_02`; 113 curcuma calls logged through a wrapper; `cli_gfnff_10` skipped, no GPU): no
"MD aborted" message in any call except the three arms of the unpatched `cli_simplemd_18`.

## Consequences for earlier records

Numbers of the b0 arm "286 rebuilds, 6.85e-4 Eh/ps" (Q9 A5, Q10 A5, Q12 A8/B7, TODO 3) and of B1s/B2 on this bath
"1227 rebuilds, 2.86e-3" (TODO 3) refer to the first 0.5 ps. The B1s finding stays in direction (full window B2:
2.83e-3 > 9e-4, n = 1); the dt 0.0078 value 1.87e-4 was not re-measured.
