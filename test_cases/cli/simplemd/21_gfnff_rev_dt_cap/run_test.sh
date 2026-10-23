#!/bin/bash
# Test: revgfnff time-step cap - react only, temperature dependent (operator decision "option B")
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Oct 18, 2026)
#
# The cap applies only to -method revgfnff with -gfnff.topology_mode react. The reference
# temperature T_ref is the maximum of -temperature, -md.initial_temperature, every temp_schedule
# target and every temp_regions temperature. Cap = -md.rev_dt_cap (0.125 fs) for
# T_ref <= -md.rev_dt_cap_hot_threshold (1000 K), else -md.rev_dt_cap_hot (0.03125 fs).
# Measurement basis: test_cases/revgfnff_gradient_defects/dtcap/REPORT.md, docs/REV_GFNFF_STAGE1.md.
#
# Each case checks the EFFECTIVE step from the MD table: with -md.print_frequency 1 every step
# is printed, so the table has max_time/dt + 1 rows and dt_eff = (t_last - t_0) / (rows - 1).
# It also checks that the clamp WARNING appears exactly when the step was clamped.
#   case  mode      T / K            requested  expected   warning
#   a     constant  300              0.5        0.5        no
#   b     react     300              1.0        0.125      yes
#   c     react     1500             0.125      0.03125    yes
#   d     react     300 ramp->1500   0.125      0.03125    yes  (T_ref from the schedule)
#   e     react     300, cap 0       0.5        0.5        no
#   f     react     300              0.0625     0.0625     no
# Methane, 100 fs, CSVR, one thread: 200-3200 steps per case, a few seconds in total.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="simplemd - 21: revgfnff time-step cap (react only, by temperature)"
TEST_DIR="$SCRIPT_DIR"
MAXTIME_FS=100
CASES="a b c d e f"

run_one() {
    local sub="$1"; shift
    rm -rf "$sub"
    mkdir -p "$sub"
    cp input.xyz "$sub/input.xyz"
    # fresh directory per case: a stale topology cache changes the perceived topology (Known Issue #11)
    ( cd "$sub" && timeout 120 $CURCUMA -md input.xyz -method revgfnff -maxtime "$MAXTIME_FS" \
        -md.print_frequency 1 -md.thermostat csvr -md.rattle_12 false -md.no_restart -md.seed 42 \
        -threads 1 -verbosity 1 -no_bmt "$@" > stdout.log 2> stderr.log )
    return $?
}

run_test() {
    cd "$TEST_DIR"
    rm -rf $CASES
    cleanup_bmt_dirs
    local rc=0
    run_one a -gfnff.topology_mode constant -temperature 300  -md.time_step 0.5    || rc=$?
    run_one b -gfnff.topology_mode react    -temperature 300  -md.time_step 1.0    || rc=$?
    run_one c -gfnff.topology_mode react    -temperature 1500 -md.time_step 0.125  || rc=$?
    run_one d -gfnff.topology_mode react    -temperature 300  -md.time_step 0.125 \
              -md.temp_ramp true -md.temp_schedule "1500:steps:2000"               || rc=$?
    run_one e -gfnff.topology_mode react    -temperature 300  -md.time_step 0.5 -md.rev_dt_cap 0 || rc=$?
    run_one f -gfnff.topology_mode react    -temperature 300  -md.time_step 0.0625 || rc=$?
    return $rc
}

validate_results() {
    TESTS_RUN=$((TESTS_RUN + 1))
    if python3 -I - "$MAXTIME_FS" <<'PY'
import re, sys
maxtime = float(sys.argv[1])
row_re = re.compile(r'^\s*-?\d+\.\d+(\s+\S+){12,}')
#        case: (expected dt / fs, clamp warning expected)
expect = {"a": (0.5, False), "b": (0.125, True), "c": (0.03125, True),
          "d": (0.03125, True), "e": (0.5, False), "f": (0.0625, False)}
ok = True
for case, (dt_exp, warn_exp) in expect.items():
    txt = open(f"{case}/stdout.log", errors="replace").read()
    rows = [l.split() for l in txt.splitlines() if row_re.match(l)]
    if len(rows) < 3:
        print(f"FAIL {case}: only {len(rows)} MD table rows"); ok = False; continue
    t0, t1 = float(rows[0][0]) * 1000.0, float(rows[-1][0]) * 1000.0  # ps -> fs
    dt_eff = (t1 - t0) / (len(rows) - 1)
    rows_exp = int(round(maxtime / dt_exp)) + 1
    warned = "exceeds the react time-step cap" in txt
    good = abs(dt_eff - dt_exp) <= 1e-6 and len(rows) == rows_exp and warned == warn_exp
    print(f"{case}: rows {len(rows)} (expected {rows_exp})  dt_eff {dt_eff:.6f} fs (expected {dt_exp})  "
          f"clamp warning {warned} (expected {warn_exp})  {'ok' if good else 'FAIL'}")
    ok = ok and good
sys.exit(0 if ok else 1)
PY
    then
        TESTS_PASSED=$((TESTS_PASSED + 1))
        echo -e "${GREEN}✓ PASS${NC}: effective time step and clamp warning match the option-B cap in all six cases"
    else
        TESTS_FAILED=$((TESTS_FAILED + 1))
        echo -e "${RED}✗ FAIL${NC}: effective time step or clamp warning differs from the option-B cap"
    fi
}

main() {
    test_header "$TEST_NAME"
    cd "$TEST_DIR"
    if run_test; then
        validate_results
    else
        TESTS_RUN=$((TESTS_RUN + 1))
        TESTS_FAILED=$((TESTS_FAILED + 1))
        echo -e "${RED}✗ FAIL${NC}: a sub-run failed or timed out"
    fi
    print_test_summary
    [ "$TESTS_FAILED" -eq 0 ]
}

main "$@"
