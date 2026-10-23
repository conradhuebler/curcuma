#!/bin/bash
# Test: revgfnff react, free-valence gate of the 1,3 formation (-gfnff.rev_bo13_valence, task 5j-b, default on since Oct 23, 2026)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Oct 23, 2026)
#
# A topological 1,3 pair (common settled neighbour) becomes a formation candidate at bond order
# rev_bo13_form 0.1 = 1.611x the covalent sum. The 1,3 pairs of a 5-ring rest at 1.42-1.57x, so
# caffeine rattles from t = 0 (about 2 rebuilds per step). With rev_bo13_valence a 1,3 pair forms only
# if a partner has free valence >= 0.5 (nominal valence minus the Hueckel orders of its settled bonds).
# Measurement basis: test_cases/revgfnff_caffeine_react/REPORT.md, REPORT_valenz.md, docs/REV_GFNFF_STAGE3A.md.
#   case  system        T / K  time   switch            expected
#   a     caffeine.opt  300    200 fs valence on        rebuilds per step <= 0.1
#   b     caffeine.opt  300    50 fs  off (control)     rebuilds per step  > 0.5 (the test can fail)
# Every case sets the switch explicitly, so the test does not depend on the default.
#   c     trimethylene  1000   1 ps   valence on        C1-C3 formed, run ends with 9 bonds (ring closed)
# NVE for a/b, CSVR for c, dt 0.125 fs, one thread; about 5 s in total.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="simplemd - 22: revgfnff react 1,3 free-valence gate (rev_bo13_valence)"
TEST_DIR="$SCRIPT_DIR"
CASES="a b c"

run_one() {
    local sub="$1" xyz="$2"; shift 2
    rm -rf "$sub"
    mkdir -p "$sub"
    cp "$xyz" "$sub/input.xyz"
    # fresh directory per case: a stale topology cache changes the perceived topology (Known Issue #11)
    ( cd "$sub" && timeout 120 $CURCUMA -md input.xyz -method revgfnff -gfnff.topology_mode react \
        -md.time_step 0.125 -md.rattle_12 false -md.no_restart -md.seed 42 -threads 1 -verbosity 1 \
        -md.print_frequency 100 -no_bmt -gfnff.cache_topology false "$@" > stdout.log 2> stderr.log )
    return $?
}

run_test() {
    cd "$TEST_DIR"
    rm -rf $CASES
    cleanup_bmt_dirs
    local rc=0
    run_one a caffeine.xyz -temperature 300 -maxtime 200 -md.thermostat none -gfnff.rev_bo13_valence true || rc=$?
    run_one b caffeine.xyz -temperature 300 -maxtime 50 -md.thermostat none -gfnff.rev_bo13_valence false || rc=$?
    run_one c trimethylene.xyz -temperature 1000 -maxtime 1000 -md.thermostat csvr -md.coupling 10 \
              -gfnff.rev_bo13_valence true || rc=$?
    return $rc
}

validate_results() {
    TESTS_RUN=$((TESTS_RUN + 1))
    if python3 -I - <<'PY'
import re, sys
ansi = re.compile(r"\x1b\[[0-9;]*m")
def log(case): return ansi.sub("", open(f"{case}/stdout.log", errors="replace").read())
def rebuilds(txt): return len(re.findall(r"REACT rebuild #\d+", txt))
ok = True
# a/b: steps = maxtime / dt
for case, fs, cmp_ok, label in (("a", 200, lambda x: x <= 0.1, "<= 0.1"), ("b", 50, lambda x: x > 0.5, "> 0.5")):
    txt = log(case); steps = fs / 0.125; per = rebuilds(txt) / steps
    good = cmp_ok(per)
    print(f"{case}: {rebuilds(txt)} rebuilds in {int(steps)} steps = {per:.4f} per step (expected {label})  {'ok' if good else 'FAIL'}")
    ok = ok and good
txt = log("c")
formed = re.findall(r"REACT bond formed: C1-C3 \(t = ([\d.]+) fs\)", txt)
nb = re.findall(r"REACT rebuild #\d+: (\d+) bonds", txt)
good = bool(formed) and bool(nb) and nb[-1] == "9"
print(f"c: C1-C3 formed at {formed[:3]} fs, bond count after the last rebuild {nb[-1] if nb else 'none'} (expected 9)  {'ok' if good else 'FAIL'}")
ok = ok and good
sys.exit(0 if ok else 1)
PY
    then
        TESTS_PASSED=$((TESTS_PASSED + 1))
        echo -e "${GREEN}✓ PASS${NC}: valence gate stops the caffeine 1,3 rattling and keeps the trimethylene ring closure"
    else
        TESTS_FAILED=$((TESTS_FAILED + 1))
        echo -e "${RED}✗ FAIL${NC}: rebuild rate or trimethylene ring closure differs from the expectation"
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
