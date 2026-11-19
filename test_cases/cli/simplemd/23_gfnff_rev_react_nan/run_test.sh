#!/bin/bash
# Test: revgfnff react MD must not adopt a topology outside the domain of the GFN-FF parameter formulas (react-MD NaN)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 19, 2026), docs/REV_GFNFF_REACT_NAN_2026-11-19.md
#
# Campaign md_combined (Nov 2026), arm M6 (all opt-in switches + rev_over_partner_weight), NH3...H2O, 2000 K, dt 0.25 fs:
# at 12064.8 fs the react scan forms O1-H7 while H3 and H5 are already bonded to both O1 and N4. In that bond graph the
# Phase-1 topology charge of N4 is -3.14, below -1/qrepscal = -2.87, so the non-bonded repulsion exponent
# sqrt((1 + q qrepscal) ...) is NaN and the whole step is NaN ("simulation unstable").
# state.json is the MD state (positions, velocities, seed) the campaign trajectory had at 12062.5 fs, written by
# -md.write_restart_frequency with the release binary; MaxTime raised to 12300 fs. The atom list (input.xyz) is frame 9 of
# test_cases/revgfnff/ref/S/nh3_h2o_NO/points.xyz, the campaign input (the restart replaces the coordinates).
# From the restart the same event is reached after 9 steps; before the fix the run ends there with NaN.
# state.json is an MD restart state (velocities, seed, topology state), not a test structure: it stays here and not in
# test_cases/structures (operator decision, Nov 19, 2026); the atom list itself comes from test_cases/revgfnff/ref/S.
# Expected now: the run reaches 12300 fs, no NaN, the topology is refused at least once ("not representable").
# About 1 s, one thread.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="simplemd - 23: revgfnff react refuses a non-representable topology (NaN guard)"
TEST_DIR="$SCRIPT_DIR"

run_test() {
    cd "$TEST_DIR"
    rm -rf a
    cleanup_bmt_dirs
    mkdir -p a
    cp "$TEST_DIR/state.json" a/state.json
    python3 -I - "$PROJECT_ROOT/test_cases/revgfnff/ref/S/nh3_h2o_NO/points.xyz" a/input.xyz <<'PY'
import sys
lines = open(sys.argv[1]).read().splitlines()
frames, i = [], 0
while i < len(lines):
    if not lines[i].strip():
        i += 1
        continue
    n = int(lines[i].split()[0]); frames.append(lines[i:i + n + 2]); i += n + 2
f = frames[9]
open(sys.argv[2], "w").write("\n".join([f[0], "nh3_h2o_T2000"] + f[2:]) + "\n")
PY
    ( cd a && timeout 120 $CURCUMA -md input.xyz -method revgfnff -gfnff.topology_mode react -md.rev_dt_cap 0 \
        -temperature 2000 -maxtime 12300 -md.restart_file state.json -md.time_step 0.25 -md.thermostat csvr \
        -md.coupling 10 -md.rattle_12 false -md.no_restart -md.seed 42 -threads 1 -verbosity 1 -md.print_frequency 1 \
        -no_bmt -gfnff.cache_topology false -md.dump_frequency 40 -md.write_restart_frequency 100000000 \
        -md.wall_type spheric -md.wall_potential harmonic -md.wall_radius 4.396 -md.wall_temp 3000.0 \
        -gfnff.rev_well_form strength -gfnff.rev_well_strength_ionic 8 -gfnff.rev_well_mixed_hb_min_ring 7 \
        -gfnff.rev_share_halogen_donor true -gfnff.rev_over_exclude_halogen_pairs true -gfnff.rev_share_h_first true \
        -gfnff.rev_share_halonium_rule true -gfnff.rev_x_bridge_share true -gfnff.rev_over_partner_weight true \
        > stdout.log 2> stderr.log )
    return $?
}

validate_results() {
    TESTS_RUN=$((TESTS_RUN + 1))
    if python3 -I - <<'PY'
import re, sys
txt = re.sub(r"\x1b\[[0-9;]*m", "", open("a/stdout.log", errors="replace").read())
rows = re.findall(r"^\s*(\d+\.\d+)\s+(\S+)\s+\S+\s+(\S+)", txt, re.M)
last = float(rows[-1][0]) if rows else 0.0
nan = ("contains NaN" in txt) or ("Simulation got unstable" in txt) or any("nan" in r[1].lower() or "nan" in r[2].lower() for r in rows)
refused = len(re.findall(r"not representable", txt))
ok = (not nan) and last >= 12.2995 and refused >= 1
print(f"last row {last:.4f} ps (expected 12.3000), NaN {nan}, refused topologies {refused} (expected >= 1)  {'ok' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
PY
    then
        TESTS_PASSED=$((TESTS_PASSED + 1))
        echo -e "${GREEN}✓ PASS${NC}: non-representable react topology refused, no NaN"
    else
        TESTS_FAILED=$((TESTS_FAILED + 1))
        echo -e "${RED}✗ FAIL${NC}: NaN step or no refused topology"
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
        echo -e "${RED}✗ FAIL${NC}: the MD run failed or timed out"
    fi
    print_test_summary
    [ "$TESTS_FAILED" -eq 0 ]
}

main "$@"
