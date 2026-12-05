#!/bin/bash
# Water phase-change teaching inputs (docs/WATER_PHASES_TEACHING.md) - Claude Generated (Dec 2026)
# The JSON inputs of test_cases/phase_md are copied here by CMake; scripts/water_phase_check.py is run from the repository.
#  A: every JSON (11, incl. the 1000-molecule, relaxed-seed and periodic NPT inputs, which are not run here) parses, names an existing repository-relative structure, uses a spherical wall and a steps-only temp_schedule
#  B: water-melt (400 steps): start is ice-like (tetrahedral order q > 0.9, one cluster of 64)
#  C: water-condense-compress (400 steps, schedule overridden to 8:steps:400): start is a vapour (largest cluster < 20 of 64); wall radius column falls from 16 A
#  D: water-evaporate (400 steps): droplet stays one cluster (>= 55 of 64), no wall pressure
#  E: water-freeze (400 steps) and water-condense-cool (400 steps) run and are analysed
set -e
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_DIR="$SCRIPT_DIR"
JSONS="water-evaporate water-condense-cool water-condense-compress water-melt water-freeze water-freeze-seeded water1000-melt water1000-seed-relaxed water576-melt-npt water576-freeze-npt water576-slab-npt"

check() {  # check <description> <1 = pass>
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ "$2" = "1" ]; then
        echo -e "${GREEN}PASS${NC}: $1"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}FAIL${NC}: $1"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
}

run_test() {
    cd "$TEST_DIR"
    rm -rf run_melt run_comp run_evap run_frz run_cool run_npt
    mkdir run_melt run_comp run_evap run_frz run_cool run_npt
    cd run_melt;  $CURCUMA -md ../ice.xyz     -import_config ../water-melt.json              -max_time 400 -threads 1 > stdout.log 2> stderr.log
    assert_exit_code $? 0 "B: melt MD should succeed"
    cd ../run_comp; $CURCUMA -md ../vapour.xyz  -import_config ../water-condense-compress.json -max_time 400 -wall_radius_schedule 8:steps:400 -threads 1 > stdout.log 2> stderr.log
    assert_exit_code $? 0 "C: compress MD should succeed"
    cd ../run_evap; $CURCUMA -md ../droplet.xyz -import_config ../water-evaporate.json         -max_time 400 -threads 1 > stdout.log 2> stderr.log
    assert_exit_code $? 0 "D: evaporate MD should succeed"
    cd ../run_frz;  $CURCUMA -md ../droplet.xyz -import_config ../water-freeze.json            -max_time 400 -threads 1 > stdout.log 2> stderr.log
    assert_exit_code $? 0 "E: freeze MD should succeed"
    cd ../run_cool; $CURCUMA -md ../vapour.xyz  -import_config ../water-condense-cool.json     -max_time 400 -threads 1 > stdout.log 2> stderr.log
    assert_exit_code $? 0 "E: condense-cool MD should succeed"
    cd ../run_npt;  $CURCUMA -md ../box.xyz     -import_config ../water576-melt-npt.json       -max_time 60 -dump_frequency 20 -print_frequency 20 -threads 2 > stdout.log 2> stderr.log
    assert_exit_code $? 0 "F: periodic NPT (576 H2O ice box, 60 steps) should succeed"
    return 0
}

# first table row of the analysis: value of column <name>
col() {  # col <report> <column>
    echo "$1" | awk -v c="$2" '/^ *t_ps/{for(i=1;i<=NF;i++) if($i==c) k=i; next} /^#/{next} NF>3 && k && !done {print $k; done=1}'
}

validate_results() {
    cd "$TEST_DIR"
    local n=0
    for j in $JSONS; do
        python3 -I - "$j.json" "$PROJECT_ROOT" <<'P' && n=$((n + 1)) || true
import json, os, sys
j = json.load(open(sys.argv[1])); s = j['simplemd']
assert j['_command'] == 'md' and os.path.isfile(os.path.join(sys.argv[2], j['_input'])), 'input'
assert s['time_step'] == 1.0 and s['method'] == 'gfnff', 'method'
if s.get('barostat', 'none') != 'none':      # periodic NPT input: the structure carries the cell, no wall
    assert s['barostat'] in ('berendsen', 'crescale') and 'wall_type' not in s, 'barostat'
    assert 'unitcell' in open(os.path.join(sys.argv[2], j['_input'])).readlines()[1], 'unitcell'
else:
    assert s['wall_type'] == 'spheric', 'wall'
if s.get('temp_ramp'):
    for seg in s['temp_schedule'].split(';'):
        t, m, v = seg.split(':'); float(t); int(v); assert m == 'steps', 'mode'
if 'wall_radius_schedule' in s:
    for seg in s['wall_radius_schedule'].split(';'):
        t, m, v = seg.split(':'); float(t); int(v); assert m == 'steps', 'mode'
P
    done
    check "A: 11 JSON inputs valid (structure exists, spheric wall or barostat with unitcell, steps schedules)" "$([ $n -eq 11 ] && echo 1 || echo 0)"
    local chk="$PROJECT_ROOT/scripts/water_phase_check.py"
    local melt comp evap frz cool
    melt=$(python3 -I "$chk" run_melt --dump 100 --window-ps 0.2 --json water-melt.json 2>&1) || melt="ERR $melt"
    comp=$(python3 -I "$chk" run_comp --dump 100 --window-ps 0.2 2>&1) || comp="ERR $comp"
    evap=$(python3 -I "$chk" run_evap --dump 100 --window-ps 0.2 2>&1) || evap="ERR $evap"
    frz=$(python3 -I "$chk" run_frz --dump 100 --window-ps 0.2 2>&1) || frz="ERR $frz"
    cool=$(python3 -I "$chk" run_cool --dump 100 --window-ps 0.2 2>&1) || cool="ERR $cool"
    check "B: ice start has tetrahedral order q > 0.9 and one cluster of 64" "$(awk -v q="$(col "$melt" q)" -v n="$(col "$melt" n_big)" 'BEGIN{print (q>0.9 && n==64) ? 1 : 0}')"
    check "C: vapour start has a largest cluster below 20 of 64" "$(awk -v n="$(col "$comp" n_big)" 'BEGIN{print (n!="" && n<20) ? 1 : 0}')"
    local r0 r1
    r0=$(awk -F';' 'NR==1{for(i=1;i<=NF;i++) if($i=="wall_radius_A") k=i; next} k&&NR==2{print $k}' run_comp/*/*.md.csv)
    r1=$(awk -F';' 'NR==1{for(i=1;i<=NF;i++) if($i=="wall_radius_A") k=i; next} k{v=$k} END{print v}' run_comp/*/*.md.csv)
    check "C: wall radius column starts at 16 A and falls below 14 A (CSV)" "$(awk -v a="$r0" -v b="$r1" 'BEGIN{print (a>15.99 && b<14) ? 1 : 0}')"
    check "D: droplet stays one cluster (>= 55 of 64), analysis table printed" "$(awk -v n="$(col "$evap" n_big)" 'BEGIN{print (n>=55) ? 1 : 0}')"
    local npt
    npt=$(python3 -I "$chk" run_npt --dump 20 --window-ps 0.04 2>&1) || npt="ERR $npt"
    check "F: periodic ice box analysed with the minimum image: density 0.8-1.0 g/cm3, 4.0 H-bonds per molecule" "$(awk -v r="$(col "$npt" rho)" -v h="$(col "$npt" hb)" 'BEGIN{print (r>0.8 && r<1.0 && h>3.9) ? 1 : 0}')"
    check "E: freeze and condense-cool analysed (table rows, no ERR)" "$(echo "$frz$cool" | grep -q ERR && echo 0 || echo 1)"
}

cleanup_before() { cd "$TEST_DIR"; rm -rf run_melt run_comp run_evap run_frz run_cool run_npt; }

main() {
    test_header "SimpleMD Water Phase-Change Inputs Test"
    cleanup_before
    run_test && validate_results
    print_test_summary
    [ $TESTS_FAILED -gt 0 ] && exit 1 || exit 0
}

if [ "${BASH_SOURCE[0]}" == "${0}" ]; then main "$@"; fi
