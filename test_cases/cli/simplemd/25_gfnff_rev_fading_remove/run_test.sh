#!/bin/bash
# Test: removing a dropped fading well in react MD does not re-parametrise the rest of the force field
# (rev_fading_remove_in_place)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 19, 2026), docs/REV_GFNFF_FADING_REMOVAL_2026-11-19.md
#
# removeOrphanFadingWells() used to regenerate the whole slot parameter set at the current geometry when the scan had
# dropped a fading well (w < rev_bo_break). The regeneration re-perceives geometry-dependent topology (GEODEP
# hybridisation of a 2-coordinate C at 150 degrees, torsions over an angle beyond 170 degrees), so unchanged
# neighbours got new parameters without a react event (fa2 2000 K: +362 kJ/mol in one step). Here a formamide
# monomer: the topology is built from the intact molecule (input.xyz, made from state.json below: formyl H at
# 1.110 A, N-C-O 124 degrees), the MD restarts from state.json with the formyl H at 2.50 A moving away and N-C-O at
# 153 degrees. The C-H bond breaks at the first scan, its well fades, the scan drops it within the 10 fs while N-C-O has
# opened to 176 degrees; the regeneration then removes the torsions over C (-13.09 kJ/mol, measured with the binary
# before the switch). With -gfnff.rev_fading_remove_in_place true only the copy is erased: the jump must be 0.
# state.json is an MD restart state, not a test structure (same arrangement as cli_simplemd_23/24).
# About 1 s, one thread.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="simplemd - 25: revgfnff fading-well removal without re-parametrisation"
TEST_DIR="$SCRIPT_DIR"

run_test() {
    cd "$TEST_DIR"
    rm -rf a
    cleanup_bmt_dirs
    mkdir -p a
    cp "$TEST_DIR/state.json" a/state.json
    python3 -I - a/state.json a/input.xyz <<'PY'
import json, sys, math
g = [float(v) for v in json.load(open(sys.argv[1]))["MD"]["geometry"].split("|")]
X = [g[3 * i:3 * i + 3] for i in range(6)]          # C N H H(formyl) H O
sub = lambda a, b: [a[k] - b[k] for k in range(3)]
dot = lambda a, b: sum(a[k] * b[k] for k in range(3))
nrm = lambda a: math.sqrt(dot(a, a))
C, N = X[0], X[1]
dh = sub(X[3], C); dh = [v / nrm(dh) for v in dh]
X[3] = [C[k] + 1.1100129789741198 * dh[k] for k in range(3)]   # formyl H back to the bonded distance
u = sub(N, C); u = [v / nrm(u) for v in u]
w = sub(X[3], C); p = dot(w, u); w = [w[k] - p * u[k] for k in range(3)]; w = [-v / nrm(w) for v in w]
t = math.radians(124.0)
X[5] = [C[k] + 1.22 * (math.cos(t) * u[k] + math.sin(t) * w[k]) for k in range(3)]
with open(sys.argv[2], "w") as f:
    f.write("6\nformamide\n")
    for s, x in zip("C N H H H O".split(), X):
        f.write("%-2s %16.10f %16.10f %16.10f\n" % (s, *x))
PY
    ( cd a && timeout 60 $CURCUMA -md input.xyz -method revgfnff -gfnff.topology_mode react -temperature 2000 -maxtime 10 \
        -md.restart_file state.json -md.time_step 0.25 -md.rev_dt_cap 0 -md.thermostat csvr -md.coupling 10 \
        -md.rattle_12 false -md.no_restart -md.seed 42 -threads 1 -verbosity 2 -md.print_frequency 0.25 -no_bmt \
        -gfnff.cache_topology false -gfnff.rev_well_form strength -gfnff.rev_fading_remove_in_place true \
        > stdout.log 2> stderr.log )
    return $?
}

validate_results() {
    TESTS_RUN=$((TESTS_RUN + 1))
    if python3 -I - <<'PY'
import re, sys
txt = re.sub(r"\x1b\[[0-9;]*m", "", open("a/stdout.log", errors="replace").read())
jumps = [float(x) for x in re.findall(r"fading-well removal jump ([-+0-9.]+) kJ/mol", txt)]
inplace = len(re.findall(r"fading well removed in place", txt))
rows = re.findall(r"^\s*(\d+\.\d+)\s+(\S+)\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+(\S+)", txt, re.M)
last = float(rows[-1][0]) if rows else 0.0
ok = len(jumps) >= 1 and inplace >= 1 and all(abs(j) <= 0.5 for j in jumps) and last >= 0.0099
print(f"removals {len(jumps)} (in place {inplace}), jumps {jumps} kJ/mol (expected |jump| <= 0.5), last {last:.4f} ps  {'ok' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
PY
    then
        TESTS_PASSED=$((TESTS_PASSED + 1))
        echo -e "${GREEN}✓ PASS${NC}: fading well removed without an energy jump"
    else
        TESTS_FAILED=$((TESTS_FAILED + 1))
        echo -e "${RED}✗ FAIL${NC}: fading-well removal changed the energy (or did not happen)"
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
