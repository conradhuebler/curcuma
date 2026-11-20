#!/bin/bash
# Test: revgfnff switches the react-MD guards (and cn_zero_guard) on by default (preset in method_factory.cpp, Nov 20, 2026)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 20, 2026), docs/REV_GFNFF_REACT_HEAT_2026-11-19.md "Default"
#
# Same Formamid restart as cli_simplemd_25 (the state.json of that test is read from there, not copied).
# Run a: -method revgfnff -gfnff.topology_mode react WITHOUT -gfnff.rev_fading_remove_in_place: the preset turns the switch on,
#        the dropped fading well is erased in place, the removal jump must be <= 0.5 kJ/mol.
# Run b: the same with an explicit -gfnff.rev_fading_remove_in_place false: the explicit flag wins, the parameter set is
#        regenerated and the jump is the -13.09 kJ/mol of the old behaviour (|jump| > 5 kJ/mol).
# Runs c-e (Nov 20, 2026, cn_zero_guard in the preset, Known Issue #43): F- ... H2O frame of ahb21-fluoride-water at
#        d(F...H) = 2.2497 A, where CN(F) is exactly 0 (react MD frame 153, 38.0 fs). -sp -dump_gradient in react mode:
#        c revgfnff without the flag: max|g| <= 1 Eh/A (measured 0.214, FD 4.0e-8); d revgfnff with an explicit
#        -gfnff.cn_zero_guard false: max|g| > 5 Eh/A (measured 18.8, the spurious TERM 1b force on F); e plain gfnff keeps
#        the reference formula: max|g| > 5 Eh/A (18.8).
# About 2 s, one thread.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="simplemd - 26: revgfnff react-MD guards on by default"
TEST_DIR="$SCRIPT_DIR"

run_test() {
    cd "$TEST_DIR"
    rm -rf a b c d e
    cleanup_bmt_dirs
    mkdir -p a
    cp "$TEST_DIR/../25_gfnff_rev_fading_remove/state.json" a/state.json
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
        -gfnff.cache_topology false -gfnff.rev_well_form strength \
        > stdout.log 2> stderr.log )
    mkdir -p b
    cp a/state.json b/state.json
    cp a/input.xyz b/input.xyz
    ( cd b && timeout 60 $CURCUMA -md input.xyz -method revgfnff -gfnff.topology_mode react -temperature 2000 -maxtime 10 \
        -md.restart_file state.json -md.time_step 0.25 -md.rev_dt_cap 0 -md.thermostat csvr -md.coupling 10 \
        -md.rattle_12 false -md.no_restart -md.seed 42 -threads 1 -verbosity 2 -md.print_frequency 0.25 -no_bmt \
        -gfnff.cache_topology false -gfnff.rev_well_form strength -gfnff.rev_fading_remove_in_place false \
        > stdout.log 2> stderr.log )
    for v in c d e; do
        mkdir -p $v
        printf '4\nahb21 frame 153, d(F...H4) = 2.2497 A\nF -1.914872 -0.131100 -0.001272\nO 1.142535 -0.277035 -0.007860\nH 1.038770 0.720333 0.066621\nH 0.298048 -0.532012 0.082117\n' > $v/input.xyz
    done
    ( cd c && timeout 60 $CURCUMA -sp input.xyz -method revgfnff -gfnff.topology_mode react -charge -1 -threads 1 -no_bmt \
        -gfnff.cache_topology false -dump_gradient grad.txt > stdout.log 2> stderr.log )
    ( cd d && timeout 60 $CURCUMA -sp input.xyz -method revgfnff -gfnff.topology_mode react -charge -1 -threads 1 -no_bmt \
        -gfnff.cache_topology false -gfnff.cn_zero_guard false -dump_gradient grad.txt > stdout.log 2> stderr.log )
    ( cd e && timeout 60 $CURCUMA -sp input.xyz -method gfnff -gfnff.topology_mode react -charge -1 -threads 1 -no_bmt \
        -gfnff.cache_topology false -dump_gradient grad.txt > stdout.log 2> stderr.log )
    return $?
}

validate_results() {
    TESTS_RUN=$((TESTS_RUN + 1))
    if python3 -I - <<'PY'
import re, sys
def read(d):
    txt = re.sub(r"\x1b\[[0-9;]*m", "", open(d + "/stdout.log", errors="replace").read())
    jumps = [float(x) for x in re.findall(r"fading-well removal jump ([-+0-9.]+) kJ/mol", txt)]
    inplace = len(re.findall(r"fading well removed in place", txt))
    return jumps, inplace
ja, ia = read("a")
jb, ib = read("b")
ok_a = len(ja) >= 1 and ia >= 1 and all(abs(j) <= 0.5 for j in ja)
ok_b = len(jb) >= 1 and ib == 0 and any(abs(j) > 5.0 for j in jb)
print(f"a (preset): removals {len(ja)} in place {ia} jumps {ja}  {'ok' if ok_a else 'FAIL'}")
print(f"b (explicit false): removals {len(jb)} in place {ib} jumps {jb}  {'ok' if ok_b else 'FAIL'}")
def gmax(d):
    rows = [l.split() for l in open(d + "/grad.txt") if not l.startswith("#")]
    return max(abs(float(v)) for r in rows for v in r)
gc, gd, ge = gmax("c"), gmax("d"), gmax("e")
ok_c, ok_d, ok_e = gc <= 1.0, gd > 5.0, ge > 5.0
print(f"c (revgfnff, preset cn_zero_guard): max|g| {gc:.4f} Eh/A  {'ok' if ok_c else 'FAIL'}")
print(f"d (revgfnff, explicit cn_zero_guard false): max|g| {gd:.4f} Eh/A  {'ok' if ok_d else 'FAIL'}")
print(f"e (plain gfnff, reference formula): max|g| {ge:.4f} Eh/A  {'ok' if ok_e else 'FAIL'}")
sys.exit(0 if (ok_a and ok_b and ok_c and ok_d and ok_e) else 1)
PY
    then
        TESTS_PASSED=$((TESTS_PASSED + 1))
        echo -e "${GREEN}✓ PASS${NC}: revgfnff turns rev_fading_remove_in_place and cn_zero_guard on; an explicit false wins"
    else
        TESTS_FAILED=$((TESTS_FAILED + 1))
        echo -e "${RED}✗ FAIL${NC}: react-MD guard defaults do not behave as documented"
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
