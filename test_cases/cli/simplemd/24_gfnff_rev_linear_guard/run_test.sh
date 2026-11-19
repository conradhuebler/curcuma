#!/bin/bash
# Test: revgfnff torsion/inversion force stays bounded when a bond angle becomes linear (rev_linear_guard, react-MD heating)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 19, 2026), docs/REV_GFNFF_REACT_HEAT_2026-11-19.md
#
# Campaign md_combined, arm M6, formamide dimer, 2000 K, dt 0.0625 fs: at 14374.0 fs the angle N4-C2-O12 is 179.998
# degrees, the H-N-C-O torsions and the C2 inversion give 2.8e3 Eh/A on C2 at a finite energy, and one step adds
# 122 Eh of kinetic energy (T 1e7 K). The dihedral and out-of-plane angles are undefined on the line; the force grows as
# 1/(r sin theta). Here the same situation in a formamide monomer: the topology is built from the bent geometry
# (N-C-O 124 degrees, torsions and the C inversion exist), the MD restarts from state.json with O placed on the
# extension of N-C, 1e-5 A off the line (N-C-O 179.9995 degrees), O at rest, the other atoms with thermal velocities.
# state.json is an MD restart state, not a test structure (same arrangement as cli_simplemd_23); input.xyz is built from
# it below (O moved back to the bent position), so no structure file is added.
# Without the guard T reaches 6e5 K within 10 fs; with -gfnff.rev_linear_guard true T stays below 5 T0 = 10000 K.
# About 1 s, one thread.

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="simplemd - 24: revgfnff linear-angle guard keeps the torsion force bounded"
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
X = [g[3 * i:3 * i + 3] for i in range(6)]          # C N H H H O
sub = lambda a, b: [a[k] - b[k] for k in range(3)]
dot = lambda a, b: sum(a[k] * b[k] for k in range(3))
nrm = lambda a: math.sqrt(dot(a, a))
C, N, H = X[0], X[1], X[3]
u = sub(N, C); u = [v / nrm(u) for v in u]
w = sub(H, C); p = dot(w, u); w = [w[k] - p * u[k] for k in range(3)]; w = [-v / nrm(w) for v in w]
t = math.radians(124.0)
X[5] = [C[k] + 1.22 * (math.cos(t) * u[k] + math.sin(t) * w[k]) for k in range(3)]
with open(sys.argv[2], "w") as f:
    f.write("6\nformamide\n")
    for s, x in zip("C N H H H O".split(), X):
        f.write("%-2s %16.10f %16.10f %16.10f\n" % (s, *x))
PY
    ( cd a && timeout 60 $CURCUMA -md input.xyz -method revgfnff -temperature 2000 -maxtime 10 -md.restart_file state.json \
        -md.time_step 0.0625 -md.thermostat csvr -md.coupling 10 -md.rattle_12 false -md.no_restart -md.seed 42 \
        -threads 1 -verbosity 1 -md.print_frequency 0.0625 -no_bmt -gfnff.cache_topology false \
        -gfnff.rev_linear_guard true > stdout.log 2> stderr.log )
    return $?
}

validate_results() {
    TESTS_RUN=$((TESTS_RUN + 1))
    if python3 -I - <<'PY'
import re, sys
txt = re.sub(r"\x1b\[[0-9;]*m", "", open("a/stdout.log", errors="replace").read())
rows = re.findall(r"^\s*(\d+\.\d+)\s+(\S+)\s+\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+(\S+)", txt, re.M)
temps = [float(r[2]) for r in rows if r[2].lower() not in ("nan", "-nan")]
tmax = max(temps) if temps else float("inf")
last = float(rows[-1][0]) if rows else 0.0
ok = len(temps) == len(rows) and last >= 0.0099 and tmax < 10000.0
print(f"rows {len(rows)}, last {last:.4f} ps (expected 0.0100), T_max {tmax:.0f} K (expected < 10000)  {'ok' if ok else 'FAIL'}")
sys.exit(0 if ok else 1)
PY
    then
        TESTS_PASSED=$((TESTS_PASSED + 1))
        echo -e "${GREEN}✓ PASS${NC}: torsion/inversion force bounded at a linear angle"
    else
        TESTS_FAILED=$((TESTS_FAILED + 1))
        echo -e "${RED}✗ FAIL${NC}: temperature runaway at the linear N-C-O angle"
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
