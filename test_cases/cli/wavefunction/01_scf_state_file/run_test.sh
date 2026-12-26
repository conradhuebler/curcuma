#!/bin/bash
# CLI Wavefunction Test 01: SCF state file (-wf_save / -wf_restart) of native GFN2 and native QM (HF closed and open shell)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026) - docs/WAVEFUNCTION_IO.md. Machine test: an SCF cut at the iteration limit leaves a state file,
# a restart from it reaches the energy of the uninterrupted run, the converged file holds energy and orbitals, a file of
# another basis is refused.

set -e
export LC_NUMERIC=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="wavefunction - 01: SCF state file"
test_header "$TEST_NAME"
cd "$SCRIPT_DIR"
rm -f *.json

energy() { sed 's/\x1b\[[0-9;]*m//g' | grep -a "Single Point Energy" | tail -1 | sed 's/.*= *\(-\?[0-9.]*\) Eh.*/\1/'; }
check() {   # check <description> <condition-exit-code>
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ "$2" = "0" ]; then echo -e "${GREEN}✓ PASS${NC}: $1"; TESTS_PASSED=$((TESTS_PASSED + 1))
    else echo -e "${RED}✗ FAIL${NC}: $1"; TESTS_FAILED=$((TESTS_FAILED + 1)); fi
}
jget() { python3 -c "import json,sys; d=json.load(open('$1')); print($2)" 2>/dev/null; }
close() { python3 -c "import sys; sys.exit(0 if abs(float('$1')-float('$2')) < $3 else 1)" 2>/dev/null; }

run_case() {   # run_case <label> <input.xyz> <tolerance> <curcuma args...>
    local label="$1" mol="$2" tol="$3"; shift 3
    local ref cut
    ref=$("$CURCUMA" -sp "$mol" "$@" -no_bmt -threads 2 -verbosity 1 2>&1 </dev/null | energy)
    check "$label: reference energy found ($ref)" "$([ -n "$ref" ] && echo 0 || echo 1)"
    # cut the SCF after 3 iterations: an error exit, but the state file is there
    set +e
    "$CURCUMA" -sp "$mol" "$@" -no_bmt -threads 2 -verbosity 1 -scf_max_iterations 3 -wf_save "$label.part.json" >/dev/null 2>&1 </dev/null
    local rc=$?
    set -e
    check "$label: SCF cut at the iteration limit exits with an error (rc $rc)" "$([ $rc -ne 0 ] && echo 0 || echo 1)"
    check "$label: state file written, not converged" "$([ "$(jget "$label.part.json" "d['converged']")" = "False" ] && echo 0 || echo 1)"
    local e2
    e2=$("$CURCUMA" -sp "$mol" "$@" -no_bmt -threads 2 -verbosity 1 -wf_restart "$label.part.json" -wf_save "$label.full.json" 2>&1 </dev/null | energy)
    check "$label: restart reaches the reference energy ($e2 against $ref)" "$(close "${e2:-0}" "$ref" "$tol" && echo 0 || echo 1)"
    check "$label: converged file holds the energy and orbitals" \
        "$([ "$(jget "$label.full.json" "d['converged'] and 'energy' in d and 'orbitals' in d")" = "True" ] && echo 0 || echo 1)"
}

run_case xtb_gfn2 caffeine.xyz 1e-7 -method gfn2
run_case qm_hf water.xyz 1e-7 -method hf
run_case qm_uhf water_cation.xyz 1e-6 -method hf -charge 1 -spin 1

# the converged QM file: the stored density is the orbital sum, the basis is named
python3 - <<'PY' && rc=0 || rc=1
import json, sys
d = json.load(open("qm_hf.full.json"))
n = d["scf"]["nbf"]
P = d["scf"]["density"]; C = d["orbitals"]["coefficients"]; f = d["orbitals"]["occupations"]
worst = 0.0
for i in range(n):
    for j in range(n):
        s = sum(f[k] * C[k][i] * C[k][j] for k in range(n))
        worst = max(worst, abs(P[j][i] - s))
sys.exit(0 if worst < 1e-10 and d["identity"]["basis"] == "def2-SVP" else 1)
PY
check "qm_hf: stored density equals the sum of the occupied orbitals" "$rc"

# a file of another basis is refused (error exit, no energy)
set +e
out=$("$CURCUMA" -sp water.xyz -method hf -qm.basis def2-TZVP -wf_restart qm_hf.full.json -no_bmt -verbosity 1 2>&1 </dev/null | sed 's/\x1b\[[0-9;]*m//g')
set -e
check "qm_hf: restart file of another basis set is refused" "$(echo "$out" | grep -q "another basis set" && echo 0 || echo 1)"

echo
echo "Tests run: $TESTS_RUN, passed: $TESTS_PASSED, failed: $TESTS_FAILED"
[ "$TESTS_FAILED" -gt 0 ] && exit 1
exit 0
