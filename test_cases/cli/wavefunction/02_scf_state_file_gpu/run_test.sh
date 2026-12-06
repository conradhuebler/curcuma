#!/bin/bash
# CLI Wavefunction Test 02: SCF state file of the native QM with the device-resident SCF loop (-gpu cuda)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026) - docs/WAVEFUNCTION_IO.md. The device loop must really run (CURCUMA_QM_SCF_TRACE loop=device),
# a state file cut at the iteration limit continues on the device and on the host, a host file continues on the device.
# Skips (exit 77) when no CUDA device or plugin is available.

set -e
export LC_NUMERIC=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="wavefunction - 02: SCF state file, device SCF loop"
test_header "$TEST_NAME"
cd "$SCRIPT_DIR"
rm -f *.json

GPU=(-gpu cuda -gpu_strict true -qm.gpu_scf on)
COMMON=(-sp caffeine.xyz -method hf -no_bmt -threads 2 -verbosity 1)
strip() { sed 's/\x1b\[[0-9;]*m//g'; }
energy() { strip | grep -a "Single Point Energy" | tail -1 | sed 's/.*= *\(-\?[0-9.]*\) Eh.*/\1/'; }
check() { TESTS_RUN=$((TESTS_RUN + 1)); if [ "$2" = "0" ]; then echo -e "${GREEN}✓ PASS${NC}: $1"; TESTS_PASSED=$((TESTS_PASSED + 1)); else echo -e "${RED}✗ FAIL${NC}: $1"; TESTS_FAILED=$((TESTS_FAILED + 1)); fi; }
close() { python3 -c "import sys; sys.exit(0 if abs(float('$1')-float('$2')) < $3 else 1)" 2>/dev/null; }

set +e
ref_out=$(CURCUMA_QM_SCF_TRACE=1 "$CURCUMA" "${COMMON[@]}" "${GPU[@]}" 2>&1 </dev/null)
rc=$?
set -e
if [ $rc -ne 0 ] && echo "$ref_out" | grep -qiE "requires a CUDA build|no CUDA device|CUDA error|plugin|fallback"; then
    echo -e "${YELLOW}SKIP${NC}: the device SCF loop is not available here"
    exit 77
fi
ref=$(echo "$ref_out" | energy)
check "device SCF loop ran (trace: loop=device)" "$(echo "$ref_out" | grep -q "loop=device" && echo 0 || echo 1)"
check "device reference energy found ($ref)" "$([ -n "$ref" ] && echo 0 || echo 1)"

# cut at 3 iterations on the device: error exit, state file there
set +e
"$CURCUMA" "${COMMON[@]}" "${GPU[@]}" -scf_max_iterations 3 -wf_save gpu.part.json >/dev/null 2>&1 </dev/null
rc=$?
set -e
check "device SCF cut at the iteration limit exits with an error (rc $rc)" "$([ $rc -ne 0 ] && echo 0 || echo 1)"
check "state file written, not converged" "$([ "$(python3 -c "import json; print(json.load(open('gpu.part.json'))['converged'])")" = "False" ] && echo 0 || echo 1)"

out=$(CURCUMA_QM_SCF_TRACE=1 "$CURCUMA" "${COMMON[@]}" "${GPU[@]}" -wf_restart gpu.part.json 2>&1 </dev/null)
e=$(echo "$out" | energy)
check "restart on the device reaches the reference energy ($e against $ref)" "$(close "${e:-0}" "$ref" 1e-7 && echo 0 || echo 1)"
check "restart on the device runs the device loop" "$(echo "$out" | grep -q "loop=device" && echo 0 || echo 1)"

out=$(CURCUMA_QM_SCF_TRACE=1 "$CURCUMA" "${COMMON[@]}" -wf_restart gpu.part.json 2>&1 </dev/null)
e=$(echo "$out" | energy)
check "the device file continues on the host ($e)" "$(close "${e:-0}" "$ref" 1e-7 && echo 0 || echo 1)"
check "host restart runs the host loop" "$(echo "$out" | grep -q "loop=host" && echo 0 || echo 1)"

"$CURCUMA" "${COMMON[@]}" -scf_max_iterations 3 -wf_save host.part.json >/dev/null 2>&1 </dev/null || true
e=$("$CURCUMA" "${COMMON[@]}" "${GPU[@]}" -wf_restart host.part.json 2>&1 </dev/null | energy)
check "a host file continues on the device ($e)" "$(close "${e:-0}" "$ref" 1e-7 && echo 0 || echo 1)"

echo
echo "Tests run: $TESTS_RUN, passed: $TESTS_PASSED, failed: $TESTS_FAILED"
[ "$TESTS_FAILED" -gt 0 ] && exit 1
exit 0
