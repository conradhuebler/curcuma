#!/bin/bash
# Test: revgfnff GPU hybrid (-method revgfnff -gpu cuda) reproduces the CPU revgfnff energy and gradient
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 2026, docs/REV_GFNFF_GPU.md): host bonded/repulsion/rev terms + device CN/EEQ/Coulomb/dispersion/HB.
# Gate: |dE| < 1e-8 Eh, max |dg| < 1e-6 Eh/A, the GPU really used (-gpu_strict true, no fallback), the hybrid announced.

set -e
export LC_NUMERIC=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="gfnff_gpu - 06: revgfnff GPU hybrid vs CPU (trisaccharide, 66 atoms)"
TEST_DIR="$SCRIPT_DIR"
XYZ="trisaccharide-c18h32o16.xyz"

run_test() {
    cd "$TEST_DIR"
    rm -f ./*.topo.json
    echo "Executing: $CURCUMA -sp $XYZ -method revgfnff -threads 1 -no_bmt -cache_topology false -dump_gradient grad_cpu.txt"
    $CURCUMA -sp "$XYZ" -method revgfnff -threads 1 -no_bmt -cache_topology false -dump_gradient grad_cpu.txt -verbosity 1 > cpu.log 2>&1
    assert_exit_code $? 0 "revgfnff CPU single point should succeed"
    rm -f ./*.topo.json
    echo "Executing: $CURCUMA -sp $XYZ -method revgfnff -gpu cuda -gpu_strict true -threads 1 -no_bmt -cache_topology false -dump_gradient grad_gpu.txt"
    $CURCUMA -sp "$XYZ" -method revgfnff -gpu cuda -gpu_strict true -threads 1 -no_bmt -cache_topology false -dump_gradient grad_gpu.txt -verbosity 1 > gpu.log 2>&1
    local exit_code=$?
    if grep -q "requires a CUDA build\|USE_CUDA\|no CUDA device\|cudaGetDeviceCount\|plugin did not provide" gpu.log 2>/dev/null; then
        echo -e "${YELLOW}SKIP${NC}: CUDA GFN-FF not available in this build or no device"
        exit 0
    fi
    assert_exit_code $exit_code 0 "revgfnff GPU hybrid single point should succeed (strict: no fallback)"
    return 0
}

validate_results() {
    TESTS_RUN=$((TESTS_RUN + 1))
    if grep -q "rev-gfnff GPU hybrid" gpu.log; then
        echo -e "${GREEN}✓ PASS${NC}: the hybrid is announced"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}✗ FAIL${NC}: no 'rev-gfnff GPU hybrid' line (ran on the CPU?)"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
    TESTS_RUN=$((TESTS_RUN + 1))
    if grep -q "GPU fallbacks during this run" gpu.log; then
        echo -e "${RED}✗ FAIL${NC}: GPU fallback counted"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    else
        echo -e "${GREEN}✓ PASS${NC}: no GPU fallback"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    fi
    # energy (17 digits in the dump header) and the full gradient, compared with awk
    local res
    res=$(awk 'FNR==2 { for (i=1;i<=NF;i++) if ($i=="energy") e[ARGIND]=$(i+1); next }
               /^#/ { next }
               { n[ARGIND]++; for (c=1;c<=3;c++) g[ARGIND, n[ARGIND], c]=$c }
               END { de=e[1]-e[2]; if (de<0) de=-de; dg=0;
                     if (n[1]!=n[2]) { print "ROWS"; exit }
                     for (r=1;r<=n[1];r++) for (c=1;c<=3;c++) { d=g[1,r,c]-g[2,r,c]; if (d<0) d=-d; if (d>dg) dg=d }
                     printf "%.3e %.3e %d\n", de, dg, (de<1e-8 && dg<1e-6) }' grad_cpu.txt grad_gpu.txt)
    echo "CPU vs GPU hybrid: |dE| |dg| pass = $res"
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ "$(echo "$res" | awk '{print $3}')" == "1" ]; then
        echo -e "${GREEN}✓ PASS${NC}: energy within 1e-8 Eh and gradient within 1e-6 Eh/A"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}✗ FAIL${NC}: CPU/GPU parity gate missed ($res)"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
}

cleanup_before() {
    cd "$TEST_DIR"
    cleanup_test_artifacts
    rm -f grad_cpu.txt grad_gpu.txt cpu.log gpu.log
}

main() {
    test_header "$TEST_NAME"
    cleanup_before
    if run_test; then
        validate_results
    fi
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
