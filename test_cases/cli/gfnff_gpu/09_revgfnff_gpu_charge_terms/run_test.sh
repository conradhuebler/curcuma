#!/bin/bash
# Test: coulomb_14_oo_scale, rev_frag_soft_charge and rev_charge_state_ref in the revgfnff GPU hybrid against the CPU
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 29, 2026, docs/REV_GFNFF_GPU.md section 10): until Nov 29 C14 and CSR took a counted CPU fallback
# and rev_frag_soft_charge was ignored by the GPU path without a message (Cl2- here: GPU = switch off). Gate: |dE| < 1e-8 Eh,
# max |dg| < 1e-6 Eh/A, -gpu_strict true (no fallback), and each switch must move the CPU energy (else the test proves nothing).

set -e
export LC_NUMERIC=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="gfnff_gpu - 09: C14 / soft fragment charge / charge-state reference in the revgfnff GPU hybrid vs CPU"
TEST_DIR="$SCRIPT_DIR"
SUGAR="methyl-a-d-glucopyranoside.xyz"
CL2="cl2-anion.xyz"
C14="-gfnff.coulomb_14_oo_scale 0.9"
SOFT="-gfnff.rev_frag_soft_charge true -gfnff.rev_charge_state_ref true -gfnff.frag_charge_model reference"

compare() {   # $1 $2 gradient dumps -> "|dE| |dg| pass"
    awk 'FNR==2 { for (i=1;i<=NF;i++) if ($i=="energy") e[ARGIND]=$(i+1); next }
         /^#/ { next }
         { n[ARGIND]++; for (c=1;c<=3;c++) g[ARGIND, n[ARGIND], c]=$c }
         END { de=e[1]-e[2]; if (de<0) de=-de; dg=0;
               if (n[1]!=n[2]) { print "ROWS"; exit }
               for (r=1;r<=n[1];r++) for (c=1;c<=3;c++) { d=g[1,r,c]-g[2,r,c]; if (d<0) d=-d; if (d>dg) dg=d }
               printf "%.3e %.3e %d\n", de, dg, (de<1e-8 && dg<1e-6) }' "$1" "$2"
}

energy_of() { awk 'NR==2 { for (i=1;i<=NF;i++) if ($i=="energy") print $(i+1) }' "$1"; }

run_one() {   # $1 tag, $2 xyz, rest: extra args
    local tag=$1 xyz=$2; shift 2
    rm -f ./*.topo.json
    $CURCUMA -sp "$xyz" -method revgfnff -threads 1 -no_bmt -cache_topology false -dump_gradient "grad_$tag.txt" "$@" > "$tag.log" 2>&1
}

run_test() {
    cd "$TEST_DIR"
    run_one c14_off "$SUGAR"
    run_one c14_cpu "$SUGAR" $C14
    assert_exit_code $? 0 "revgfnff CPU single point with coulomb_14_oo_scale should succeed"
    set +e
    run_one c14_gpu "$SUGAR" $C14 -gpu cuda -gpu_strict true
    local exit_code=$?
    set -e
    if grep -q "requires a CUDA build\|USE_CUDA\|no CUDA device\|cudaGetDeviceCount\|plugin did not provide" c14_gpu.log 2>/dev/null; then
        echo -e "${YELLOW}SKIP${NC}: CUDA GFN-FF not available in this build or no device"
        exit 0
    fi
    assert_exit_code $exit_code 0 "GPU hybrid with coulomb_14_oo_scale should succeed (strict: no fallback)"
    run_one soft_off "$CL2" -charge -1 -gfnff.frag_charge_model reference
    run_one soft_cpu "$CL2" -charge -1 $SOFT
    set +e
    run_one soft_gpu "$CL2" -charge -1 $SOFT -gpu cuda -gpu_strict true
    exit_code=$?
    set -e
    assert_exit_code $exit_code 0 "GPU hybrid with rev_frag_soft_charge + rev_charge_state_ref should succeed (strict: no fallback)"
    return 0
}

check() {   # $1 description, $2 result line
    TESTS_RUN=$((TESTS_RUN + 1))
    echo "$1: |dE| |dg| pass = $2"
    if [ "$(echo "$2" | awk '{print $3}')" == "1" ]; then
        echo -e "${GREEN}✓ PASS${NC}: $1 within 1e-8 Eh / 1e-6 Eh/A"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}✗ FAIL${NC}: $1 parity gate missed"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
}

moves() {   # $1 description, $2 $3 dumps: the switch must change the CPU energy by > 1e-4 Eh
    TESTS_RUN=$((TESTS_RUN + 1))
    local a b
    a=$(energy_of "$2"); b=$(energy_of "$3")
    if awk -v a="$a" -v b="$b" 'BEGIN { d=a-b; if (d<0) d=-d; exit !(d > 1e-4) }'; then
        echo -e "${GREEN}✓ PASS${NC}: $1 acts on the CPU ($a vs $b Eh)"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}✗ FAIL${NC}: $1 does not change the CPU energy ($a vs $b Eh): the parity check proves nothing"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
}

validate_results() {
    TESTS_RUN=$((TESTS_RUN + 1))
    if grep -q "GPU fallbacks during this run" c14_gpu.log soft_gpu.log; then
        echo -e "${RED}✗ FAIL${NC}: GPU fallback counted"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    else
        echo -e "${GREEN}✓ PASS${NC}: no GPU fallback"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    fi
    moves "coulomb_14_oo_scale" grad_c14_cpu.txt grad_c14_off.txt
    moves "rev_frag_soft_charge + rev_charge_state_ref" grad_soft_cpu.txt grad_soft_off.txt
    check "CPU vs GPU, coulomb_14_oo_scale 0.9 (methyl glucoside)" "$(compare grad_c14_cpu.txt grad_c14_gpu.txt)"
    check "CPU vs GPU, soft fragment charge + CSR (Cl2-)" "$(compare grad_soft_cpu.txt grad_soft_gpu.txt)"
}

cleanup_before() {
    cd "$TEST_DIR"
    cleanup_test_artifacts
    rm -f grad_*.txt c14_*.log soft_*.log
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
