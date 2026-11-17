#!/bin/bash
# Test: device E_over of the revgfnff GPU hybrid (M2) against the CPU revgfnff, plain and partner-weighted
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 17, 2026, docs/REV_GFNFF_GPU.md section 9): the trisaccharide compressed to 0.8 about its centroid,
# so that the over-coordination energy is far from zero (at equilibrium it is ~0 and the gate would see nothing).
# Gate: |dE| < 1e-8 Eh, max |dg| < 1e-6 Eh/A for rev_over_partner_weight false and true, the device E_over announced,
# no fallback (-gpu_strict true); -gfnff.rev_gpu_over false (host E_over) gives the same energy within the gate too.

set -e
export LC_NUMERIC=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="gfnff_gpu - 08: device E_over of the revgfnff GPU hybrid vs CPU (trisaccharide x0.8, 66 atoms)"
TEST_DIR="$SCRIPT_DIR"
SRC="trisaccharide-c18h32o16.xyz"
XYZ="tri080.xyz"

compare() {   # $1 $2 gradient dumps -> "|dE| |dg| pass"
    awk 'FNR==2 { for (i=1;i<=NF;i++) if ($i=="energy") e[ARGIND]=$(i+1); next }
         /^#/ { next }
         { n[ARGIND]++; for (c=1;c<=3;c++) g[ARGIND, n[ARGIND], c]=$c }
         END { de=e[1]-e[2]; if (de<0) de=-de; dg=0;
               if (n[1]!=n[2]) { print "ROWS"; exit }
               for (r=1;r<=n[1];r++) for (c=1;c<=3;c++) { d=g[1,r,c]-g[2,r,c]; if (d<0) d=-d; if (d>dg) dg=d }
               printf "%.3e %.3e %d\n", de, dg, (de<1e-8 && dg<1e-6) }' "$1" "$2"
}

run_one() {   # $1 tag, rest: extra args
    local tag=$1; shift
    rm -f ./*.topo.json
    $CURCUMA -sp "$XYZ" -method revgfnff -threads 1 -no_bmt -cache_topology false -dump_gradient "grad_$tag.txt" -verbosity 2 "$@" > "$tag.log" 2>&1
}

run_test() {
    cd "$TEST_DIR"
    awk 'NR==1 { n=$1 } NR>2 && NR<=n+2 { e[NR]=$1; x[NR]=$2; y[NR]=$3; z[NR]=$4; sx+=$2; sy+=$3; sz+=$4 }
         END { print n; print "trisaccharide scaled 0.8";
               for (i=3;i<=n+2;i++) printf "%s %.8f %.8f %.8f\n", e[i], sx/n+0.8*(x[i]-sx/n), sy/n+0.8*(y[i]-sy/n), sz/n+0.8*(z[i]-sz/n) }' "$SRC" > "$XYZ"
    run_one cpu
    assert_exit_code $? 0 "revgfnff CPU single point should succeed"
    set +e
    run_one gpu -gpu cuda -gpu_strict true
    local exit_code=$?
    set -e
    if grep -q "requires a CUDA build\|USE_CUDA\|no CUDA device\|cudaGetDeviceCount\|plugin did not provide" gpu.log 2>/dev/null; then
        echo -e "${YELLOW}SKIP${NC}: CUDA GFN-FF not available in this build or no device"
        exit 0
    fi
    assert_exit_code $exit_code 0 "revgfnff GPU hybrid single point should succeed (strict: no fallback)"
    run_one gpuhost -gpu cuda -gpu_strict true -gfnff.rev_gpu_over false
    run_one cpupw -gfnff.rev_over_partner_weight true
    run_one gpupw -gpu cuda -gpu_strict true -gfnff.rev_over_partner_weight true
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

validate_results() {
    for lg in gpu.log gpupw.log; do
        TESTS_RUN=$((TESTS_RUN + 1))
        if grep -q "over-coordination, H/X-bonds and BATM on the device" "$lg"; then
            echo -e "${GREEN}✓ PASS${NC}: device E_over announced ($lg)"
            TESTS_PASSED=$((TESTS_PASSED + 1))
        else
            echo -e "${RED}✗ FAIL${NC}: device E_over not announced ($lg)"
            TESTS_FAILED=$((TESTS_FAILED + 1))
        fi
    done
    TESTS_RUN=$((TESTS_RUN + 1))
    if grep -q "GPU fallbacks during this run" gpu.log gpuhost.log gpupw.log; then
        echo -e "${RED}✗ FAIL${NC}: GPU fallback counted"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    else
        echo -e "${GREEN}✓ PASS${NC}: no GPU fallback"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    fi
    # E_over must be non-trivial here, else the test proves nothing (verbosity-2 table row, Eh)
    TESTS_RUN=$((TESTS_RUN + 1))
    local eo
    eo=$(awk '/OverCoord/ { for (i=1;i<NF;i++) if ($i ~ /OverCoord$/) v=$(i+1) } END { print v }' cpu.log)   # the row starts with colour codes
    if awk -v v="$eo" 'BEGIN { exit !(v+0 > 1e-3 || v+0 < -1e-3) }'; then
        echo -e "${GREEN}✓ PASS${NC}: E_over = $eo (non-trivial)"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}✗ FAIL${NC}: E_over = '$eo' too small or not printed"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
    check "CPU vs GPU (device E_over)" "$(compare grad_cpu.txt grad_gpu.txt)"
    check "GPU host E_over vs device E_over" "$(compare grad_gpuhost.txt grad_gpu.txt)"
    check "CPU vs GPU, partner weight" "$(compare grad_cpupw.txt grad_gpupw.txt)"
}

cleanup_before() {
    cd "$TEST_DIR"
    cleanup_test_artifacts
    rm -f grad_*.txt cpu.log gpu.log gpuhost.log cpupw.log gpupw.log "$XYZ"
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
