#!/bin/bash
# Test: revgfnff GPU hybrid with a periodic cell (-gpu cuda -gfnff.gpu_periodic true) reproduces the CPU periodic revgfnff
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 15, 2026, docs/REV_GFNFF_GPU.md section 7): the urea/water cluster is centred on a corner of a
# 25 A cube, so molecules are torn across the faces (minimum image in every host and device term, Ewald on the host).
# Gate: |dE| < 1e-8 Eh, max |dg| < 1e-6 Eh/A, the GPU really used (-gpu_strict true, no fallback), both hybrids announced.

set -e
export LC_NUMERIC=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="gfnff_gpu - 07: revgfnff GPU periodic hybrid vs CPU (urea/water 197 atoms in a 25 A cell)"
TEST_DIR="$SCRIPT_DIR"
SRC="urea-water-cluster197.unrelaxed.xyz"
XYZ="cell197.xyz"

run_test() {
    cd "$TEST_DIR"
    rm -f ./*.topo.json
    # cell in the comment line, coordinates shifted so that the cluster centre sits on the cell corner
    awk 'NR==1 { n=$1 } NR>2 && NR<=n+2 { e[NR]=$1; x[NR]=$2; y[NR]=$3; z[NR]=$4; sx+=$2; sy+=$3; sz+=$4 }
         END { print n; print "charge=0 unitcell 25.0 25.0 25.0 90.0 90.0 90.0";
               for (i=3;i<=n+2;i++) printf "%s %.6f %.6f %.6f\n", e[i], x[i]-sx/n, y[i]-sy/n, z[i]-sz/n }' "$SRC" > "$XYZ"
    $CURCUMA -sp "$XYZ" -method revgfnff -threads 2 -no_bmt -cache_topology false -dump_gradient grad_cpu.txt -verbosity 2 > cpu.log 2>&1
    assert_exit_code $? 0 "revgfnff CPU single point with a cell should succeed"
    rm -f ./*.topo.json
    $CURCUMA -sp "$XYZ" -method revgfnff -gpu cuda -gpu_strict true -gfnff.gpu_periodic true -threads 2 -no_bmt -cache_topology false \
        -dump_gradient grad_gpu.txt -verbosity 2 > gpu.log 2>&1
    local exit_code=$?
    if grep -q "requires a CUDA build\|USE_CUDA\|no CUDA device\|cudaGetDeviceCount\|plugin did not provide" gpu.log 2>/dev/null; then
        echo -e "${YELLOW}SKIP${NC}: CUDA GFN-FF not available in this build or no device"
        exit 0
    fi
    assert_exit_code $exit_code 0 "revgfnff GPU periodic hybrid single point should succeed (strict: no fallback)"
    return 0
}

validate_results() {
    for pat in "rev-gfnff GPU hybrid" "S2 hybrid"; do
        TESTS_RUN=$((TESTS_RUN + 1))
        if grep -q "$pat" gpu.log; then
            echo -e "${GREEN}✓ PASS${NC}: '$pat' announced"
            TESTS_PASSED=$((TESTS_PASSED + 1))
        else
            echo -e "${RED}✗ FAIL${NC}: no '$pat' line"
            TESTS_FAILED=$((TESTS_FAILED + 1))
        fi
    done
    TESTS_RUN=$((TESTS_RUN + 1))
    if grep -q "GPU fallbacks during this run" gpu.log; then
        echo -e "${RED}✗ FAIL${NC}: GPU fallback counted"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    else
        echo -e "${GREEN}✓ PASS${NC}: no GPU fallback"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    fi
    local res
    res=$(awk 'FNR==2 { for (i=1;i<=NF;i++) if ($i=="energy") e[ARGIND]=$(i+1); next }
               /^#/ { next }
               { n[ARGIND]++; for (c=1;c<=3;c++) g[ARGIND, n[ARGIND], c]=$c }
               END { de=e[1]-e[2]; if (de<0) de=-de; dg=0;
                     if (n[1]!=n[2]) { print "ROWS"; exit }
                     for (r=1;r<=n[1];r++) for (c=1;c<=3;c++) { d=g[1,r,c]-g[2,r,c]; if (d<0) d=-d; if (d>dg) dg=d }
                     printf "%.3e %.3e %d\n", de, dg, (de<1e-8 && dg<1e-6) }' grad_cpu.txt grad_gpu.txt)
    echo "CPU vs GPU periodic hybrid: |dE| |dg| pass = $res"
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
    rm -f grad_cpu.txt grad_gpu.txt cpu.log gpu.log "$XYZ"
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
