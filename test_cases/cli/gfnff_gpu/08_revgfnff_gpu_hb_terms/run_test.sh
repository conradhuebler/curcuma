#!/bin/bash
# Test: revgfnff GPU hybrid with hb_coop_term and hb_qassist on the device (PARAM rev_gpu_hb, M4)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 17, 2026, docs/REV_GFNFF_GPU.md section 9): k_rev_hb_triples / k_rev_hbcoop_pairs against the
# CPU revgfnff. OH-(H2O)6 (WATER27, q -1): hbq at the ionic acceptor and hbcoop; H3O+(H2O)2 (q +1): hbcoop with the
# charged donor (hb_coop_k_dd_q; no hbq triple, the bridging H is shared); urea3(H2O)8: neutral chain / dd / aa pairs. Gate: |dE| < 1e-10 Eh, max |dg| < 1e-10 Eh/A, the device terms announced,
# no fallback (-gpu_strict true), both components non-zero in the verbosity-2 report; rev_gpu_hb false gives the same.

set -e
export LC_NUMERIC=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="gfnff_gpu - 08: revgfnff GPU hybrid, hb_coop_term and hb_qassist on the device"
TEST_DIR="$SCRIPT_DIR"
SKIPPED=0

# one structure: CPU, GPU (device terms) and GPU with rev_gpu_hb false; $1 xyz, $2 charge, $3 tag
run_one() {
    local xyz="$1" q="$2" tag="$3"
    local common="-method revgfnff -charge $q -threads 1 -no_bmt -cache_topology false -gfnff.frag_charge_model reference -verbosity 2"
    rm -f ./*.topo.json
    $CURCUMA -sp "$xyz" $common -dump_gradient "grad_${tag}_cpu.txt" > "${tag}_cpu.log" 2>&1
    assert_exit_code $? 0 "$tag: revgfnff CPU single point should succeed"
    rm -f ./*.topo.json
    set +e
    $CURCUMA -sp "$xyz" $common -gpu cuda -gpu_strict true -dump_gradient "grad_${tag}_gpu.txt" > "${tag}_gpu.log" 2>&1
    local exit_code=$?
    set -e
    if grep -q "requires a CUDA build\|USE_CUDA\|no CUDA device\|cudaGetDeviceCount\|plugin did not provide" "${tag}_gpu.log" 2>/dev/null; then
        SKIPPED=1
        return 0
    fi
    assert_exit_code $exit_code 0 "$tag: revgfnff GPU hybrid single point should succeed (strict: no fallback)"
    rm -f ./*.topo.json
    $CURCUMA -sp "$xyz" $common -gpu cuda -gpu_strict true -gfnff.rev_gpu_hb false -dump_gradient "grad_${tag}_off.txt" > "${tag}_off.log" 2>&1
    assert_exit_code $? 0 "$tag: GPU hybrid with rev_gpu_hb false should succeed"
}

run_test() {
    cd "$TEST_DIR"
    run_one water27-ohm-h2o6.xyz -1 ohm
    [ $SKIPPED -eq 1 ] && return 0
    run_one hydronium-water2.xyz 1 h3op
    run_one urea3-water8.gfn2-relaxed.xyz 0 urea
    return 0
}

# max |dE| and |dg| of two gradient dumps; prints "de dg pass(1e-10)"
compare() {
    awk 'FNR==2 { for (i=1;i<=NF;i++) if ($i=="energy") e[ARGIND]=$(i+1); next }
         /^#/ { next }
         { n[ARGIND]++; for (c=1;c<=3;c++) g[ARGIND, n[ARGIND], c]=$c }
         END { de=e[1]-e[2]; if (de<0) de=-de; dg=0;
               if (n[1]!=n[2]) { print "ROWS"; exit }
               for (r=1;r<=n[1];r++) for (c=1;c<=3;c++) { d=g[1,r,c]-g[2,r,c]; if (d<0) d=-d; if (d>dg) dg=d }
               printf "%.3e %.3e %d\n", de, dg, (de<1e-10 && dg<1e-10) }' "$1" "$2"
}

check() {   # $1 condition result (0 = pass), $2 message
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ "$1" == "0" ]; then
        echo -e "${GREEN}✓ PASS${NC}: $2"; TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}✗ FAIL${NC}: $2"; TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
}

validate_results() {
    set +e   # a failed check must be counted, not end the script
    if [ $SKIPPED -eq 1 ]; then
        echo -e "${YELLOW}SKIP${NC}: CUDA GFN-FF not available in this build or no device"
        return 0
    fi
    for tag in ohm h3op urea; do
        grep -q "hb_coop_term and hb_qassist on the device" "${tag}_gpu.log"; check $? "$tag: device terms announced"
        ! grep -q "GPU fallbacks during this run" "${tag}_gpu.log"; check $? "$tag: no GPU fallback"
        local res off
        res=$(compare "grad_${tag}_cpu.txt" "grad_${tag}_gpu.txt")
        off=$(compare "grad_${tag}_cpu.txt" "grad_${tag}_off.txt")
        echo "$tag CPU vs GPU (device terms): |dE| |dg| pass = $res; CPU vs GPU (rev_gpu_hb false): $off"
        [ "$(echo "$res" | awk '{print $3}')" == "1" ]; check $? "$tag: device terms within 1e-10 Eh and 1e-10 Eh/A of the CPU"
        [ "$(echo "$off" | awk '{print $3}')" == "1" ]; check $? "$tag: host terms (rev_gpu_hb false) within the same gate"
        # both components active and equal on CPU and GPU (report rows, 10 decimals)
        for row in "HB cooperativity" "HB charge-assisted"; do
            local c g
            # report rows are "[RESULT]  <row>  <energy> ..." behind ANSI colour codes
            c=$(sed 's/\x1b\[[0-9;]*m//g; s/\[RESULT\]//' "${tag}_cpu.log" | grep -a "^ *$row  " | tail -1 | awk '{print $3}')
            g=$(sed 's/\x1b\[[0-9;]*m//g; s/\[RESULT\]//' "${tag}_gpu.log" | grep -a "^ *$row  " | tail -1 | awk '{print $3}')
            if [ "$tag" != "ohm" ] && [ "$row" == "HB charge-assisted" ]; then
                continue   # no hbq triple (urea: K = 0; H3O+(H2O)2: shared proton)
            fi
            [ -n "$c" ] && [ "$c" == "$g" ] && awk -v x="$c" 'BEGIN { exit !(x != 0) }'
            check $? "$tag: $row CPU $c GPU $g (non-zero, equal in the report)"
        done
    done
}

cleanup_before() {
    cd "$TEST_DIR"
    cleanup_test_artifacts
    rm -f grad_*_cpu.txt grad_*_gpu.txt grad_*_off.txt ./*_cpu.log ./*_gpu.log ./*_off.log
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
