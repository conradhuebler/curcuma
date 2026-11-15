#!/bin/bash
# Test: CUDA GFN-FF runs the frag_charge_model ensemble placement on the device when the plan is one variant
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 2026, docs/FRAG_CHARGE_MODEL.md "GPU"):
#   1. H3O+(H2O)2 (+1, atom 1 is a water O): the ensemble has one variant (charge on the hydronium, parity rule), the
#      reference rule would charge the water of atom 1. -gpu cuda -gpu_strict true must run on the device (no counted
#      fallback), with the CPU ensemble energy (1e-8 Eh) and NOT the reference energy (> 1 kcal/mol apart).
#   2. The same system with -gfnff.frag_charge_model reference stays on the device and equals the CPU reference energy.
#   3. Cl2- at 2.727 A (two fragments, two equal-weight variants): -gpu cuda takes the counted CPU fallback, names the
#      two variants, and equals the CPU ensemble energy; -gpu_strict true exits with code 3 there.
#   4. -gfnff.gpu_frag_charge_placement false restores the counted fallback for case 1.

set -e
export LC_NUMERIC=C

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="gfnff_gpu - 06: CUDA frag_charge_model ensemble placement on the device"
TEST_DIR="$SCRIPT_DIR"
ENERGY_TOLERANCE="0.00000001"   # 1e-8 Eh (measured: 1e-13 range)
COMMON="-method gfnff -no_bmt -cache_topology false -verbosity 1"

energy_of() {
    sed 's/\x1b\[[0-9;]*m//g' "$1" | grep "Single Point Energy" | grep -oE '[-+]?[0-9]+\.[0-9]+' | head -1
}

run_in() {   # run_in <dir> <log> <args...>: own directory per run (no shared topology cache or dump file)
    local d="$1" log="$2"; shift 2
    mkdir -p "$TEST_DIR/$d"
    rm -f "$TEST_DIR/$d"/*.log "$TEST_DIR/$d"/*.topo.json "$TEST_DIR/$d"/*.xyz
    cp "$TEST_DIR/h3o.xyz" "$TEST_DIR/cl2.xyz" "$TEST_DIR/$d/"
    ( cd "$TEST_DIR/$d" && $CURCUMA "$@" > "$log" 2>&1 ) || return $?
}

run_test() {
    cd "$TEST_DIR"
    set +e
    run_in r1 gpu.log -sp h3o.xyz $COMMON -charge 1 -gpu cuda -gpu_strict true
    RC_GPU=$?
    if grep -q "requires a CUDA build\|USE_CUDA\|no CUDA device\|cudaGetDeviceCount\|found no GPU plugin\|no usable CUDA" r1/gpu.log 2>/dev/null; then
        echo -e "${YELLOW}SKIP${NC}: CUDA GFN-FF not available (build or device)"
        exit 0
    fi
    run_in r2 cpu.log -sp h3o.xyz $COMMON -charge 1 -gpu none; RC_CPU=$?
    run_in r3 cpu_ref.log -sp h3o.xyz $COMMON -charge 1 -gpu none -gfnff.frag_charge_model reference; RC_CPUREF=$?
    run_in r4 gpu_ref.log -sp h3o.xyz $COMMON -charge 1 -gpu cuda -gpu_strict true -gfnff.frag_charge_model reference; RC_GPUREF=$?
    run_in r5 cl2_cpu.log -sp cl2.xyz $COMMON -charge -1 -gpu none; RC_CL2CPU=$?
    run_in r6 cl2_gpu.log -sp cl2.xyz $COMMON -charge -1 -gpu cuda; RC_CL2GPU=$?
    run_in r7 cl2_strict.log -sp cl2.xyz $COMMON -charge -1 -gpu cuda -gpu_strict true; RC_CL2STRICT=$?
    run_in r8 gpu_off.log -sp h3o.xyz $COMMON -charge 1 -gpu cuda -gfnff.gpu_frag_charge_placement false; RC_OFF=$?
    set -e
    return 0
}

validate_results() {
    cd "$TEST_DIR"
    assert_exit_code $RC_GPU 0 "H3O+(H2O)2 -gpu cuda -gpu_strict true runs without a fallback"
    assert_exit_code $RC_CPU 0 "CPU ensemble single point"
    assert_exit_code $RC_CPUREF 0 "CPU reference single point"
    assert_exit_code $RC_GPUREF 0 "GPU reference single point (strict)"
    assert_string_in_file "GPU workspace ready" "r1/gpu.log" "the device path ran for the ensemble placement"
    assert_string_in_file "the device runs it instead of the reference rule" "r1/gpu.log" "the override instance was built"
    assert_string_not_in_file "GPU fallbacks during this run" "r1/gpu.log" "no counted fallback for the single-variant case"
    local e_gpu e_cpu e_cpuref e_gpuref
    e_gpu=$(energy_of r1/gpu.log); e_cpu=$(energy_of r2/cpu.log); e_cpuref=$(energy_of r3/cpu_ref.log); e_gpuref=$(energy_of r4/gpu_ref.log)
    echo "H3O+(H2O)2: GPU ensemble $e_gpu, CPU ensemble $e_cpu, CPU reference $e_cpuref, GPU reference $e_gpuref Eh"
    assert_scientific_value "$e_cpu" "$e_gpu" "$ENERGY_TOLERANCE" "GPU ensemble placement equals the CPU ensemble energy"
    assert_scientific_value "$e_cpuref" "$e_gpuref" "$ENERGY_TOLERANCE" "GPU reference equals the CPU reference energy"
    TESTS_RUN=$((TESTS_RUN + 1))
    if python3 -c "import sys; sys.exit(0 if abs(float('$e_cpu') - float('$e_cpuref')) * 627.509 > 1.0 else 1)"; then
        echo -e "${GREEN}✓ PASS${NC}: ensemble and reference placements differ by more than 1 kcal/mol here (liveness)"
    else
        echo -e "${RED}✗ FAIL${NC}: ensemble and reference energies agree, the placement check is not exercised"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
    # 3. two variants: counted fallback, CPU energy, strict exits 3
    assert_exit_code $RC_CL2CPU 0 "Cl2- CPU ensemble single point"
    assert_exit_code $RC_CL2GPU 0 "Cl2- -gpu cuda (counted fallback) succeeds"
    assert_string_in_file "blends 2 charge variant(s)" "r6/cl2_gpu.log" "the fallback names the two variants"
    assert_string_in_file "GPU fallbacks during this run" "r6/cl2_gpu.log" "the fallback is counted"
    local e_cl2cpu e_cl2gpu
    e_cl2cpu=$(energy_of r5/cl2_cpu.log); e_cl2gpu=$(energy_of r6/cl2_gpu.log)
    echo "Cl2-: CPU ensemble $e_cl2cpu, -gpu cuda (fallback) $e_cl2gpu Eh"
    assert_scientific_value "$e_cl2cpu" "$e_cl2gpu" "$ENERGY_TOLERANCE" "two-variant case equals the CPU ensemble energy"
    assert_exit_code $RC_CL2STRICT 3 "Cl2- -gpu cuda -gpu_strict true stops at the fallback (exit 3)"
    # 4. switch off: old behaviour
    assert_exit_code $RC_OFF 0 "gpu_frag_charge_placement false runs (CPU fallback)"
    assert_string_in_file "gpu_frag_charge_placement false" "r8/gpu_off.log" "the switch is named in the fallback reason"
    assert_string_in_file "GPU fallbacks during this run" "r8/gpu_off.log" "the fallback is counted with the switch off"
}

main() {
    test_header "$TEST_NAME"
    cd "$TEST_DIR"
    if run_test; then
        validate_results
    fi
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
