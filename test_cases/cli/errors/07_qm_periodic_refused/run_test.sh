#!/bin/bash
# Test: the native ab-initio QM methods refuse a periodic cell (QM_PERIODIC stage P0)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 2026). AI-generated, machine-tested only.
#
# Before P0 a unitcell line in the XYZ comment was ignored by QMEngine: -sp returned the vacuum energy of the cell
# contents with exit code 0 (docs/QM_PERIODIC_2026-11.md, P0). Each method below must now
#   (a) exit non-zero, (b) print the refusal ("no lattice sums"), (c) print no energy;
# (d) the same molecule without a cell still gives an energy (exit 0);
# since P2 hf (K1: lda, pbe, b3lyp; M1: tpss, scan) has the periodic path: (e) hf -sp with the cell gives the periodic energy, (f) hf with a triclinic cell
# is an error without an energy; since G1 hf -opt with the cell runs; -md with a failing energy exits non-zero.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="errors - 07: native QM refuses a periodic cell"
TEST_DIR="$SCRIPT_DIR"

strip() { sed 's/\x1b\[[0-9;]*m//g' "$1"; }

main() {
    test_header "$TEST_NAME"
    cd "$TEST_DIR"
    cleanup_test_artifacts
    { head -1 water.xyz; echo "unitcell 8.0 8.0 8.0"; tail -n +3 water.xyz; } > water_cell.xyz

    for METHOD in pbe-d4 scan-d4 mp2 ri-mp2 lmp2 ccsd hf-3c b2plyp; do
        $CURCUMA -sp water_cell.xyz -method "$METHOD" -threads 1 -no_bmt > "cell_${METHOD}.log" 2>&1
        local RC=$?
        TESTS_RUN=$((TESTS_RUN + 1))
        if [ $RC -ne 0 ] && strip "cell_${METHOD}.log" | grep -q "no lattice sums" \
           && ! strip "cell_${METHOD}.log" | grep -q "Single Point Energy"; then
            echo -e "${GREEN}PASS${NC}: $METHOD with a cell is refused (exit $RC, no energy)"
            TESTS_PASSED=$((TESTS_PASSED + 1))
        else
            echo -e "${RED}FAIL${NC}: $METHOD with a cell: exit $RC, refusal/energy lines:"
            strip "cell_${METHOD}.log" | grep -E "no lattice sums|Single Point Energy" | head -3
            TESTS_FAILED=$((TESTS_FAILED + 1))
        fi
    done

    $CURCUMA -sp water.xyz -method hf -threads 1 -no_bmt > vacuum_hf.log 2>&1
    local RC=$?
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ $RC -eq 0 ] && strip vacuum_hf.log | grep -q "Single Point Energy"; then
        echo -e "${GREEN}PASS${NC}: hf without a cell still gives an energy"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}FAIL${NC}: hf without a cell: exit $RC"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi

    $CURCUMA -sp water_cell.xyz -method hf -threads 1 -no_bmt > cell_hf.log 2>&1
    local RC=$?
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ $RC -eq 0 ] && strip cell_hf.log | grep -q "periodic Gamma" && strip cell_hf.log | grep -q "Single Point Energy"; then
        echo -e "${GREEN}PASS${NC}: hf with a cell runs the periodic path"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}FAIL${NC}: hf with a cell: exit $RC"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
    { head -1 water.xyz; echo "unitcell 8.0 8.0 8.0 90.0 80.0 90.0"; tail -n +3 water.xyz; } > water_tric.xyz
    $CURCUMA -sp water_tric.xyz -method hf -threads 1 -no_bmt > tric_hf.log 2>&1
    local RC=$?
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ $RC -ne 0 ] && strip tric_hf.log | grep -q "not orthorhombic" && ! strip tric_hf.log | grep -q "Single Point Energy"; then
        echo -e "${GREEN}PASS${NC}: hf with a triclinic cell is refused"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}FAIL${NC}: hf with a triclinic cell: exit $RC"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
    $CURCUMA -opt water_cell.xyz -method hf -threads 1 -no_bmt > opt_hf.log 2>&1
    local RC=$?
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ $RC -eq 0 ] && ! strip opt_hf.log | grep -q "ERROR"; then
        echo -e "${GREEN}PASS${NC}: hf -opt with a cell runs (periodic gradient, G1)"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}FAIL${NC}: hf -opt with a cell: exit $RC"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
    # -md whose energy calculation fails must end with a non-zero exit code (before G1: "unstable", exit 0)
    $CURCUMA -md water.xyz -method hf -qm.scf_max_iterations 2 -md.max_time 2 -threads 1 -no_bmt > md_fail.log 2>&1
    local RC=$?
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ $RC -ne 0 ] && strip md_fail.log | grep -q "MD aborted"; then
        echo -e "${GREEN}PASS${NC}: -md with a failing energy exits non-zero"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}FAIL${NC}: -md with a failing energy: exit $RC"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi

    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
