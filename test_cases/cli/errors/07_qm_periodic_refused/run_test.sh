#!/bin/bash
# Test: the native ab-initio QM methods refuse a periodic cell (QM_PERIODIC stage P0)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 2026). AI-generated, machine-tested only.
#
# Before P0 a unitcell line in the XYZ comment was ignored by QMEngine: -sp returned the vacuum energy of the cell
# contents with exit code 0 (docs/QM_PERIODIC_2026-11.md, P0). Each method below must now
#   (a) exit non-zero, (b) print the refusal ("no lattice sums"), (c) print no energy;
# and (d) the same molecule without a cell still gives an energy (exit 0).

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

    for METHOD in hf b3lyp mp2 ri-mp2 lmp2 ccsd hf-3c b2plyp; do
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

    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
