#!/bin/bash
# Test: -hold_atoms / -hold_bonds reach SimpleMD and the optimiser from the command line
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026) - docs/HOLD_ATOMS_BONDS.md
#
# The physics is checked in test_md_hold (C++); this test checks the flags (flat and dotted, owned by both the
# simplemd and the opt module) on butane with GFN-FF:
#   - -md -hold_atoms 1,5 -hold_bonds 8-11: atoms 1 and 5 identical in every trajectory frame, d(8,11) constant
#     within 1e-4 A, the DOF line reports the held atoms
#   - -opt -hold_atoms 1,5: atoms 1 and 5 of the optimised structure identical to the input
#   - a malformed -hold_atoms makes -md fail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../../test_utils.sh"

TEST_NAME="simplemd - 17: -hold_atoms / -hold_bonds"
TEST_DIR="$SCRIPT_DIR"

check_frames() {
    python3 - "$@" <<'PY'
import sys
def frames(path):
    lines = open(path).read().split('\n')
    out, k = [], 0
    while k < len(lines) and lines[k].strip():
        n = int(lines[k]); out.append([tuple(l.split()[1:4]) for l in lines[k + 2:k + 2 + n]]); k += n + 2
    return out
fr = frames(sys.argv[1])
held = [0, 4]
same = all(f[a] == fr[0][a] for f in fr for a in held)
def d(f, i, j):
    return sum((float(f[i][c]) - float(f[j][c])) ** 2 for c in range(3)) ** 0.5
dev = max(abs(d(f, 7, 10) - d(fr[0], 7, 10)) for f in fr)
print(len(fr), "same" if same else "moved", "ok" if dev < 1e-4 else "bond %.3e" % dev)
PY
}

main() {
    test_header "$TEST_NAME"
    cd "$TEST_DIR"
    rm -rf run_md run_opt run_bad
    mkdir -p run_md run_opt run_bad
    cp input.xyz run_md/; cp input.xyz run_opt/; cp input.xyz run_bad/

    (cd run_md && $CURCUMA -md input.xyz -method gfnff -md.max_time 200 -md.time_step 0.5 -md.dump_frequency 20 -md.write_xyz true \
        -hold_atoms 1,5 -md.hold_bonds 8-11 -threads 1 -no_bmt > md.log 2>&1; echo $? > rc.txt)
    assert_equals "0" "$(cat run_md/rc.txt)" "-md with held atoms and a held bond exits cleanly"
    local res
    # -no_bmt writes the trajectory into input.snapshots/ (SimpleMD legacy path)
    res=$(check_frames "$(find run_md -name input.trj.xyz | head -1)")
    echo "frames/held/bond: $res"
    assert_equals "same" "$(echo "$res" | awk '{print $2}')" "atoms 1 and 5 identical in every frame"
    assert_equals "ok" "$(echo "$res" | awk '{print $3}')" "d(8,11) constant within 1e-4 A"
    assert_string_in_file "Held atoms: 2 of 14" "run_md/md.log" "DOF report names the held atoms"

    (cd run_opt && $CURCUMA -opt input.xyz -method gfnff -hold_atoms 1,5 -threads 1 -no_bmt > opt.log 2>&1; echo $? > rc.txt)
    assert_equals "0" "$(cat run_opt/rc.txt)" "-opt with held atoms exits cleanly"
    local held_opt
    held_opt=$(python3 - run_opt/input.xyz run_opt/input.opt.xyz <<'PY'
import sys
def atoms(p):
    l = open(p).read().split('\n'); n = int(l[0]); return [list(map(float, x.split()[1:4])) for x in l[2:2 + n]]
a, b = atoms(sys.argv[1]), atoms(sys.argv[2])
print("same" if all(max(abs(a[i][c] - b[i][c]) for c in range(3)) < 1e-6 for i in (0, 4)) else "moved")
PY
)
    assert_equals "same" "$held_opt" "-opt keeps atoms 1 and 5 in place"

    (cd run_bad && $CURCUMA -md input.xyz -method gfnff -md.max_time 5 -hold_atoms 1,x -threads 1 -no_bmt > md.log 2>&1; echo $? > rc.txt)
    assert_equals "nonzero" "$([ "$(cat run_bad/rc.txt)" != "0" ] && echo nonzero || echo zero)" \
        "a malformed -hold_atoms stops -md"

    print_test_summary
}

main "$@"
