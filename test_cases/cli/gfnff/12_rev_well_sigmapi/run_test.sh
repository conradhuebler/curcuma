#!/bin/bash
# Dec 1, 2026: pinned to -gfnff.rev_preset b0 (preset of 7160a2e3); this test checks single switches and values recorded on that basis

# Test: revgfnff well form 'sigmapi' (G0 third design, opt-in) - registry wiring and the two physical statements
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probe: ethene (structure library, every bond below the switch, one C=C of order ~2).
#   1. default revgfnff is not changed by the three new PARAMs while rev_well_form stays mg3 (bitwise)
#   2. sigmapi with pi_weight 1 and the switch out of reach (5/6) == rev_well_form mixed (Gaussian core, H-O rows
#      untouched; ethene has no H-O): printed energy equal
#   3. sigmapi (pi_weight 0.70): E - E(mixed) = +(1 - 0.70)/2 |k_b(C=C)|, measured +29.2 kcal/mol; window 25-33
#   4. the depth change carries no force below the switch: |g(sigmapi) - g(mixed)| < 1e-10 Eh/A
#   5. plain gfnff ignores the switch (bitwise); 6. an empty switch window is an error (nonzero exit)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 12: revgfnff rev_well_form sigmapi (G0 third design)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
XYZ = os.path.abspath("ethene.xyz")
EH2KCAL = 627.509474
fails = 0

def sp(method, extra, grad=False):
    d = tempfile.mkdtemp()
    shutil.copy(XYZ, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", method, "-gfnff.rev_preset", "b0", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "1", "-no_bmt"] + extra + (["-dump_gradient", "g.txt"] if grad else [])
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    m = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh", r.stdout)
    g = None
    if grad and os.path.exists(os.path.join(d, "g.txt")):
        g = [float(v) for l in open(os.path.join(d, "g.txt")).read().splitlines()[2:] for v in l.split()]
    shutil.rmtree(d, ignore_errors=True)
    return (m.group(1) if m else None), g, r.returncode

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

SIG = ["-gfnff.rev_well_form", "sigmapi"]
e_def, _, _ = sp("revgfnff", [])
e_defp, _, _ = sp("revgfnff", ["-gfnff.rev_well_pi_weight", "0.5", "-gfnff.rev_well_switch_begin", "0.1"])
e_mix, g_mix, _ = sp("revgfnff", ["-gfnff.rev_well_form", "mixed"], grad=True)
e_l1, _, _ = sp("revgfnff", SIG + ["-gfnff.rev_well_pi_weight", "1.0", "-gfnff.rev_well_switch_begin", "5",
                                   "-gfnff.rev_well_switch_end", "6"])
e_sig, g_sig, _ = sp("revgfnff", SIG, grad=True)
g_def, _, _ = sp("gfnff", [])
g_on, _, _ = sp("gfnff", SIG)
_, _, rc_bad = sp("revgfnff", SIG + ["-gfnff.rev_well_switch_begin", "0.4", "-gfnff.rev_well_switch_end", "0.3"])
if None in (e_def, e_defp, e_mix, e_l1, e_sig, g_def, g_on) or g_mix is None or g_sig is None:
    check("all single points ran", False, str([e_def, e_defp, e_mix, e_l1, e_sig, g_def, g_on]))
    sys.exit(1)
check("default revgfnff ignores the sigmapi PARAMs (bitwise)", e_def == e_defp, f"{e_def} vs {e_defp}")
check("sigmapi pi_weight 1, switch out of reach == mixed", e_l1 == e_mix, f"{e_l1} vs {e_mix}")
de = (float(e_sig) - float(e_mix)) * EH2KCAL
check("sigmapi raises E(ethene) by the pi-depth change (25-33 kcal/mol)", 25.0 < de < 33.0, f"{de:.2f} kcal/mol")
dg = max(abs(a - b) for a, b in zip(g_sig, g_mix))
check("no force from the depth change below the switch", dg < 1e-10, f"max |dg| = {dg:.2e} Eh/A")
check("gfnff: switch ignored (bitwise)", g_def == g_on, f"{g_def} vs {g_on}")
check("empty switch window is an error", rc_bad != 0, f"exit code {rc_bad}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
