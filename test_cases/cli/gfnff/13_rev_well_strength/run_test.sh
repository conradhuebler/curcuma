#!/bin/bash
# Dec 1, 2026: pinned to -gfnff.rev_preset b0 (preset of 7160a2e3); this test checks single switches and values recorded on that basis

# Test: revgfnff well form 'strength' (G0 fourth design, opt-in) - registry wiring and the physical statements
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probes: ethene (one localised C=C) and benzene (six bonds of order 1.67, three localised pi bonds).
#   1. default revgfnff is not changed by the two new PARAMs while rev_well_form stays mg3 (bitwise)
#   2. strength with p_pi 0 and p_ring3 0 == sigmapi with pi_weight 1 (same core and tail, D = |k_b|)
#   3. ethene, p_pi 0.40: E - E(mixed) = +p_pi/2 |k_b(C=C)|, measured +39 kcal/mol; window 34-44
#   4. ethene: strength(p_pi 0.40) == sigmapi(pi_weight 0.60) within 1e-7 Eh (a localised pi bond: both laws agree)
#   5. benzene: shift(strength) / shift(sigmapi, same p) = pit/(n - 1) = 0.75 (three pi bonds, not four): window 0.70-0.80
#   6. the depth change carries no force below the switch: |g(strength) - g(mixed)| < 1e-10 Eh/A (ethene)
#   7. plain gfnff ignores the switch (bitwise); 8. p_pi >= 1 is an error (nonzero exit)
# Not covered here: the 3-ring term (no three-membered ring in test_cases/structures).

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 13: revgfnff rev_well_form strength (G0 fourth design)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
EH2KCAL = 627.509474
fails = 0

def sp(xyz, method, extra, grad=False):
    d = tempfile.mkdtemp()
    shutil.copy(os.path.abspath(xyz), os.path.join(d, "s.xyz"))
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

STR = ["-gfnff.rev_well_form", "strength"]
SIG = ["-gfnff.rev_well_form", "sigmapi"]
E, BZ = "ethene.xyz", "benzene.xyz"
e_def, _, _ = sp(E, "revgfnff", [])
e_defp, _, _ = sp(E, "revgfnff", ["-gfnff.rev_well_strength_pi", "0.2", "-gfnff.rev_well_strength_ring3", "0.3"])
e_mix, g_mix, _ = sp(E, "revgfnff", ["-gfnff.rev_well_form", "mixed"], grad=True)
e_s0, _, _ = sp(E, "revgfnff", STR + ["-gfnff.rev_well_strength_pi", "0", "-gfnff.rev_well_strength_ring3", "0"])
e_l1, _, _ = sp(E, "revgfnff", SIG + ["-gfnff.rev_well_pi_weight", "1.0"])
e_str, g_str, _ = sp(E, "revgfnff", STR, grad=True)
e_sig, _, _ = sp(E, "revgfnff", SIG + ["-gfnff.rev_well_pi_weight", "0.60"])
b_mix, _, _ = sp(BZ, "revgfnff", ["-gfnff.rev_well_form", "mixed"])
b_str, _, _ = sp(BZ, "revgfnff", STR)
b_sig, _, _ = sp(BZ, "revgfnff", SIG + ["-gfnff.rev_well_pi_weight", "0.60"])
g_def, _, _ = sp(E, "gfnff", [])
g_on, _, _ = sp(E, "gfnff", STR)
_, _, rc_bad = sp(E, "revgfnff", STR + ["-gfnff.rev_well_strength_pi", "1.2"])
vals = [e_def, e_defp, e_mix, e_s0, e_l1, e_str, e_sig, b_mix, b_str, b_sig, g_def, g_on]
if None in vals or g_mix is None or g_str is None:
    check("all single points ran", False, str(vals))
    sys.exit(1)
check("default revgfnff ignores the strength PARAMs (bitwise)", e_def == e_defp, f"{e_def} vs {e_defp}")
check("strength with p_pi 0, p_ring3 0 == sigmapi with pi_weight 1", e_s0 == e_l1, f"{e_s0} vs {e_l1}")
de = (float(e_str) - float(e_mix)) * EH2KCAL
check("strength raises E(ethene) by p_pi/2 |k_b| (34-44 kcal/mol)", 34.0 < de < 44.0, f"{de:.2f} kcal/mol")
check("ethene: strength(0.40) == sigmapi(lambda 0.60)", abs(float(e_str) - float(e_sig)) < 1e-7, f"{e_str} vs {e_sig}")
ratio = (float(b_str) - float(b_mix)) / (float(b_sig) - float(b_mix))
check("benzene: three localised pi bonds, shift ratio strength/sigmapi 0.70-0.80", 0.70 < ratio < 0.80, f"{ratio:.4f}")
dg = max(abs(a - b) for a, b in zip(g_str, g_mix))
check("no force from the depth change below the switch", dg < 1e-10, f"max |dg| = {dg:.2e} Eh/A")
check("gfnff: switch ignored (bitwise)", g_def == g_on, f"{g_def} vs {g_on}")
check("p_pi >= 1 is an error", rc_bad != 0, f"exit code {rc_bad}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
