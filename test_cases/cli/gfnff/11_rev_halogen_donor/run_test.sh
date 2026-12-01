#!/bin/bash
# Dec 1, 2026: pinned to -gfnff.rev_preset b0 (preset of 7160a2e3); this test checks single switches and values recorded on that basis

# Test: revgfnff prototype K2 = -gfnff.rev_share_halogen_donor (K1) + -gfnff.rev_over_exclude_halogen_pairs
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probe: H3N...BrF of GMTKN55 HAL59 (nh3-brf.hal59, N-Br 2.36 A counts as a bond). Without K1 the N
# claims 4 partners against Val 3 and every N well is scaled by ~0.77; without K2 the N...Br contact
# enters the E_over sums. Both switches lower the complex energy.
#   1. switches absent == both false (bitwise, revgfnff)
#   2. K2 on (both true) lowers the revgfnff energy by more than 50 kcal/mol (measured Nov 18, 2026: 95.11)
#   3. K1 alone and K2-part alone each lower it (measured 95.11 and 11.03 kcal/mol)
#   4. plain gfnff ignores both switches (bitwise)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 11: revgfnff halogen donor / halogen pairs (K2 prototype)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
XYZ = os.path.abspath("nh3-brf.hal59.xyz")
K1 = ["-gfnff.rev_share_halogen_donor", "true"]
K2P = ["-gfnff.rev_over_exclude_halogen_pairs", "true"]
OFF = ["-gfnff.rev_share_halogen_donor", "false", "-gfnff.rev_over_exclude_halogen_pairs", "false"]
EH2KCAL = 627.509474
fails = 0

def sp(method, extra):
    d = tempfile.mkdtemp()
    shutil.copy(XYZ, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", method, "-gfnff.rev_preset", "b0", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "1", "-no_bmt"] + extra
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    shutil.rmtree(d, ignore_errors=True)
    m = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh", r.stdout)
    return m.group(1) if m else None

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

e_def, e_off = sp("revgfnff", []), sp("revgfnff", OFF)
e_k2, e_k1, e_k2p = sp("revgfnff", K1 + K2P), sp("revgfnff", K1), sp("revgfnff", K2P)
g_def, g_on = sp("gfnff", []), sp("gfnff", K1 + K2P)
if None in (e_def, e_off, e_k2, e_k1, e_k2p, g_def, g_on):
    check("all single points ran", False, str([e_def, e_off, e_k2, e_k1, e_k2p, g_def, g_on]))
    sys.exit(1)
check("revgfnff: switches absent == both false (bitwise)", e_def == e_off, f"{e_def} vs {e_off}")
de = (float(e_def) - float(e_k2)) * EH2KCAL
check("revgfnff: K2 on lowers E(H3N...BrF) by > 50 kcal/mol", de > 50.0, f"E_off - E_on = {de:.2f} kcal/mol")
de1 = (float(e_def) - float(e_k1)) * EH2KCAL
de2 = (float(e_def) - float(e_k2p)) * EH2KCAL
check("revgfnff: K1 alone lowers E", de1 > 1.0, f"{de1:.2f} kcal/mol")
check("revgfnff: halogen pairs out of E_over alone lowers E", de2 > 1.0, f"{de2:.2f} kcal/mol")
check("gfnff: both switches ignored (bitwise)", g_def == g_on, f"{g_def} vs {g_on}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
