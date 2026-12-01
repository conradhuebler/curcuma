#!/bin/bash

# Test: revgfnff preset selector -gfnff.rev_preset (b1s default since Dec 1, 2026, b0 = preset of 7160a2e3)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 1, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probes (structure library): nh3-brf.hal59 (K2 acts), hf3-ts.px13 (P1/P3 act), methyl-a-d-glucopyranoside (WELL with
# the H-bond ring rule acts). Checks, all on -sp -dump_gradient (energy and gradient compared as printed, 17 digits):
#   1. default == b0 + the nine B1s flags given explicitly (bitwise)
#   2. b0 differs from the default on every probe
#   3. an explicit flag wins: -gfnff.rev_well_form mg3 == b0 + K2 + PT + SOFT (bitwise; the two WELL sub-values stay off)
#   4. plain gfnff ignores rev_preset (b1s, b0 bitwise equal)
#   5. an unknown preset name stops with an error
# Not covered: rev_frag_soft_charge acting (no library structure has a soft contact; it acted on 2 of 102 structures,
# GMTKN55 AHB21/7 and BH76/fch3fts, in the Dec 1 equivalence run).

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 19: revgfnff preset b1s / b0"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
PROBES = ["nh3-brf.hal59.xyz", "hf3-ts.px13.xyz", "methyl-a-d-glucopyranoside.xyz"]
WELL = ["-gfnff.rev_well_form", "strength", "-gfnff.rev_well_strength_ionic", "8", "-gfnff.rev_well_mixed_hb_min_ring", "7"]
REST = ["-gfnff.rev_share_halogen_donor", "true", "-gfnff.rev_over_exclude_halogen_pairs", "true",
        "-gfnff.rev_share_h_first", "true", "-gfnff.rev_share_halonium_rule", "true", "-gfnff.rev_x_bridge_share", "true",
        "-gfnff.rev_frag_soft_charge", "true"]
B0 = ["-gfnff.rev_preset", "b0"]
fails = 0

def sp(xyz, method, extra):
    d = tempfile.mkdtemp()
    shutil.copy(os.path.abspath(xyz), os.path.join(d, "s.xyz"))
    r = subprocess.run([B, "-sp", "s.xyz", "-method", method, "-gfnff.cache_topology", "false", "-threads", "1",
                        "-verbosity", "0", "-no_bmt", "-dump_gradient", "g.txt"] + extra,
                       cwd=d, capture_output=True, text=True, timeout=300)
    g = os.path.join(d, "g.txt")
    out = open(g).read() if r.returncode == 0 and os.path.exists(g) else None
    shutil.rmtree(d, ignore_errors=True)
    return r.returncode, out

def check(name, ok, detail=""):
    global fails
    print(("PASS " if ok else "FAIL ") + name + (": " + detail if detail else ""))
    fails += 0 if ok else 1

for p in PROBES:
    _, dflt = sp(p, "revgfnff", [])
    _, expl = sp(p, "revgfnff", B0 + WELL + REST)
    _, b0 = sp(p, "revgfnff", B0)
    _, mg3 = sp(p, "revgfnff", ["-gfnff.rev_well_form", "mg3"])
    _, b0rest = sp(p, "revgfnff", B0 + REST)
    e = lambda t: t.splitlines()[1] if t else "none"
    check(f"{p}: default == b0 + explicit B1s flags (bitwise)", dflt is not None and dflt == expl, e(dflt) + " | " + e(expl))
    check(f"{p}: b0 differs from the default", b0 is not None and dflt is not None and b0 != dflt, e(b0))
    check(f"{p}: explicit rev_well_form mg3 wins (== b0 + K2 + PT + SOFT, bitwise)", mg3 is not None and mg3 == b0rest,
          e(mg3) + " | " + e(b0rest))
_, g1 = sp(PROBES[1], "gfnff", [])
_, g2 = sp(PROBES[1], "gfnff", B0)
check("gfnff ignores rev_preset (bitwise)", g1 is not None and g1 == g2)
rc, _ = sp(PROBES[1], "revgfnff", ["-gfnff.rev_preset", "nonsense"])
check("unknown rev_preset is refused", rc != 0, f"exit code {rc}")
print(f"SUMMARY failures={fails}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    set -e
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ $rc -eq 0 ]; then
        echo -e "${GREEN}✓ PASS${NC}: preset b1s/b0 checks"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}✗ FAIL${NC}: preset b1s/b0 checks"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
