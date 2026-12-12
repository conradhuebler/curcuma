#!/bin/bash

# Test: revgfnff preset selector -gfnff.rev_preset (b2 default since Dec 6, 2026; b1s = default of Dec 1 - Dec 6, 2026;
# b0 = preset of 7160a2e3)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 1, 2026; b2 checks Dec 6, 2026; skip_h Dec 12, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probes (structure library): nh3-brf.hal59 (K2 acts), hf3-ts.px13 (P1/P3 act), methyl-a-d-glucopyranoside (WELL with
# the H-bond ring rule acts), cyclobutene.bhperi (a pi bond in a 4-ring: both b2 levers act). Checks, all on
# -sp -dump_gradient (energy and gradient compared as printed, 17 digits):
#   1. default == b0 + the nine B1s flags + rev_well_strength_pi 0.555 + rev_well_strength_ring4 0.074
#      + rev_well_tail_match_skip_h true (bitwise; skip_h joined b2 on Dec 12, 2026, RWP-Q Q23)
#   2. default == b1s + the three b2 values given explicitly (bitwise)
#   3. b1s == b0 + the nine B1s flags (bitwise; the default of Dec 1, 2026 unchanged)
#   4. b0 differs from the default on every probe; b1s differs from the default on cyclobutene
#   5. an explicit flag wins: -gfnff.rev_well_form mg3 == b0 + K2 + PT + SOFT (bitwise; the WELL sub-values and the two
#      b2 values stay off), and pi 0.40, ring4 0, skip_h false given explicitly == b1s
#   6. plain gfnff ignores rev_preset (b2, b1s, b0 bitwise equal)
#   7. an unknown preset name stops with an error
# Not covered: rev_frag_soft_charge acting (no library structure has a soft contact; it acted on 2 of 102 structures,
# GMTKN55 AHB21/7 and BH76/fch3fts, in the Dec 1 equivalence run).

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 19: revgfnff preset b2 / b1s / b0"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
PROBES = ["nh3-brf.hal59.xyz", "hf3-ts.px13.xyz", "methyl-a-d-glucopyranoside.xyz", "cyclobutene.bhperi.xyz"]
WELL = ["-gfnff.rev_well_form", "strength", "-gfnff.rev_well_strength_ionic", "8", "-gfnff.rev_well_mixed_hb_min_ring", "7"]
REST = ["-gfnff.rev_share_halogen_donor", "true", "-gfnff.rev_over_exclude_halogen_pairs", "true",
        "-gfnff.rev_share_h_first", "true", "-gfnff.rev_share_halonium_rule", "true", "-gfnff.rev_x_bridge_share", "true",
        "-gfnff.rev_frag_soft_charge", "true"]
B0 = ["-gfnff.rev_preset", "b0"]
B1S = ["-gfnff.rev_preset", "b1s"]
B2V = ["-gfnff.rev_well_strength_pi", "0.555", "-gfnff.rev_well_strength_ring4", "0.074",
       "-gfnff.rev_well_tail_match_skip_h", "true"]   # skip_h part of b2 since Q23 (Dec 12, 2026)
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
    _, expl = sp(p, "revgfnff", B0 + WELL + REST + B2V)
    _, b1sv = sp(p, "revgfnff", B1S + B2V)
    _, b1s = sp(p, "revgfnff", B1S)
    _, b1sexpl = sp(p, "revgfnff", B0 + WELL + REST)
    _, b0 = sp(p, "revgfnff", B0)
    _, mg3 = sp(p, "revgfnff", ["-gfnff.rev_well_form", "mg3"])
    _, b0rest = sp(p, "revgfnff", B0 + REST)
    _, undo = sp(p, "revgfnff", ["-gfnff.rev_well_strength_pi", "0.40", "-gfnff.rev_well_strength_ring4", "0",
                                 "-gfnff.rev_well_tail_match_skip_h", "false"])
    e = lambda t: t.splitlines()[1] if t else "none"
    check(f"{p}: default == b0 + explicit B1s flags + b2 values (bitwise)", dflt is not None and dflt == expl,
          e(dflt) + " | " + e(expl))
    check(f"{p}: default == b1s + explicit b2 values (bitwise)", dflt is not None and dflt == b1sv, e(b1sv))
    check(f"{p}: b1s == b0 + explicit B1s flags (bitwise)", b1s is not None and b1s == b1sexpl, e(b1s) + " | " + e(b1sexpl))
    check(f"{p}: b0 differs from the default", b0 is not None and dflt is not None and b0 != dflt, e(b0))
    if p.startswith("cyclobutene"):
        check(f"{p}: b1s differs from the default (pi and 4-ring levers act)", b1s is not None and dflt is not None
              and b1s != dflt, e(b1s))
    check(f"{p}: explicit rev_well_form mg3 wins (== b0 + K2 + PT + SOFT, bitwise)", mg3 is not None and mg3 == b0rest,
          e(mg3) + " | " + e(b0rest))
    check(f"{p}: explicit pi 0.40 / ring4 0 / skip_h false win (== b1s, bitwise)", undo is not None and undo == b1s, e(undo))
_, g1 = sp(PROBES[1], "gfnff", [])
_, g2 = sp(PROBES[1], "gfnff", B0)
_, g3 = sp(PROBES[1], "gfnff", B1S)
check("gfnff ignores rev_preset (bitwise)", g1 is not None and g1 == g2 and g1 == g3)
rc, _ = sp(PROBES[1], "revgfnff", ["-gfnff.rev_preset", "nonsense"])
check("unknown rev_preset is refused", rc != 0, f"exit code {rc}")
print(f"SUMMARY failures={fails}")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    set -e
    TESTS_RUN=$((TESTS_RUN + 1))
    if [ $rc -eq 0 ]; then
        echo -e "${GREEN}✓ PASS${NC}: preset b2/b1s/b0 checks"
        TESTS_PASSED=$((TESTS_PASSED + 1))
    else
        echo -e "${RED}✗ FAIL${NC}: preset b2/b1s/b0 checks"
        TESTS_FAILED=$((TESTS_FAILED + 1))
    fi
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
