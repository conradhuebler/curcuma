#!/bin/bash

# Test: react_frag_proton_window_cross, proton-assignment window centred on the geometric crossing r_A = r_B (opt-in, RWP-Q Q5 part A)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 7, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md
#
# Structures: two r2SCAN-3c points of the Cl- + H2O proton-transfer scan (r(O-H) 1.05 and 1.55 A), revgfnff with
# topology_mode react + react_frag_charge_ensemble + react_frag_proton_assign.
#   1. switch false == absent (bitwise energy and gradient) at r 1.55
#   2. r 1.05 (outside both windows): switch on == off (bitwise energy)
#   3. r 1.55 (r_OH 1.55 / r_HCl 1.51: outside the s window, inside the crossing window): switch on blends two charge
#      variants (energy differs from off)
#   4. FD gate of the assembled surface at both points with the switch on: max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 23: revgfnff react_frag_proton_window_cross (proton window about r_A = r_B)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
P05 = os.path.abspath("chloride-water.pt-scan-r1.05.xyz")
P55 = os.path.abspath("chloride-water.pt-scan-r1.55.xyz")
ANSI = re.compile(r"\x1b\[[0-9;]*m")
REACT = ["-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true", "-gfnff.react_frag_proton_assign", "true"]
ON = REACT + ["-gfnff.react_frag_proton_window_cross", "true"]
fails = 0

def sp(xyz, extra, grad=True):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", "-1", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "1", "-no_bmt"] + extra + ["-dump_gradient", "g.txt"]
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    e, G = None, None
    if os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        e = float(me.group(1)) if me else None
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()] if grad else None
    shutil.rmtree(d, ignore_errors=True)
    return e, G

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def fd(xyz, extra, G, h=1e-4):
    lines = open(xyz).read().split("\n"); n = int(lines[0])
    atoms = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[2:2 + n]]
    dev = 0.0
    for k in range(n):
        for c in range(3):
            e = []
            for s in (1, -1):
                g = [(a, list(x)) for a, x in atoms]; g[k][1][c] += s * h
                f = tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False)
                f.write(f"{n}\n\n" + "".join(f"{a} {x[0]:.12f} {x[1]:.12f} {x[2]:.12f}\n" for a, x in g)); f.close()
                e.append(sp(f.name, extra, False)[0]); os.unlink(f.name)
            dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
    return dev

R = {"55_abs": sp(P55, REACT), "55_off": sp(P55, REACT + ["-gfnff.react_frag_proton_window_cross", "false"]), "55_on": sp(P55, ON),
     "05_off": sp(P05, REACT), "05_on": sp(P05, ON)}
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
E = {k: v[0] for k, v in R.items()}
check("window_cross false == absent (energy, bitwise)", E["55_abs"] == E["55_off"], f"{E['55_abs']!r} vs {E['55_off']!r}")
check("window_cross false == absent (gradient, bitwise)", R["55_abs"][1] == R["55_off"][1], "")
check("r 1.05, outside both windows: on == off (energy, bitwise)", E["05_on"] == E["05_off"], f"{E['05_on']!r} vs {E['05_off']!r}")
d = (E["55_on"] - E["55_off"]) * 627.5094740631
check("r 1.55, inside the crossing window only: on != off", abs(d) > 1e-3, f"{d:+.3f} kcal/mol")
for name, xyz, key in (("r 1.55 (in the window)", P55, "55_on"), ("r 1.05 (outside)", P05, "05_on")):
    dev = fd(xyz, ON, R[key][1])
    check(f"FD gate {name} (max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
