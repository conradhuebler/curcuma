#!/bin/bash

# Test: rev_well_ionic_xh, Pauling ionic depth on every X-H bond incl. the mixed H-O core (opt-in, RWP-Q Q5 part B)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 7, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q5_PROTON_WINDOW_IONIC_DEPTH_2026-12-07.md
#
# revgfnff (preset b2: rev_well_form strength, rev_well_strength_ionic 8):
#   1. switch false == absent (bitwise energy and gradient), methanol
#   2. ammonia (no H-O bond): rev_well_ionic_xh == rev_well_strength_ionic_h (bitwise energy)
#   3. water: rev_well_ionic_xh - rev_well_strength_ionic_h is negative and at most the added depth of the two O-H wells,
#      2 x 8 (chi_O - chi_H)^2 = 24.60 kcal/mol (dE/dD = -(2y - y^2) lies in [-1, 0] near the minimum)
#   4. rev_well_strength_ionic 0: switch on == off (bitwise energy), water
#   5. FD gate of the assembled surface with the switch on: methanol and the formic acid-water proton-transfer TS,
#      max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 24: revgfnff rev_well_ionic_xh (ionic depth on every X-H bond)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
W, NH3, MEOH, TS = (os.path.abspath(f) for f in ("water.xyz", "ammonia.ideal-c3v.xyz", "methanol.xyz", "formic-acid-water.proton-transfer-ts.xyz"))
K = 627.5094740631
XH = ["-gfnff.rev_well_ionic_xh", "true"]
IH = ["-gfnff.rev_well_strength_ionic_h", "true"]
fails = 0

def sp(xyz, extra, grad=True):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", "0", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "1", "-no_bmt"] + extra + ["-dump_gradient", "g.txt"]
    subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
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

R = {"m_abs": sp(MEOH, []), "m_off": sp(MEOH, ["-gfnff.rev_well_ionic_xh", "false"]), "m_on": sp(MEOH, XH), "ts_on": sp(TS, XH),
     "n_xh": sp(NH3, XH, False), "n_ih": sp(NH3, IH, False), "w_xh": sp(W, XH, False), "w_ih": sp(W, IH, False),
     "w0_on": sp(W, XH + ["-gfnff.rev_well_strength_ionic", "0"], False), "w0_off": sp(W, ["-gfnff.rev_well_strength_ionic", "0"], False)}
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
E = {k: v[0] for k, v in R.items()}
check("rev_well_ionic_xh false == absent (energy, bitwise)", E["m_abs"] == E["m_off"], f"{E['m_abs']!r} vs {E['m_off']!r}")
check("rev_well_ionic_xh false == absent (gradient, bitwise)", R["m_abs"][1] == R["m_off"][1], "")
check("ammonia (no H-O): ionic_xh == ionic_h (energy, bitwise)", E["n_xh"] == E["n_ih"], f"{E['n_xh']!r} vs {E['n_ih']!r}")
dw = (E["w_xh"] - E["w_ih"]) * K
dmax = 2 * 8.0 * (3.44 - 2.20) ** 2
check(f"water: -{dmax:.2f} <= E(ionic_xh) - E(ionic_h) < 0 kcal/mol", -dmax - 1e-6 <= dw < 0.0, f"{dw:+.3f} kcal/mol")
check("rev_well_strength_ionic 0: switch on == off (energy, bitwise)", E["w0_on"] == E["w0_off"], f"{E['w0_on']!r} vs {E['w0_off']!r}")
for name, xyz, key in (("methanol", MEOH, "m_on"), ("formic acid-water PT TS", TS, "ts_on")):
    dev = fd(xyz, XH, R[key][1])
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
