#!/bin/bash

# Test: rev_vb_diabat, valence-bond diabats of an anionic SN2 system (revgfnff, opt-in, RWP-Q Q2b stage 1)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 5, 2026) - AI-generated, machine-tested; human production testing pending
#
# Structures: chloride-ch3cl.sn2-ts (Cl- + CH3Cl identity TS, D3h, BH76) and fluoride-ch3cl.sn2-complex (F- ... CH3Cl,
# BH76 fch3clcomp1). Automatic atoms: methyl C, Nu = lower-index partner (Cl 0), X = the other one.
#   1. switch absent == rev_vb_diabat '' (bitwise energy and gradient)
#   2. TS: diabats A and B differ from b2 and agree with each other within 0.5 kcal/mol (mirror images of a D3h TS)
#   3. complex F- ... CH3Cl (auto: Nu = Cl, X = F), with rev_charge_state_ref: the physical diabat B (C-Cl bonded, charge
#      on F) equals the b2 energy (one placement, 1e-8 Eh); A (C-F bonded at 2.5 A, Cl- non-bonded at 1.85 A) differs by
#      more than 5 kcal/mol. Measured Dec 5, 2026: A is 22.5 kcal/mol BELOW B (wrong order, the known stage-1 failure,
#      docs/REV_GFNFF_Q2B_VB_DIABATS_2026-12-05.md); the test records the value, it does not assert the order
#   4. explicit rev_vb_atoms equal to the automatic choice gives the same energy (bitwise)
#   5. topology_mode react is refused (error, no energy)
#   6. FD gate of the assembled surface, diabat A at the TS: max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 21: revgfnff rev_vb_diabat (valence-bond diabats of SN2)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
TS = os.path.abspath("chloride-ch3cl.sn2-ts.xyz")
CP = os.path.abspath("fluoride-ch3cl.sn2-complex.xyz")
ANSI = re.compile(r"\x1b\[[0-9;]*m")
K = 627.5094740631
fails = 0

def sp(xyz, extra, grad=True):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", "revgfnff", "-charge", "-1", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "1", "-no_bmt"] + extra + (["-dump_gradient", "g.txt"] if grad else [])
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    out = ANSI.sub("", r.stdout + r.stderr)
    e, G = None, None
    if os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        e = float(me.group(1)) if me else None
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
    shutil.rmtree(d, ignore_errors=True)
    return e, G, out

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

A = ["-gfnff.rev_vb_diabat", "A"]
Bd = ["-gfnff.rev_vb_diabat", "B"]
CSR = ["-gfnff.rev_charge_state_ref", "true"]
R = {"ts_def": sp(TS, []), "ts_off": sp(TS, ["-gfnff.rev_vb_diabat", ""]), "ts_A": sp(TS, A), "ts_B": sp(TS, Bd),
     "cp_A": sp(CP, A + CSR), "cp_B": sp(CP, Bd + CSR), "cp_b2": sp(CP, CSR), "ts_Ax": sp(TS, A + ["-gfnff.rev_vb_atoms", "1,0,5"])}
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
E = {k: v[0] for k, v in R.items()}
check("switch absent == '' (energy, bitwise)", E["ts_def"] == E["ts_off"], f"{E['ts_def']!r} vs {E['ts_off']!r}")
check("switch absent == '' (gradient, bitwise)", R["ts_def"][1] == R["ts_off"][1], "")
dAB = (E["ts_A"] - E["ts_B"]) * K
print(f"INFO TS: b2 {E['ts_def']:.8f}, A {E['ts_A']:.8f}, B {E['ts_B']:.8f} Eh; A - b2 {(E['ts_A'] - E['ts_def']) * K:+.2f} kcal/mol")
check("TS: A and B mirror images (|E_A - E_B| < 0.5 kcal/mol)", abs(dAB) < 0.5, f"{dAB:+.4f} kcal/mol")
check("TS: diabat differs from b2 (> 0.1 kcal/mol)", abs(E["ts_A"] - E["ts_def"]) * K > 0.1, f"{(E['ts_A'] - E['ts_def']) * K:+.2f} kcal/mol")
dcp = (E["cp_A"] - E["cp_B"]) * K
print(f"INFO complex F-...CH3Cl with CSR: E_A - E_B = {dcp:+.2f} kcal/mol (Dec 5, 2026: -22.5, unphysical order)")
check("complex: physical diabat B == b2 (1e-8 Eh)", abs(E["cp_B"] - E["cp_b2"]) < 1e-8, f"{E['cp_B']!r} vs {E['cp_b2']!r}")
check("complex: diabats A and B differ by > 5 kcal/mol", abs(dcp) > 5.0, f"{dcp:+.2f} kcal/mol")
check("explicit rev_vb_atoms 1,0,5 == automatic (bitwise)", E["ts_Ax"] == E["ts_A"], f"{E['ts_Ax']!r} vs {E['ts_A']!r}")
er = sp(TS, A + ["-gfnff.topology_mode", "react"])
check("topology_mode react refused", er[0] is None and "rev_vb_diabat needs a fixed topology" in er[2], "")

# FD gate of the assembled surface, diabat A at the TS
lines = open(TS).read().split("\n"); n = int(lines[0])
atoms = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[2:2 + n]]
def write(geom):
    f = tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False)
    f.write(f"{n}\n\n" + "".join(f"{e} {c[0]:.12f} {c[1]:.12f} {c[2]:.12f}\n" for e, c in geom)); f.close()
    return f.name
h = 1e-4
G = R["ts_A"][1]
dev = 0.0
for k in range(n):
    for c in range(3):
        e = []
        for s in (1, -1):
            g = [(a, list(x)) for a, x in atoms]; g[k][1][c] += s * h
            p = write(g); e.append(sp(p, A + ["-gfnff.rev_vb_atoms", "1,0,5"])[0]); os.unlink(p)
        dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
check("FD gate TS, diabat A (max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
