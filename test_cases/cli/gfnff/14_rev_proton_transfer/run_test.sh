#!/bin/bash
# Dec 1, 2026: pinned to -gfnff.rev_preset b0 (preset of 7160a2e3); this test checks single switches and values recorded on that basis

# Test: revgfnff proton-transfer prototypes P1 (-gfnff.rev_share_h_first), P2 (-gfnff.rev_share_halonium_rule),
#       P3 (-gfnff.rev_x_bridge_share), all opt-in
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probes (GMTKN55): hf3-ts.px13 = cyclic (HF)3 proton-transfer TS (every H and F 2-coordinate, q 0) and
# c2h2f4-h-bridged.parel = F-H-F bridged protonated C2H2F4 (q +1). Measured Nov 18, 2026 (revgfnff):
#   hf3-ts: P1 lowers E by 61.6 kcal/mol (F counts its bridging H by f_H = 1/2, no spectator scaling),
#           P3 by 141.4 (bridging F keeps single-bond strength), P2 has no effect (neutral);
#   c2h2f4: P2 lowers E by 113.6 (F with 2 partners in a cation keeps both bonds), P3 by 126.7.
#   1. switches absent == all three false (bitwise), both probes
#   2. the lowerings above with half the measured value as threshold; P2 bitwise on the neutral TS
#   3. FD gate of the assembled gradient with all three on (hf3-ts, central differences, h = 1e-3 A, all 3N)
#   4. plain gfnff ignores all three switches (bitwise)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 14: revgfnff proton-transfer prototypes P1-P3"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
TS = os.path.abspath("hf3-ts.px13.xyz")
CAT = os.path.abspath("c2h2f4-h-bridged.parel.xyz")
P1 = ["-gfnff.rev_share_h_first", "true"]
P2 = ["-gfnff.rev_share_halonium_rule", "true"]
P3 = ["-gfnff.rev_x_bridge_share", "true"]
OFF = ["-gfnff.rev_share_h_first", "false", "-gfnff.rev_share_halonium_rule", "false", "-gfnff.rev_x_bridge_share", "false"]
EH2KCAL = 627.509474
fails = 0

def sp(xyz, q, method, extra, grad=False):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", method, "-gfnff.rev_preset", "b0", "-charge", str(q), "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "0", "-no_bmt"] + extra + (["-dump_gradient", "g.txt"] if grad else [])
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    m = re.search(r"Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh", r.stdout)
    out = m.group(1) if m else None
    if grad and os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
        out = (float(me.group(1)) if me else None, G)
    shutil.rmtree(d, ignore_errors=True)
    return out

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

E = {}
for tag, xyz, q in (("ts", TS, 0), ("cat", CAT, 1)):
    for arm, ex in (("def", []), ("off", OFF), ("p1", P1), ("p2", P2), ("p3", P3)):
        E[(tag, arm)] = sp(xyz, q, "revgfnff", ex)
    E[(tag, "g_def")] = sp(xyz, q, "gfnff", [])
    E[(tag, "g_on")] = sp(xyz, q, "gfnff", P1 + P2 + P3)
if None in E.values():
    check("all single points ran", False, str(E))
    sys.exit(1)
d = lambda tag, arm: (float(E[(tag, "def")]) - float(E[(tag, arm)])) * EH2KCAL
for tag in ("ts", "cat"):
    check(f"{tag}: switches absent == all false (bitwise)", E[(tag, "def")] == E[(tag, "off")], f"{E[(tag, 'def')]} vs {E[(tag, 'off')]}")
    check(f"{tag}: plain gfnff ignores P1-P3 (bitwise)", E[(tag, "g_def")] == E[(tag, "g_on")], f"{E[(tag, 'g_def')]} vs {E[(tag, 'g_on')]}")
check("ts: P1 lowers E by > 30 kcal/mol", d("ts", "p1") > 30.0, f"{d('ts', 'p1'):.2f}")
check("ts: P3 lowers E by > 70 kcal/mol", d("ts", "p3") > 70.0, f"{d('ts', 'p3'):.2f}")
check("ts: P2 no effect on the neutral TS (bitwise)", E[("ts", "def")] == E[("ts", "p2")], f"{E[('ts', 'p2')]}")
check("cat: P2 lowers E by > 55 kcal/mol", d("cat", "p2") > 55.0, f"{d('cat', 'p2'):.2f}")
check("cat: P3 lowers E by > 60 kcal/mol", d("cat", "p3") > 60.0, f"{d('cat', 'p3'):.2f}")

# FD gate, hf3-ts with P1 + P2 + P3
lines = open(TS).read().split("\n"); n = int(lines[0])
atoms = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[2:2 + n]]
def write(geom):
    f = tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False)
    f.write(f"{n}\n\n" + "".join(f"{e} {c[0]:.12f} {c[1]:.12f} {c[2]:.12f}\n" for e, c in geom)); f.close()
    return f.name
h = 1e-3
E0, G = sp(TS, 0, "revgfnff", P1 + P2 + P3, grad=True)
dev = 0.0
for k in range(n):
    for c in range(3):
        e = []
        for s in (1, -1):
            g = [(a, list(x)) for a, x in atoms]; g[k][1][c] += s * h
            p = write(g); e.append(sp(p, 0, "revgfnff", P1 + P2 + P3, grad=True)[0]); os.unlink(p)
        dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
check("ts: FD gate P1-P3 (max |g - g_fd| < 5e-5 Eh/A)", dev < 5e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
