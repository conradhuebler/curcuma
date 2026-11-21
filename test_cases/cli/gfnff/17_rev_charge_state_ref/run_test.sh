#!/bin/bash

# Test: revgfnff charge-state reference -gfnff.rev_charge_state_ref (opt-in, Nov 21, 2026)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 21, 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_CHARGE_STATE_REF.md
#
# Probe: F-...H2O of GMTKN55 AHB21 (structure 2).
#   1. switch absent == switch false (bitwise)
#   2. static (constant topology): E(on) - E(off) = c[-,F] = -0.405343 Eh (the charge sits on F-), within 1e-8 Eh
#   3. override a9=0: equal to off (bitwise; only F carries a weight here)
#   4. plain gfnff ignores the switch (bitwise)
#   5. react + react_frag_charge_ensemble + react_frag_proton_assign, proton moved onto the F...O line between both
#      (window active): the offset lies strictly between c[-,O] and c[-,F], and the FD gate of the assembled surface
#      passes (max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A, all 3N)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 17: revgfnff charge-state reference (rev_charge_state_ref)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
XYZ = os.path.abspath("ahb21-fluoride-water.xyz")
ON = ["-gfnff.rev_charge_state_ref", "true"]
REACT = ["-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true", "-gfnff.react_frag_proton_assign", "true"]
C_F, C_O = -0.405343, -0.118791
fails = 0

def sp(xyz, method, extra, verb=0):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", method, "-charge", "-1", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", str(verb), "-no_bmt", "-dump_gradient", "g.txt"] + extra
    r = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=300)
    out = None
    if os.path.exists(os.path.join(d, "g.txt")):
        txt = open(os.path.join(d, "g.txt")).read()
        me = re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt)
        G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
        mo = re.findall(r"charge_state_ref total: offset ([+-]?\d+\.\d+) Eh", re.sub(r"\x1b\[[0-9;]*m", "", r.stdout))
        out = (me.group(1) if me else None, G, float(mo[-1]) if mo else None)
    shutil.rmtree(d, ignore_errors=True)
    return out

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

E = {"def": sp(XYZ, "revgfnff", []), "off": sp(XYZ, "revgfnff", ["-gfnff.rev_charge_state_ref", "false"]),
     "on": sp(XYZ, "revgfnff", ON), "a9": sp(XYZ, "revgfnff", ON + ["-gfnff.rev_charge_state_ref_values", "a9=0"]),
     "g_def": sp(XYZ, "gfnff", []), "g_on": sp(XYZ, "gfnff", ON)}
if None in E.values() or any(v[0] is None for v in E.values()):
    check("all single points ran", False, str({k: (v[0] if v else None) for k, v in E.items()}))
    sys.exit(1)
check("switch absent == switch false (bitwise)", E["def"][0] == E["off"][0] and E["def"][1] == E["off"][1], f"{E['def'][0]} vs {E['off'][0]}")
dE = float(E["on"][0]) - float(E["off"][0])
check("static: E(on) - E(off) = c[-,F]", abs(dE - C_F) < 1e-8, f"{dE:+.10f} Eh")
check("static: gradient unchanged by the constant offset", max(abs(a - b) for a, b in zip(E["on"][1], E["off"][1])) < 1e-12, "")
check("override a9=0 == off (bitwise)", E["a9"][0] == E["off"][0], f"{E['a9'][0]}")
check("plain gfnff ignores the switch (bitwise)", E["g_def"][0] == E["g_on"][0] and E["g_def"][1] == E["g_on"][1], f"{E['g_def'][0]}")

# proton between F and O on the F...O line, r(O-H) = 1.21 A of 2.437 A (proton window active)
lines = open(XYZ).read().split("\n"); n = int(lines[0])
atoms = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[2:2 + n]]
F, O = atoms[0][1], atoms[1][1]
dFO = sum((a - b) ** 2 for a, b in zip(F, O)) ** 0.5
atoms[3] = (atoms[3][0], [O[c] + 1.21 * (F[c] - O[c]) / dFO for c in range(3)])
def write(geom):
    f = tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False)
    f.write(f"{n}\n\n" + "".join(f"{e} {c[0]:.12f} {c[1]:.12f} {c[2]:.12f}\n" for e, c in geom)); f.close()
    return f.name
p0 = write(atoms)
R0 = sp(p0, "revgfnff", ON + REACT, verb=2)
os.unlink(p0)
off = R0[2] if R0 else None
check("react proton window: offset strictly between c[-,O] and c[-,F]", off is not None and C_F + 1e-3 < off < C_O - 1e-3, f"{off}")
h = 1e-4
dev = 0.0
for k in range(n):
    for c in range(3):
        e = []
        for s in (1, -1):
            g = [(a, list(x)) for a, x in atoms]; g[k][1][c] += s * h
            p = write(g); e.append(float(sp(p, "revgfnff", ON + REACT)[0])); os.unlink(p)
        dev = max(dev, abs((e[0] - e[1]) / (2 * h) - R0[1][3 * k + c]))
check("FD gate, react + ensemble + proton + switch (max |g - g_fd| < 1e-5 Eh/A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
