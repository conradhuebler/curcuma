#!/bin/bash

# Test: eeq_phase2_reg, smooth short-contact regularisation of the Phase-2 EEQ (revgfnff, opt-in)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 4, 2026) - AI-generated, machine-tested; human production testing pending
#
# Probe: H3O+ + H2O with one H3O+ proton and one water H collinear at r(H...H) 0.60 A (hydronium-water.hh0.60): the
# Phase-2 EEQ matrix is close to singular there (switch off: "EEQ Phase 2: implausible charges", fallback to Phase-1
# charges, measured Dec 4, 2026). The same pair at 1.00 A (hydronium-water.hh1.00) lies above the floor.
#   1. switch absent == eeq_phase2_reg false (bitwise), both structures
#   2. 1.00 A: switch on == off (bitwise, no pair below the floor)
#   3. 0.60 A, switch on: no implausible-charges fallback, regularisation energy reported and > 0
#   4. plain gfnff ignores the switch (bitwise) and says so
#   5. FD gate of the assembled surface at 0.60 A with the switch on: max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A
#      (measured 9.1e-8)

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 20: revgfnff eeq_phase2_reg (Phase-2 EEQ short-contact regularisation)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
POLE = os.path.abspath("hydronium-water.hh0.60.xyz")
FAR = os.path.abspath("hydronium-water.hh1.00.xyz")
ON = ["-gfnff.eeq_phase2_reg", "true"]
OFF = ["-gfnff.eeq_phase2_reg", "false"]
ANSI = re.compile(r"\x1b\[[0-9;]*m")
fails = 0

def sp(xyz, method, extra, grad=True):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", method, "-charge", "1", "-gfnff.cache_topology", "false", "-threads", "1",
           "-verbosity", "2", "-no_bmt"] + extra + (["-dump_gradient", "g.txt"] if grad else [])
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

R = {k: sp(*a) for k, a in {"p_def": (POLE, "revgfnff", []), "p_off": (POLE, "revgfnff", OFF), "p_on": (POLE, "revgfnff", ON),
                             "f_def": (FAR, "revgfnff", []), "f_off": (FAR, "revgfnff", OFF), "f_on": (FAR, "revgfnff", ON),
                             "g_def": (POLE, "gfnff", []), "g_on": (POLE, "gfnff", ON)}.items()}
if any(v[0] is None for v in R.values()):
    check("all single points ran", False, str({k: v[0] for k, v in R.items()}))
    sys.exit(1)
E = {k: v[0] for k, v in R.items()}
check("0.60 A: switch absent == false (bitwise)", E["p_def"] == E["p_off"], f"{E['p_def']!r} vs {E['p_off']!r}")
check("1.00 A: switch absent == false (bitwise)", E["f_def"] == E["f_off"], f"{E['f_def']!r} vs {E['f_off']!r}")
check("1.00 A: switch on == off (bitwise, above the floor)", E["f_on"] == E["f_off"], f"{E['f_on']!r} vs {E['f_off']!r}")
n_off = R["p_off"][2].count("implausible charges")
n_on = R["p_on"][2].count("implausible charges")
print(f"INFO 0.60 A, switch off: {n_off} implausible-charges line(s) (Dec 4, 2026: 2)")
check("0.60 A, switch on: no implausible-charges fallback", n_on == 0, f"{n_on} line(s)")
m = re.search(r"of which EEQ Phase-2 regularisation \(eeq_phase2_reg\):\s*(\S+) Eh", R["p_on"][2])
check("0.60 A, switch on: regularisation energy reported and > 0", bool(m) and float(m.group(1)) > 0.0,
      m.group(1) if m else "no line")
check("plain gfnff ignores the switch (bitwise)", E["g_def"] == E["g_on"], f"{E['g_def']!r} vs {E['g_on']!r}")
check("plain gfnff warns that the switch is ignored", "eeq_phase2_reg acts only with -method revgfnff" in R["g_on"][2], "")

# FD gate of the assembled surface, switch on, at the pole geometry
lines = open(POLE).read().split("\n"); n = int(lines[0])
atoms = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[2:2 + n]]
def write(geom):
    f = tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False)
    f.write(f"{n}\n\n" + "".join(f"{e} {c[0]:.12f} {c[1]:.12f} {c[2]:.12f}\n" for e, c in geom)); f.close()
    return f.name
h = 1e-4
G = R["p_on"][1]
dev = 0.0
for k in range(n):
    for c in range(3):
        e = []
        for s in (1, -1):
            g = [(a, list(x)) for a, x in atoms]; g[k][1][c] += s * h
            p = write(g); e.append(sp(p, "revgfnff", ON)[0]); os.unlink(p)
        dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
check("FD gate 0.60 A, switch on (max |g - g_fd| < 1e-5 Eh/A, h = 1e-4 A)", dev < 1e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
