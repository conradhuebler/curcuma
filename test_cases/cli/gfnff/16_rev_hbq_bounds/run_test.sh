#!/bin/bash

# Test: hb_qassist bounds of revgfnff, two independent opt-in switches (split of Nov 19, 2026)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 19, 2026) - AI-generated, machine-tested; human production testing pending
#
# -gfnff.hb_qassist_bounded (+ hb_qassist_rsat): radial factor saturated below r_sat (C1 continuation), no K bound.
# -gfnff.hb_qassist_kcap: K_t = min(K_t, kcap) (kcal/mol) at every distance, no saturation.
# Probe: F-...H2O of GMTKN55 AHB21 (structure 2, r(H...F) 1.375 A, F- topology charge -1.0, K = 12.8 kcal/mol).
#   1. switches absent == bounded false + kcap 0 (bitwise)
#   2. bounded with r_sat 1.25 A (below r = 1.375 A) == absent (bitwise): saturation acts only below r_sat
#   3. bounded (r_sat 1.5) raises E (measured Nov 19, 2026: +1.231 kcal/mol)
#   4. kcap 10.4 raises E (measured +4.458 kcal/mol); kcap 13 (above K = 12.8) == absent (bitwise)
#   5. both together raise E more than either alone (measured +5.458)
#   6. plain gfnff (hb_qassist off) ignores both (bitwise)
#   7. FD gate with both switches active (r_sat 3.0 A, kcap 8): max |g - g_fd| < 5e-5 Eh/A, h = 1e-3 A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 16: revgfnff hb_qassist bounds (saturation, K cap)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import os, re, subprocess, sys, tempfile, shutil
B = os.environ["CURCUMA"]
XYZ = os.path.abspath("ahb21-fluoride-water.xyz")
Q = -1
SAT = lambda r: ["-gfnff.hb_qassist_bounded", "true", "-gfnff.hb_qassist_rsat", r]
KC = lambda k: ["-gfnff.hb_qassist_kcap", k]
OFF = ["-gfnff.hb_qassist_bounded", "false", "-gfnff.hb_qassist_kcap", "0"]
EH2KCAL = 627.509474
fails = 0

def sp(xyz, method, extra, grad=False):
    d = tempfile.mkdtemp()
    shutil.copy(xyz, os.path.join(d, "s.xyz"))
    cmd = [B, "-sp", "s.xyz", "-method", method, "-charge", str(Q), "-gfnff.cache_topology", "false", "-threads", "1",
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

E = {"def": sp(XYZ, "revgfnff", []), "off": sp(XYZ, "revgfnff", OFF), "s125": sp(XYZ, "revgfnff", SAT("1.25")),
     "s15": sp(XYZ, "revgfnff", SAT("1.5")), "k104": sp(XYZ, "revgfnff", KC("10.4")), "k13": sp(XYZ, "revgfnff", KC("13")),
     "both": sp(XYZ, "revgfnff", SAT("1.5") + KC("10.4")),
     "g_def": sp(XYZ, "gfnff", []), "g_on": sp(XYZ, "gfnff", SAT("1.5") + KC("10.4"))}
if None in E.values():
    check("all single points ran", False, str(E))
    sys.exit(1)
d = lambda arm: (float(E[arm]) - float(E["def"])) * EH2KCAL
check("switches absent == bounded false + kcap 0 (bitwise)", E["def"] == E["off"], f"{E['def']} vs {E['off']}")
check("bounded, r_sat 1.25 A below r(H...F) 1.375 A: unchanged (bitwise)", E["def"] == E["s125"], f"{E['s125']}")
check("bounded alone (r_sat 1.5) raises E by 0.8 to 1.7 kcal/mol", 0.8 < d("s15") < 1.7, f"{d('s15'):+.3f}")
check("kcap 10.4 alone raises E by 3.5 to 5.5 kcal/mol", 3.5 < d("k104") < 5.5, f"{d('k104'):+.3f}")
check("kcap 13 above K = 12.8: unchanged (bitwise)", E["def"] == E["k13"], f"{E['k13']}")
check("both raise E more than either alone", d("both") > max(d("s15"), d("k104")) + 0.1, f"{d('both'):+.3f}")
check("plain gfnff ignores both switches (bitwise)", E["g_def"] == E["g_on"], f"{E['g_def']} vs {E['g_on']}")

# FD gate with both bounds active everywhere on the triple (r_sat 3.0 A > r, kcap 8 < K)
ON = SAT("3.0") + KC("8")
lines = open(XYZ).read().split("\n"); n = int(lines[0])
atoms = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[2:2 + n]]
def write(geom):
    f = tempfile.NamedTemporaryFile("w", suffix=".xyz", delete=False)
    f.write(f"{n}\n\n" + "".join(f"{e} {c[0]:.12f} {c[1]:.12f} {c[2]:.12f}\n" for e, c in geom)); f.close()
    return f.name
h = 1e-3
E0, G = sp(XYZ, "revgfnff", ON, grad=True)
dev = 0.0
for k in range(n):
    for c in range(3):
        e = []
        for s in (1, -1):
            g = [(a, list(x)) for a, x in atoms]; g[k][1][c] += s * h
            p = write(g); e.append(sp(p, "revgfnff", ON, grad=True)[0]); os.unlink(p)
        dev = max(dev, abs((e[0] - e[1]) / (2 * h) - G[3 * k + c]))
check("FD gate, r_sat 3.0 + kcap 8 (max |g - g_fd| < 5e-5 Eh/A)", dev < 5e-5, f"{dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
