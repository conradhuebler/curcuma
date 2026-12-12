#!/bin/bash

# Test: rev_well_tail_match_skip_h (RWP-Q Q17): the Q16 tail match without bonds to hydrogen
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q17_TAIL_MATCH_SKIP_H_2026-12-23.md
#
# Structure: dimethylamide anion (library id dimethylamide.r2scan3c), q -1, static revgfnff (preset b2). Two frames made in the script:
# CN = one methyl group translated rigidly along N->C to r(N-C) = 1.25 r_e; CH = one H of the other methyl moved along C->H to 1.35 r_e.
# Since RWP-Q Q23 (Dec 12, 2026, docs/REV_GFNFF_Q23_PRESET_SKIP_H_2026-12-12.md) preset b2 sets skip_h true; "b2old" below is
# b2 with the explicit -gfnff.rev_well_tail_match_skip_h false (= b2 of Dec 6 - Dec 12, 2026).
#   1. preset: absent == skip_h true (md5 energy + gradient, both frames); skip_h + rev_well_tail_match true == skip_h alone
#   2. heavy bond: at CN, Xh == X (1e-10 Eh) and Xh above b2old by >= 8 kcal/mol
#   3. bond to H: at CH, X differs from b2old by >= 0.1 kcal/mol, Xh == b2old (1e-10 Eh)
#   4. FD gate (all 27 coordinates, h = 1e-4 A) < 1e-6 Eh/A for Xh at CN and at CH

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 37: revgfnff rev_well_tail_match_skip_h"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, json, math, os, re, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]
K = 627.5094740631
BASE = ["-method", "revgfnff", "-charge", "-1", "-threads", "1", "-no_bmt", "-gfnff.cache_topology", "false"]
X = ["-gfnff.rev_well_tail_match", "true", "-gfnff.rev_well_tail_match_skip_h", "false"]   # Q16 switch alone (preset b2 sets skip_h)
XH = ["-gfnff.rev_well_tail_match_skip_h", "true"]
XHOFF = ["-gfnff.rev_well_tail_match_skip_h", "false"]
L = open("dimethylamide.r2scan3c.xyz").read().splitlines(); n = int(L[0].split()[0])
SYM = [l.split()[0] for l in L[2:2 + n]]; X0 = [[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]
fails = 0

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def xyz(Y): return f"{n}\n\n" + "".join(f"{s} {a:.12f} {b:.12f} {c:.12f}\n" for s, (a, b, c) in zip(SYM, Y))
def dist(a, b): return math.sqrt(sum((a[k] - b[k]) ** 2 for k in range(3)))

iN = SYM.index("N")
Cs = sorted((i for i, s in enumerate(SYM) if s == "C"), key=lambda i: dist(X0[i], X0[iN]))
iC, iC2 = Cs[0], Cs[1]
Hs = sorted((i for i, s in enumerate(SYM) if s == "H"), key=lambda i: dist(X0[i], X0[iC]))[:3]
re_ = dist(X0[iN], X0[iC]); u = [(X0[iC][k] - X0[iN][k]) / re_ for k in range(3)]
XCN = [list(x) for x in X0]
for i in [iC] + Hs:
    for k in range(3): XCN[i][k] += 0.25 * re_ * u[k]
iH = min((i for i, s in enumerate(SYM) if s == "H"), key=lambda i: dist(X0[i], X0[iC2]))
rh = dist(X0[iC2], X0[iH]); v = [(X0[iH][k] - X0[iC2][k]) / rh for k in range(3)]
XCH = [list(x) for x in X0]
for k in range(3): XCH[iH][k] += 0.35 * rh * v[k]

def sp(extra, Y):
    d = tempfile.mkdtemp()
    open(f"{d}/s.xyz", "w").write(xyz(Y))
    p = subprocess.run([B, "-sp", "s.xyz", *BASE, *extra, "-verbosity", "0", "-dump_gradient", "g.txt"], cwd=d, capture_output=True, text=True, timeout=600)
    txt = open(f"{d}/g.txt").read() if os.path.exists(f"{d}/g.txt") else ""
    shutil.rmtree(d, ignore_errors=True)
    if not txt: return {"E": None, "md5": f"FAIL rc={p.returncode}", "G": None}
    G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
    E = float(re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt).group(1))
    return {"E": E, "G": G, "md5": hashlib.md5(txt.encode()).hexdigest()}

def fd(extra, Y, G, name, hstep=1e-4):
    frames = []
    for k in range(3 * n):
        for sg in (1, -1):
            Z = [list(x) for x in Y]; Z[k // 3][k % 3] += sg * hstep; frames.append(Z)
    dd = tempfile.mkdtemp()
    open(f"{dd}/fd.xyz", "w").write("".join(xyz(Z) for Z in frames))
    subprocess.run([B, "-sp", "fd.xyz", *BASE, *extra, "-verbosity", "0", "-batch", "true", "-batch_out", "fd.jsonl"], cwd=dd, capture_output=True, text=True, timeout=600)
    Eb = {}
    if os.path.exists(f"{dd}/fd.jsonl"):
        for line in open(f"{dd}/fd.jsonl"):
            x = json.loads(line); Eb[x["frame"]] = x.get("energy_eh")
    shutil.rmtree(dd, ignore_errors=True)
    if G is None or len(Eb) != 6 * n or None in Eb.values():
        check(name, False, f"{len(Eb)} of {6 * n} displaced energies"); return
    dev = max(abs(G[k] - (Eb[2 * k] - Eb[2 * k + 1]) / (2 * hstep)) for k in range(3 * n))
    check(name + " (all coordinates, h = 1e-4 A)", dev < 1e-6, f"max |ana - FD| {dev:.2e} Eh/A")

R = {(f, a): sp(e, Y) for f, Y in (("CN", XCN), ("CH", XCH)) for a, e in (("b2", []), ("off", XHOFF), ("X", X), ("Xh", XH), ("XXh", ["-gfnff.rev_well_tail_match", "true"] + XH))}
for f in ("CN", "CH"):
    h = [R[(f, a)]["md5"] for a in ("b2", "Xh")]
    check(f"preset b2 sets skip_h: absent == skip_h true ({f})", h[0] == h[1] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))
    h = [R[(f, a)]["md5"] for a in ("Xh", "XXh")]
    check(f"skip_h + tail_match true == skip_h ({f})", h[0] == h[1] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))
E = {k: r["E"] for k, r in R.items()}
if None in E.values():
    check("all single points ran", False, str(E))
else:
    check("heavy bond: Xh == X at CN", abs(E[("CN", "Xh")] - E[("CN", "X")]) < 1e-10, f"X {E[('CN', 'X')]} Xh {E[('CN', 'Xh')]}")
    d = (E[("CN", "Xh")] - E[("CN", "off")]) * K
    check("heavy bond: Xh above b2old by >= 8 kcal/mol at CN", d >= 8.0, f"{d:.2f} kcal/mol")
    d = (E[("CH", "X")] - E[("CH", "off")]) * K
    check("bond to H: X differs from b2old at CH", abs(d) >= 0.1, f"{d:.3f} kcal/mol")
    check("bond to H: Xh == b2old at CH", abs(E[("CH", "Xh")] - E[("CH", "off")]) < 1e-10, f"b2old {E[('CH', 'off')]} Xh {E[('CH', 'Xh')]}")
fd(XH, XCN, R[("CN", "Xh")]["G"], "FD gate Xh at CN")
fd(XH, XCH, R[("CH", "Xh")]["G"], "FD gate Xh at CH")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
