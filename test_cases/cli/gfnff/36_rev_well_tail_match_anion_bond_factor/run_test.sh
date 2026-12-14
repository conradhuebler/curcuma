#!/bin/bash

# Test: the Q16 tail match (way 1, through rev_well_tail_match_skip_h) and rev_anion_bond_factor (Q16 way 2), RWP-Q Q16
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q16_STRETCH_TAIL_AND_ANION_BOND_FACTOR_2026-12-22.md
#
# Since RWP-Q Q23 (Dec 12, 2026) preset b2 sets rev_well_tail_match_skip_h true, so every run carries
# -gfnff.rev_well_tail_match_skip_h false (= b2 of Dec 6 - Dec 12, 2026; "b2" below means that state) and the tail match is switched on
# with skip_h true ("X"). The Q16 switch rev_well_tail_match (all bonds) was removed on Dec 14, 2026; on both frames here it gave
# energy and gradient md5-identical to skip_h true (the stretched N-C bond has no H end, every C-H bond is below the switch begin):
# minimum -2.410842483367 Eh, 1.25 r_e -2.360699732726 Eh, rise 31.4651 kcal/mol for both (binary of 48919c52).
# Structure: dimethylamide anion (library id dimethylamide.r2scan3c), q -1, static revgfnff (preset b2). The stretched frame is made in the
# script: one methyl group translated rigidly along N->C so that r(N-C) = 1.25 r_e (no stored geometry).
#   1. switches off: rev_anion_bond_factor without rev_anion_hyb_protonated == absent; V1a +
#      rev_anion_bond_factor N:1.0,P:1.0 == V1a (md5 energy + gradient)
#   2. tail_match: at the r2SCAN-3c minimum (every bond below the switch begin) the energy is unchanged (1e-10 Eh); at 1.25 r_e the
#      rise E(1.25) - E(1.00) grows (b2 16.3 -> 31.5 kcal/mol on the Q16 rigid curve; gate: + 8 kcal/mol at least)
#   3. rev_anion_bond_factor: the rule fires at N; Bond term ordered E_bond(N:1.2896) < E_bond(N:1.15) < E_bond(V1a); refused with
#      rev_anion_hyb_bond_keep and outside [1.0, 1.2896]; a run after a cached V1a topology gives the fresh energy
#   4. FD gate (all 27 coordinates, h = 1e-4 A) < 1e-6 Eh/A: tail_match at 1.25 r_e, and V1a + N:1.15 at the minimum

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 36: revgfnff Q16 tail match (via skip_h) and rev_anion_bond_factor"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, json, math, os, re, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]
K = 627.5094740631
BASE = ["-method", "revgfnff", "-charge", "-1", "-threads", "1", "-no_bmt",
        "-gfnff.rev_well_tail_match_skip_h", "false"]   # b2 of Dec 6 - Dec 12, 2026 (preset b2 sets skip_h since Q23)
V1A = ["-gfnff.rev_anion_hyb_protonated", "true", "-gfnff.rev_anion_hyb_elements", "N,P"]
X = ["-gfnff.rev_well_tail_match_skip_h", "true"]   # Q16 tail match on the bonds without an H end (wins over BASE)
NOCACHE = ["-gfnff.cache_topology", "false"]
fac = lambda v: ["-gfnff.rev_anion_bond_factor", v]
STRIP = re.compile(r"\x1b\[[0-9;]*m")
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

# stretched frame: N and the C bonded to it with its three H atoms (the H closest to that C)
iN = SYM.index("N"); iC = min((i for i, s in enumerate(SYM) if s == "C"), key=lambda i: dist(X0[i], X0[iN]))
Hs = sorted((i for i, s in enumerate(SYM) if s == "H"), key=lambda i: dist(X0[i], X0[iC]))[:3]
re_ = dist(X0[iN], X0[iC]); u = [(X0[iC][k] - X0[iN][k]) / re_ for k in range(3)]
X25 = [list(x) for x in X0]
for i in [iC] + Hs:
    for k in range(3): X25[i][k] += 0.25 * re_ * u[k]

def sp(extra, Y=X0, d=None, verbosity="0"):
    own = d is None
    d = d or tempfile.mkdtemp()
    open(f"{d}/s.xyz", "w").write(xyz(Y))
    p = subprocess.run([B, "-sp", "s.xyz", *BASE, *extra, "-verbosity", verbosity, "-dump_gradient", "g.txt"], cwd=d, capture_output=True, text=True, timeout=600)
    txt = open(f"{d}/g.txt").read() if os.path.exists(f"{d}/g.txt") else ""
    if own: shutil.rmtree(d, ignore_errors=True)
    if not txt: return {"E": None, "md5": f"FAIL rc={p.returncode}", "out": p.stdout + p.stderr, "G": None, "rc": p.returncode}
    G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
    E = float(re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt).group(1))
    return {"E": E, "G": G, "md5": hashlib.md5(txt.encode()).hexdigest(), "out": STRIP.sub("", p.stdout), "rc": p.returncode}

def term(out, name):
    m = re.search(r"^\[RESULT\]\s+" + re.escape(name) + r"\s+([-+]\d+\.\d+)", out, re.M)
    return float(m.group(1)) if m else None

def fd(extra, Y, G, name, hstep=1e-4):
    frames = []
    for k in range(3 * n):
        for sg in (1, -1):
            Z = [list(x) for x in Y]; Z[k // 3][k % 3] += sg * hstep; frames.append(Z)
    dd = tempfile.mkdtemp()
    open(f"{dd}/fd.xyz", "w").write("".join(xyz(Z) for Z in frames))
    subprocess.run([B, "-sp", "fd.xyz", *BASE, *NOCACHE, *extra, "-verbosity", "0", "-batch", "true", "-batch_out", "fd.jsonl"], cwd=dd, capture_output=True, text=True, timeout=600)
    Eb = {}
    if os.path.exists(f"{dd}/fd.jsonl"):
        for line in open(f"{dd}/fd.jsonl"):
            x = json.loads(line); Eb[x["frame"]] = x.get("energy_eh")
    shutil.rmtree(dd, ignore_errors=True)
    if G is None or len(Eb) != 6 * n or None in Eb.values():
        check(name, False, f"{len(Eb)} of {6 * n} displaced energies"); return
    dev = max(abs(G[k] - (Eb[2 * k] - Eb[2 * k + 1]) / (2 * hstep)) for k in range(3 * n))
    check(name + " (all coordinates, h = 1e-4 A)", dev < 1e-6, f"max |ana - FD| {dev:.2e} Eh/A")

# 1
h = [sp(NOCACHE + e, Y=X25)["md5"] for e in ([], fac("N:1.2896,P:1.2896"))]
check("absent == bond factor without the rule (stretched frame)", h[0] == h[1] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))
h = [sp(NOCACHE + V1A + e)["md5"] for e in ([], fac("N:1.0,P:1.0"))]
check("V1a + rev_anion_bond_factor N:1.0,P:1.0 == V1a", h[0] == h[1] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))

# 2
e0 = {k: sp(NOCACHE + e)["E"] for k, e in (("b2", []), ("X", X))}
e25 = {k: sp(NOCACHE + e, Y=X25)["E"] for k, e in (("b2", []), ("X", X))}
ok = None not in e0.values() and None not in e25.values() and abs(e0["X"] - e0["b2"]) < 1e-10
check("tail_match: minimum unchanged", ok, f"b2 {e0['b2']} X {e0['X']}")
if ok:
    rb, rx = (e25["b2"] - e0["b2"]) * K, (e25["X"] - e0["X"]) * K
    check("tail_match: rise to 1.25 r_e grows by >= 8 kcal/mol", rx >= rb + 8.0, f"rise b2 {rb:.2f}, X {rx:.2f} kcal/mol")

# 3
r3 = sp(NOCACHE + V1A + fac("N:1.15"), verbosity="3")
fired = re.search(r"rev_anion_hyb_protonated: atom \d+ \(Z=7, \d+ neighbours\) hyb 2 -> 3", r3["out"] or "") is not None
bd = {v: term(sp(NOCACHE + V1A + fac(f"N:{v}"), verbosity="2")["out"], "Bond") for v in ("1.0", "1.15", "1.2896")}
ok = fired and None not in bd.values() and bd["1.2896"] < bd["1.15"] < bd["1.0"]
check("bond factor: rule fires, Bond term ordered", ok, f"fired {fired}; Bond {bd}")
rr = sp(NOCACHE + V1A + fac("N:1.15") + ["-gfnff.rev_anion_hyb_bond_keep", "true"])
check("refused with rev_anion_hyb_bond_keep", rr["E"] is None and rr["rc"] != 0, f"rc {rr['rc']}")
rr = sp(NOCACHE + V1A + fac("N:1.4"))
check("refused outside [1.0, 1.2896]", rr["E"] is None and rr["rc"] != 0, f"rc {rr['rc']}")
d = tempfile.mkdtemp()
a = sp(V1A, d=d); b = sp(V1A + fac("N:1.15"), d=d); shutil.rmtree(d, ignore_errors=True)
fresh = sp(NOCACHE + V1A + fac("N:1.15"))
check("topology cache: factor run after a cached V1a run == fresh", b["E"] is not None and fresh["E"] is not None and abs(b["E"] - fresh["E"]) < 1e-12,
      f"cached {b['E']} fresh {fresh['E']} (V1a {a['E']})")

# 4
fd(X, X25, sp(NOCACHE + X, Y=X25)["G"], "FD gate tail_match at 1.25 r_e")
fd(V1A + fac("N:1.15"), X0, fresh["G"], "FD gate V1a + N:1.15 at the minimum")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
