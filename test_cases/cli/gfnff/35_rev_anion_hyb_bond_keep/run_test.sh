#!/bin/bash

# Test: rev_anion_hyb_bond_keep, V1 form of the anionic-site hybridisation rule that keeps the reference bond term (RWP-Q Q15)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026) - AI-generated, machine-tested; human production testing pending
# docs/REV_GFNFF_Q15_QUALITY_AND_BOND_KEEP_2026-12-21.md
#
# Structure: dimethylamide anion (library id dimethylamide.r2scan3c), q -1, static revgfnff. V1a = rev_anion_hyb_protonated true +
# rev_anion_hyb_elements N,P; V1k = V1a + rev_anion_hyb_bond_keep true.
#   1. switch off: bond_keep true without rev_anion_hyb_protonated == absent; V1a + bond_keep false == V1a (md5 energy + gradient);
#      methanide (library id methanide.r2scan3c, C not in N,P, so V1a does not fire; its pyramidal sp2 C is promoted to sp3 by the
#      later GEODEP rule): V1a + bond_keep == V1a (a non-fired atom keeps the final hybridisation in the bond term)
#   2. V1k: the rule fires at N (verbosity 3), the Bond term equals that of off (bond parameters see the old hyb), the Dihedral term
#      equals that of V1a (the other consumers see sp3), so E(V1k) differs from both
#   3. topology cache: a V1k run in a directory with a cached V1a topology gives the fresh V1k energy (cache key carries the switch)
#   4. FD gate of V1k: -dump_gradient against central differences (h = 1e-4 A, all 27 coordinates) < 1e-6 Eh/A

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 35: revgfnff rev_anion_hyb_bond_keep (anionic-site rule without the bond term)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" python3 - <<'PYEOF'
import hashlib, json, os, re, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]
BASE = ["-method", "revgfnff", "-charge", "-1", "-threads", "1", "-no_bmt"]
V1A = ["-gfnff.rev_anion_hyb_protonated", "true", "-gfnff.rev_anion_hyb_elements", "N,P"]
BK = ["-gfnff.rev_anion_hyb_bond_keep", "true"]
BKOFF = ["-gfnff.rev_anion_hyb_bond_keep", "false"]
NOCACHE = ["-gfnff.cache_topology", "false"]
STRIP = re.compile(r"\x1b\[[0-9;]*m")
XYZ = open("dimethylamide.r2scan3c.xyz").read()
fails = 0

def check(name, ok, detail):
    global fails
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)
    if not ok:
        fails += 1

def sp(extra, d=None, verbosity="0"):
    own = d is None
    d = d or tempfile.mkdtemp()
    open(f"{d}/s.xyz", "w").write(XYZ)
    p = subprocess.run([B, "-sp", "s.xyz", *BASE, *extra, "-verbosity", verbosity, "-dump_gradient", "g.txt"], cwd=d, capture_output=True, text=True, timeout=600)
    txt = open(f"{d}/g.txt").read() if os.path.exists(f"{d}/g.txt") else ""
    if own: shutil.rmtree(d, ignore_errors=True)
    if not txt: return {"E": None, "md5": f"FAIL rc={p.returncode}", "out": p.stdout + p.stderr, "G": None}
    G = [float(x) for x in "\n".join(l for l in txt.splitlines() if not l.startswith("#")).split()]
    E = float(re.search(r"# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh", txt).group(1))
    return {"E": E, "G": G, "md5": hashlib.md5(txt.encode()).hexdigest(), "out": STRIP.sub("", p.stdout)}

def term(out, name):
    m = re.search(r"^\[RESULT\]\s+" + re.escape(name) + r"\s+([-+]\d+\.\d+)", out, re.M)
    return float(m.group(1)) if m else None

# 1
h = [sp(NOCACHE + e)["md5"] for e in ([], BK)]
check("bond_keep without rev_anion_hyb_protonated == absent", h[0] == h[1] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))
h = [sp(NOCACHE + V1A + e)["md5"] for e in ([], BKOFF)]
check("V1a + bond_keep false == V1a", h[0] == h[1] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))

XYZ_DMA = XYZ
XYZ = open("methanide.r2scan3c.xyz").read()
h = [sp(NOCACHE + V1A + e)["md5"] for e in ([], BK)]
check("methanide (rule does not fire): V1a + bond_keep == V1a", h[0] == h[1] and not h[0].startswith("FAIL"), " ".join(x[:12] for x in h))
XYZ = XYZ_DMA

# 2
r = {k: sp(NOCACHE + e, verbosity="2") for k, e in (("off", []), ("V1a", V1A), ("V1k", V1A + BK))}
r3 = sp(NOCACHE + V1A + BK, verbosity="3")
fired = re.search(r"rev_anion_hyb_protonated: atom \d+ \(Z=7, \d+ neighbours\) hyb 2 -> 3", r3["out"] or "") is not None
bond = {k: term(v["out"], "Bond") for k, v in r.items()}
dih = {k: term(v["out"], "Dihedral") for k, v in r.items()}
ok = fired and None not in bond.values() and None not in dih.values() and bond["V1k"] == bond["off"] and bond["V1a"] != bond["off"] \
     and dih["V1k"] == dih["V1a"] and dih["V1a"] != dih["off"]
check("V1k: rule fires, Bond term = off, Dihedral term = V1a", ok, f"fired {fired}; Bond off/V1a/V1k {bond}; Dihedral {dih}")
E = {k: v["E"] for k, v in r.items()}
ok = None not in E.values() and E["V1k"] != E["off"] and E["V1k"] != E["V1a"]
check("V1k energy differs from off and V1a", ok, " ".join(f"{k} {v}" for k, v in E.items()))

# 3
d = tempfile.mkdtemp()
a = sp(V1A, d=d); b = sp(V1A + BK, d=d); shutil.rmtree(d, ignore_errors=True)
check("topology cache: V1k after a cached V1a run == fresh V1k", b["E"] is not None and abs(b["E"] - E["V1k"]) < 1e-12,
      f"cached {b['E']} fresh {E['V1k']} (V1a {a['E']})")

# 4
L = XYZ.splitlines(); n = int(L[0].split()[0]); SYM = [l.split()[0] for l in L[2:2 + n]]
X0 = [[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]
hstep = 1e-4; frames = []
for k in range(3 * n):
    for sg in (1, -1):
        Y = [list(x) for x in X0]; Y[k // 3][k % 3] += sg * hstep; frames.append(Y)
dd = tempfile.mkdtemp()
with open(f"{dd}/fd.xyz", "w") as f:
    for Y in frames: f.write(f"{n}\n\n" + "".join(f"{s} {x:.12f} {y:.12f} {z:.12f}\n" for s, (x, y, z) in zip(SYM, Y)))
subprocess.run([B, "-sp", "fd.xyz", *BASE, *NOCACHE, *V1A, *BK, "-verbosity", "0", "-batch", "true", "-batch_out", "fd.jsonl"], cwd=dd, capture_output=True, text=True, timeout=600)
Eb = {}
if os.path.exists(f"{dd}/fd.jsonl"):
    for line in open(f"{dd}/fd.jsonl"):
        x = json.loads(line); Eb[x["frame"]] = x.get("energy_eh")
shutil.rmtree(dd, ignore_errors=True)
G = r["V1k"]["G"]
if G is None or len(Eb) != 6 * n or None in Eb.values():
    check("FD gate V1k", False, f"{len(Eb)} of {6 * n} displaced energies")
else:
    dev = max(abs(G[k] - (Eb[2 * k] - Eb[2 * k + 1]) / (2 * hstep)) for k in range(3 * n))
    check("FD gate V1k (all coordinates, h = 1e-4 A)", dev < 1e-6, f"max |ana - FD| {dev:.2e} Eh/A")
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
