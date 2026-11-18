#!/bin/bash

# Test: external atomic charges for UFF / QMDFF (-charge_source file, docs/EXTERNAL_CHARGES.md "QMDFF/UFF")
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
#   1. PAIR LIST (ForceFieldGenerator::setNCI fix) - water dimer, O -0.8 / H +0.4: the exported electrostatic
#                pair list has as many pairs as the vdW list (9 intermolecular pairs). Before the fix every
#                pair with a negative atom was dropped (4 pairs, H-H only): this check failed.
#   2. VALUE   - the Coulomb term equals sum q_i q_j / r_ij (r in Bohr) over the 9 intermolecular pairs (< 1e-10 Eh),
#                for uff and qmdff; without the switch it is 0 and the energy unchanged
#   3. EFFECT  - caffeine, charges +-0.05 e (sum kept): only the Coulomb term moves
#   4. FD      - water dimer, uff: analytic gradient = central difference of batch -sp energies (h = 1e-3 A, all 3N)
#   5. ERRORS  - wrong length, wrong sum, missing file, unknown charge_source, charge_scope phase1, cg: exit code 1

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="forcefield - 01: external atomic charges (uff, qmdff)"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" STRUCT="$SCRIPT_DIR" python3 - <<'PYEOF'
import json, os, random, re, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]; S = os.environ["STRUCT"]
A2B = 1.0 / 0.529177210903
fails = 0

def check(name, ok, msg):
    global fails
    print(("PASS " if ok else "FAIL ") + f"{name}: {msg}")
    if not ok: fails += 1

def run(args, d):
    p = subprocess.run([B] + args, cwd=d, capture_output=True, text=True, timeout=600)
    return p.returncode, p.stdout + p.stderr

def grad(path):
    g = []
    for ln in open(path):
        if not ln.startswith("#") and ln.strip(): g.append([float(x) for x in ln.split()])
    return g

def xyz(path):
    L = open(path).read().splitlines(); n = int(L[0])
    return [[t.split()[0]] + [float(v) for v in t.split()[1:4]] for t in L[2:2 + n]]

BASE = lambda m: ["-method", m, "-threads", "1", "-no_bmt", "-verbosity", "1"]
EXT = lambda f: ["-charge_source", "file", "-charge_file", f]

def terms(d, m, extra):
    if os.path.exists(os.path.join(d, "o.jsonl")): os.remove(os.path.join(d, "o.jsonl"))
    rc, out = run(["-sp", "mol.xyz", "-batch", "true", "-batch_out", "o.jsonl"] + BASE(m) + extra, d)
    if rc != 0 or not os.path.exists(os.path.join(d, "o.jsonl")): return None, out
    return json.loads(open(os.path.join(d, "o.jsonl")).readline()), out

# 1./2. water dimer
d = tempfile.mkdtemp(); shutil.copy(os.path.join(S, "water-dimer.roo2.8.xyz"), os.path.join(d, "mol.xyz"))
geo = xyz(os.path.join(d, "mol.xyz"))
q = [-0.8 if a[0] == "O" else 0.4 for a in geo]
with open(os.path.join(d, "q.txt"), "w") as f:
    f.write("index element q\n" + "".join(f"{i + 1} {a[0]} {qi}\n" for i, (a, qi) in enumerate(zip(geo, q))))
rc, out = run(["-sp", "mol.xyz", "-method", "uff", "-threads", "1", "-no_bmt", "-verbosity", "2"] + EXT("q.txt"), d)
m_e = re.findall(r"(\d+) electrostatic pairs", out); m_v = re.findall(r"(\d+) van der Waals pairs", out)
ne = int(m_e[-1]) if m_e else 0; nv = int(m_v[-1]) if m_v else -1
check("pair list with negative charges", rc == 0 and ne == nv == 9, f"electrostatic {ne}, vdW {nv} (expected 9 and 9)")
ref = 0.0
for i in range(3):
    for j in range(3, 6):
        r = sum((geo[i][k + 1] - geo[j][k + 1]) ** 2 for k in range(3)) ** 0.5 * A2B
        ref += q[i] * q[j] / r
for m in ("uff", "qmdff"):
    t0, _ = terms(d, m, [])
    t1, out = terms(d, m, EXT("q.txt"))
    if t0 is None or t1 is None:
        check(f"Coulomb value {m}", False, "run failed"); continue
    moved = [k for k in t0["terms"] if abs(t1["terms"][k] - t0["terms"][k]) > 1e-12]
    dE = t1["energy_eh"] - t0["energy_eh"]
    check(f"Coulomb value {m}", abs(t1["terms"]["Coulomb"] - ref) < 1e-10 and abs(dE - ref) < 1e-10
          and moved == ["Coulomb"] and t0["terms"]["Coulomb"] == 0.0,
          f"E_C = {t1['terms']['Coulomb']:.12f}, reference {ref:.12f} Eh, dE_total = {dE:.12f}, terms moved {moved}")

# 4. FD on the water dimer (uff)
h = 1e-3; frames = []
for a in range(len(geo)):
    for c in range(3):
        for s in (1, -1):
            g = [list(x) for x in geo]; g[a][1 + c] += s * h; frames.append(g)
with open(os.path.join(d, "fd.xyz"), "w") as f:
    for fr in frames:
        f.write(f"{len(fr)}\n\n" + "".join(f"{x[0]} {x[1]:.12f} {x[2]:.12f} {x[3]:.12f}\n" for x in fr))
# The UFF gradient of water itself fails this FD check by 4.7e-2 Eh/A (pre-existing, also in the build before the
# switch, reported in docs/EXTERNAL_CHARGES.md); the gate therefore checks the charge-induced part: the gradient
# difference with/without charges against the central difference of the energy difference.
run(["-sp", "mol.xyz"] + BASE("uff") + EXT("q.txt") + ["-dump_gradient", "ga.txt"], d)
run(["-sp", "mol.xyz"] + BASE("uff") + ["-dump_gradient", "g0.txt"], d)
run(["-sp", "fd.xyz", "-batch", "true", "-batch_out", "fd.jsonl", "-batch_reuse_topology", "true"] + BASE("uff") + EXT("q.txt"), d)
run(["-sp", "fd.xyz", "-batch", "true", "-batch_out", "fd0.jsonl", "-batch_reuse_topology", "true"] + BASE("uff"), d)
try:
    ga = grad(os.path.join(d, "ga.txt")); g0 = grad(os.path.join(d, "g0.txt"))
    recs = [json.loads(l) for l in open(os.path.join(d, "fd.jsonl"))]
    rec0 = [json.loads(l) for l in open(os.path.join(d, "fd0.jsonl"))]
    dE = [r["energy_eh"] - r0["energy_eh"] for r, r0 in zip(recs, rec0)]
    err = max(abs((dE[2 * (3 * a + c)] - dE[2 * (3 * a + c) + 1]) / (2 * h) - (ga[a][c] - g0[a][c]))
              for a in range(len(geo)) for c in range(3))
    gc = max(abs(ga[a][c] - g0[a][c]) for a in range(len(geo)) for c in range(3))
    check("FD water dimer uff (Coulomb part)", err < 1e-7 and gc > 1e-3,
          f"max |dg_an - dg_fd| = {err:.2e} Eh/A over {3 * len(geo)} components, max |dg_C| = {gc:.2e}")
except Exception as e:
    check("FD water dimer uff (Coulomb part)", False, str(e))

# 5. errors
with open(os.path.join(d, "short.txt"), "w") as f: f.write("\n".join(str(x) for x in q[:-1]) + "\n")
with open(os.path.join(d, "sum.txt"), "w") as f: f.write("\n".join(str(x + 0.01) for x in q) + "\n")
cases = [("uff", EXT("short.txt"), "values for"), ("uff", EXT("sum.txt"), "differs from the molecule charge"),
         ("qmdff", EXT("missing.txt"), "cannot be opened"), ("uff", ["-charge_source", "bogus"], "unknown charge_source"),
         ("uff", EXT("q.txt") + ["-charge_scope", "phase1"], "charge_scope phase1"),
         ("cg", EXT("q.txt"), "not available for the coarse-grained")]
for m, args, text in cases:
    rc, out = run(["-sp", "mol.xyz"] + BASE(m) + args, d)
    check(f"error {m} '{text}'", rc == 1 and text in out and "Segmentation" not in out, f"rc={rc}")
shutil.rmtree(d, ignore_errors=True)

# 3. effect on caffeine
d = tempfile.mkdtemp(); shutil.copy(os.path.join(S, "caffeine.xyz"), os.path.join(d, "mol.xyz"))
n = len(xyz(os.path.join(d, "mol.xyz")))
rnd = random.Random(7); base = [rnd.uniform(-0.4, 0.4) for _ in range(n)]; mb = sum(base) / n; base = [x - mb for x in base]
u = [rnd.uniform(-1, 1) for _ in range(n)]; mu = sum(u) / n; u = [x - mu for x in u]
sc = 0.05 / max(abs(x) for x in u); u = [x * sc for x in u]
json.dump({"charges": base}, open(os.path.join(d, "q0.json"), "w"))
json.dump({"charges": [a + b for a, b in zip(base, u)]}, open(os.path.join(d, "qp.json"), "w"))
t0, _ = terms(d, "uff", EXT("q0.json")); tp, _ = terms(d, "uff", EXT("qp.json"))
if t0 and tp:
    moved = [k for k in t0["terms"] if abs(tp["terms"][k] - t0["terms"][k]) > 1e-12]
    check("effect caffeine uff", moved == ["Coulomb"], f"terms moved {moved}, dE_C = {tp['terms']['Coulomb'] - t0['terms']['Coulomb']:+.3e} Eh")
else:
    check("effect caffeine uff", False, "run failed")
shutil.rmtree(d, ignore_errors=True)
sys.exit(1 if fails else 0)
PYEOF
    local rc=$?
    if [ $rc -eq 0 ]; then TESTS_PASSED=$((TESTS_PASSED + 1)); else TESTS_FAILED=$((TESTS_FAILED + 1)); fi
    TESTS_RUN=$((TESTS_RUN + 1))
    print_test_summary
    [ $TESTS_FAILED -eq 0 ] && exit 0 || exit 1
}

main "$@"
