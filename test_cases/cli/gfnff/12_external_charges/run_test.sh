#!/bin/bash

# Test: GFN-FF external atomic charges (-gfnff.charge_source file, docs/EXTERNAL_CHARGES.md)
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Nov 18, 2026) - AI-generated, machine-tested; human production testing pending
#
#   1. IDENTITY - the EEQ charges written by -gfnff.dump_charges, fed back as charge_file, reproduce the EEQ
#                 energy and gradient (scope all, phase2, phase1; caffeine and the water dimer; < 1e-8 Eh)
#   2. EFFECT   - charges moved by up to 0.05 e (sum kept), scope phase2: only the Coulomb term changes and
#                 it rises (the EEQ charges minimise it)
#   3. FD       - water dimer, perturbed charges, scope all: analytic gradient = central difference of the
#                 batch -sp energies (h = 1e-3 A, all 3N components, < 5e-6 Eh/A; measured 1.0e-6, EEQ itself 9.1e-7, h^2 truncation)
#   4. ERRORS   - wrong length, wrong sum, missing file, unknown charge_source / charge_scope: exit code 1 and
#                 a message naming the problem, no crash

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$SCRIPT_DIR/../test_utils.sh"

TEST_NAME="gfnff - 12: external atomic charges"

main() {
    test_header "$TEST_NAME"
    cd "$SCRIPT_DIR"
    set +e
    CURCUMA="$CURCUMA" STRUCT="$SCRIPT_DIR" python3 - <<'PYEOF'
import glob, json, os, random, shutil, subprocess, sys, tempfile
B = os.environ["CURCUMA"]; S = os.environ["STRUCT"]
fails = 0

def check(name, ok, msg):
    global fails
    print(("PASS " if ok else "FAIL ") + f"{name}: {msg}")
    if not ok: fails += 1

def run(args, d):
    p = subprocess.run([B] + args, cwd=d, capture_output=True, text=True, timeout=600)
    return p.returncode, p.stdout + p.stderr

def grad(path):
    e = None; g = []
    for ln in open(path):
        if ln.startswith("# energy"): e = float(ln.split()[2])
        elif not ln.startswith("#") and ln.strip(): g.append([float(x) for x in ln.split()])
    return e, g

BASE = ["-method", "gfnff", "-threads", "1", "-no_bmt", "-gfnff.cache_topology", "false", "-verbosity", "1"]
EXT = lambda f, scope: ["-gfnff.charge_source", "file", "-gfnff.charge_file", f, "-gfnff.charge_scope", scope]

# 1. identity
for name in ("caffeine.xyz", "water-dimer.roo2.8.xyz"):
    d = tempfile.mkdtemp(); shutil.copy(os.path.join(S, name), os.path.join(d, "mol.xyz"))
    run(["-sp", "mol.xyz"] + BASE + ["-gfnff.dump_charges", "true", "-dump_gradient", "g0.txt"], d)
    dumps = glob.glob(os.path.join(d, "charges_dump_N*.json"))
    check(f"dump {name}", len(dumps) == 1, f"{len(dumps)} dump file(s)")
    if not dumps: continue
    os.rename(dumps[0], os.path.join(d, "q.json"))
    e0, g0 = grad(os.path.join(d, "g0.txt"))
    for scope in ("all", "phase2", "phase1"):
        rc, out = run(["-sp", "mol.xyz"] + BASE + EXT("q.json", scope) + ["-dump_gradient", "g1.txt"], d)
        if rc != 0 or not os.path.exists(os.path.join(d, "g1.txt")):
            check(f"identity {name} {scope}", False, f"rc={rc}"); continue
        e1, g1 = grad(os.path.join(d, "g1.txt"))
        dg = max(abs(a - b) for r0, r1 in zip(g0, g1) for a, b in zip(r0, r1))
        check(f"identity {name} {scope}", abs(e1 - e0) < 1e-8 and dg < 1e-8 and "external charges active" in out,
              f"|dE| = {abs(e1 - e0):.2e} Eh, max|dg| = {dg:.2e} Eh/A")
        os.remove(os.path.join(d, "g1.txt"))
    shutil.rmtree(d, ignore_errors=True)

# 2./3. effect and FD on the water dimer
d = tempfile.mkdtemp(); shutil.copy(os.path.join(S, "water-dimer.roo2.8.xyz"), os.path.join(d, "mol.xyz"))
run(["-sp", "mol.xyz"] + BASE + ["-gfnff.dump_charges", "true"], d)
dump = json.load(open(glob.glob(os.path.join(d, "charges_dump_N*.json"))[0]))
q2 = [a["q_phase2"] for a in dump["atoms"]]; q1 = [a["q_phase1"] for a in dump["atoms"]]
rnd = random.Random(5); u = [rnd.uniform(-1, 1) for _ in q2]; m = sum(u) / len(u); u = [x - m for x in u]
sc = 0.05 / max(abs(x) for x in u); u = [x * sc for x in u]
json.dump({"charges": q2, "charges_phase1": q1}, open(os.path.join(d, "q0.json"), "w"))
json.dump({"charges": [a + b for a, b in zip(q2, u)], "charges_phase1": [a + b for a, b in zip(q1, u)]}, open(os.path.join(d, "qp.json"), "w"))
def terms(f, scope):
    run(["-sp", "mol.xyz", "-batch", "true", "-batch_out", "o.jsonl"] + BASE + EXT(f, scope), d)
    return json.loads(open(os.path.join(d, "o.jsonl")).readline())
t0 = terms("q0.json", "phase2"); tp = terms("qp.json", "phase2")
moved = [k for k in t0["terms"] if abs(tp["terms"][k] - t0["terms"][k]) > 1e-12]
dc = tp["terms"]["Coulomb"] - t0["terms"]["Coulomb"]
check("effect scope phase2", moved == ["Coulomb"] and dc > 0, f"terms moved {moved}, dE_Coulomb = {dc:+.3e} Eh")
geo = [l.split() for l in open(os.path.join(d, "mol.xyz")).read().splitlines()[2:] if l.split()]
h = 1e-3; frames = []
for a in range(len(geo)):
    for c in range(3):
        for s in (1, -1):
            g = [[x[0]] + [float(v) for v in x[1:4]] for x in geo]; g[a][1 + c] += s * h; frames.append(g)
with open(os.path.join(d, "fd.xyz"), "w") as f:
    for fr in frames:
        f.write(f"{len(fr)}\n\n" + "".join(f"{x[0]} {x[1]:.12f} {x[2]:.12f} {x[3]:.12f}\n" for x in fr))
run(["-sp", "mol.xyz"] + BASE + EXT("qp.json", "all") + ["-dump_gradient", "ga.txt"], d)
_, ga = grad(os.path.join(d, "ga.txt"))
run(["-sp", "fd.xyz", "-batch", "true", "-batch_out", "fd.jsonl", "-batch_reuse_topology", "true"] + BASE + EXT("qp.json", "all"), d)
recs = [json.loads(l) for l in open(os.path.join(d, "fd.jsonl"))]
err = max(abs((recs[2 * (3 * a + c)]["energy_eh"] - recs[2 * (3 * a + c) + 1]["energy_eh"]) / (2 * h) - ga[a][c])
          for a in range(len(geo)) for c in range(3))
check("FD water dimer scope all", err < 5e-6, f"max |g_an - g_fd| = {err:.2e} Eh/A over {3 * len(geo)} components")

# 4. errors
with open(os.path.join(d, "short.txt"), "w") as f: f.write("\n".join(str(x) for x in q2[:-1]) + "\n")
with open(os.path.join(d, "sum.txt"), "w") as f: f.write("\n".join(str(x + 0.01) for x in q2) + "\n")
cases = [(EXT("short.txt", "all"), "values for"), (EXT("sum.txt", "all"), "differs from the molecule charge"),
         (EXT("missing.txt", "all"), "cannot be opened"), (["-gfnff.charge_source", "bogus"], "unknown charge_source"),
         (EXT("q0.json", "bogus"), "unknown charge_scope")]
for args, text in cases:
    rc, out = run(["-sp", "mol.xyz"] + BASE + args, d)
    check(f"error {text}", rc == 1 and text in out and "Segmentation" not in out, f"rc={rc}")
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
