#!/usr/bin/env python3
"""Claude Generated (Dec 2026): ctest gfnff_pair_repulsion.

Checks the opt-in intermolecular pair repulsion `-gfnff.pair_repulsion` (docs/REV_GFNFF_TODO.md entry 22) on a
CHCl3 dimer: off = reference energy; on raises the energy; a single molecule is unchanged (only pairs of different
fragments); the gradient of the assembled energy equals central differences (Richardson, 4 components); a region
that makes every pair inside-inside switches the term off; a malformed specification is an error.
Usage: check_gfnff_pair_repulsion.py <curcuma binary>
"""
import math, os, subprocess, sys, tempfile

B = sys.argv[1]
SPEC = "Cl-H:56350:4.3"
mol = []  # CHCl3: C at the origin, H on +z, three Cl tetrahedrally
c = math.cos(math.radians(109.5)); s = math.sin(math.radians(109.5))
mol.append(["C", 0.0, 0.0, 0.0]); mol.append(["H", 0.0, 0.0, 1.07])
for k in range(3):
    a = math.radians(120 * k)
    mol.append(["Cl", 1.76 * s * math.cos(a), 1.76 * s * math.sin(a), 1.76 * c])
cl = mol[2]; h = mol[1]
d = [cl[i + 1] - h[i + 1] for i in range(3)]; n = math.sqrt(sum(x * x for x in d)); u = [x / n for x in d]
t = [d[i] + 2.4 * u[i] for i in range(3)]
dimer = mol + [[x[0]] + [x[i + 1] + t[i] for i in range(3)] for x in mol]
mind = min(math.dist(a[1:], b[1:]) for a in mol for b in dimer[5:])
assert mind > 1.7, "test geometry overlaps (%.2f A)" % mind


def run(atoms, args, grad=False):
    with tempfile.TemporaryDirectory() as d_:
        with open(d_ + "/s.xyz", "w") as f:
            f.write("%d\n\n" % len(atoms))
            for a in atoms:
                f.write("%s %.10f %.10f %.10f\n" % tuple(a))
        cmd = [B, "-sp", "s.xyz", "-method", "gfnff", "-threads", "1", "-no_bmt", "-verbosity", "0"] + args
        if grad:
            cmd += ["-dump_gradient", "g.txt"]
        p = subprocess.run(cmd, cwd=d_, capture_output=True, text=True)
        if p.returncode != 0 and not grad:
            return None, p.stdout + p.stderr
        e = None; g = []
        if os.path.exists(d_ + "/g.txt"):
            for l in open(d_ + "/g.txt"):
                if l.startswith("# energy"): e = float(l.split()[2])
                elif not l.startswith("#") and l.strip(): g.append([float(x) for x in l.split()])
        if e is None:
            import re
            m = re.search(r"Single Point Energy = (\S+)", p.stdout)
            e = float(m.group(1)) if m else None
        return e, g


fail = []
e0, _ = run(dimer, [])
e1, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC])
print("dimer E off %.8f  on %.8f  (+%.3f kcal/mol)" % (e0, e1, (e1 - e0) * 627.5095))
if not (e1 - e0) * 627.5095 > 0.5: fail.append("energy not raised")
m0, _ = run(mol, []); m1, _ = run(mol, ["-gfnff.pair_repulsion", SPEC])
if abs(m1 - m0) > 1e-12: fail.append("single molecule changed by %.2e" % (m1 - m0))
r0, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC + ":x", "-gfnff.pair_repulsion_region", "6-10"])
if abs(r0 - e1) > 1e-12: fail.append("scope x with region 6-10 (cross pairs) differs from no scope")
r1, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC + ":x", "-gfnff.pair_repulsion_region", "1-10"])
if abs(r1 - e0) > 1e-12: fail.append("scope x with region = all atoms must switch the term off")
r2, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC + ":o", "-gfnff.pair_repulsion_region", "6-10"])
if abs(r2 - e0) > 1e-12: fail.append("scope o with a region over one molecule must not act on the cross pairs")
r3, _ = run(dimer, ["-gfnff.pair_repulsion", SPEC + ":o"])
if abs(r3 - e1) > 1e-12: fail.append("scope o without region acts on every pair")
bad, msg = run(dimer, ["-gfnff.pair_repulsion", "Cl-H:abc"])
if bad is not None: fail.append("malformed specification accepted")
# FD gate on the assembled energy
_, g = run(dimer, ["-gfnff.pair_repulsion", SPEC], grad=True)
worst = 0.0
for i, k in ((2, 0), (1, 2), (6, 1), (9, 2)):
    def e(h_):
        a = [list(x) for x in dimer]; a[i][k + 1] += h_
        return run(a, ["-gfnff.pair_repulsion", SPEC])[0]
    fd = lambda h_: (e(h_) - e(-h_)) / (2 * h_)
    f1, f2 = fd(0.004), fd(0.008)
    rich = (4 * f1 - f2) / 3
    err = abs(rich - g[i][k]); worst = max(worst, err)
    print("atom %d comp %d analytic %.8f fd %.8f diff %.2e" % (i + 1, k, g[i][k], rich, err))
if worst > 1e-5: fail.append("FD gradient %.2e Eh/A" % worst)
if fail:
    print("FAIL:", "; ".join(fail)); sys.exit(1)
print("OK")
