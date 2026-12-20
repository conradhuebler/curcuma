#!/usr/bin/env python3
"""Claude Generated (Dec 2026): subtractive QM/MM hybrid gfn2-in-gfnff on the acetic acid dimer (region = first molecule,
atoms 1-8; rest = second molecule). AI-generated, machine-tested. docs/HYBRID_QM_FF.md.
Checks: E = E_FF(all) + E_GFN2(region) - E_FF(region) rebuilt from separate runs (1e-9 Eh), the gradient against the same
combination of the separate gradients (1e-8) and against central finite differences of the hybrid energy (1e-5 Eh/A),
refusals (no region, region = everything, bad list, spin).
Usage: check_hybrid_qmff.py <curcuma> <source dir>
"""
import os, subprocess, sys, tempfile

BIN, SRC = sys.argv[1], sys.argv[2]
XYZ = os.path.join(SRC, "test_cases/structures/clusters/acetic-acid-dimer.xyz")
fails = 0


def check(ok, what):
    global fails
    print(("  PASS  " if ok else "  FAIL  ") + what)
    if not ok:
        fails += 1


def read_xyz(path):
    L = open(path).read().split("\n")
    n = int(L[0])
    return [[l.split()[0]] + [float(x) for x in l.split()[1:4]] for l in L[2:2 + n]]


def run(atoms, extra):
    d = tempfile.mkdtemp(prefix="hyb_")
    with open(os.path.join(d, "s.xyz"), "w") as f:
        f.write("%d\n\n" % len(atoms))
        for a in atoms:
            f.write("%s %.10f %.10f %.10f\n" % tuple(a))
    p = subprocess.run([BIN, "-sp", "s.xyz", "-threads", "2", "-no_bmt", "-verbosity", "0", "-dump_gradient", "g.txt"] + extra,
                       cwd=d, capture_output=True, text=True, timeout=600)
    g = os.path.join(d, "g.txt")
    if p.returncode != 0 or not os.path.exists(g):
        return None
    e, grad = None, []
    for l in open(g):
        if l.startswith("# energy"):
            e = float(l.split()[2])
        elif not l.startswith("#") and l.strip():
            grad.append([float(x) for x in l.split()])
    return e, grad


atoms = read_xyz(XYZ)
HY = ["-method", "gfn2-in-gfnff", "-xtb.hybrid_qm_atoms", "1-8"]
hyb = run(atoms, HY)
ffa = run(atoms, ["-method", "gfnff"])
ffq = run(atoms[:8], ["-method", "gfnff"])
xq = run(atoms[:8], ["-method", "gfn2"])
check(hyb and ffa and ffq and xq, "all four calculations ran")
if hyb and ffa and ffq and xq:
    e = ffa[0] + xq[0] - ffq[0]
    check(abs(hyb[0] - e) < 1e-9, "E = E_FF(all) + E_GFN2(region) - E_FF(region): |dE| = %.2e Eh" % abs(hyb[0] - e))
    g = [list(r) for r in ffa[1]]
    for i in range(8):
        for k in range(3):
            g[i][k] += xq[1][i][k] - ffq[1][i][k]
    d = max(abs(hyb[1][i][k] - g[i][k]) for i in range(16) for k in range(3))
    check(d < 1e-8, "gradient = same combination of the separate gradients: %.2e Eh/A" % d)
    worst = 0.0
    for i, k in ((0, 0), (5, 1), (9, 2), (15, 0)):
        D = {}
        for h in (0.004, 0.008):
            r = []
            for sgn in (+1, -1):
                a2 = [list(a) for a in atoms]
                a2[i][k + 1] += sgn * h
                q = run(a2, HY)
                r.append(q[0] if q else float("nan"))
            D[h] = (r[0] - r[1]) / (2 * h)
        worst = max(worst, abs((4 * D[0.004] - D[0.008]) / 3 - hyb[1][i][k]))   # Richardson
    check(worst < 1e-5, "gradient against central finite differences (Richardson, 4 components, QM and MM atoms): %.2e Eh/A <= 1e-5" % worst)

# electrostatic embedding (Dec 2026): frozen charges from a file so the finite-difference displacements keep the same Q
qf = os.path.join(tempfile.mkdtemp(prefix="hybq_"), "q.txt")
open(qf, "w").write("\n".join("%.3f" % v for v in (0.31, -0.22, 0.05, -0.38, 0.17, 0.26, -0.11, -0.08)) + "\n")
EM = HY + ["-xtb.hybrid_embedding", "electrostatic", "-xtb.hybrid_env_charges", qf]
em = run(atoms, EM)
check(em is not None and hyb is not None and abs(em[0] - hyb[0]) > 1e-4, "electrostatic embedding changes the energy against mechanical")
if em:
    worst = 0.0
    for i, k in ((0, 0), (5, 1), (9, 2), (15, 0), (12, 1)):
        D = {}
        for h in (0.004, 0.008):
            r = []
            for sgn in (+1, -1):
                a2 = [list(a) for a in atoms]
                a2[i][k + 1] += sgn * h
                q = run(a2, EM)
                r.append(q[0] if q else float("nan"))
            D[h] = (r[0] - r[1]) / (2 * h)
        worst = max(worst, abs((4 * D[0.004] - D[0.008]) / 3 - em[1][i][k]))
    check(worst < 1e-5, "electrostatic embedding: gradient against finite differences (QM and MM atoms): %.2e Eh/A <= 1e-5" % worst)
check(run(atoms, HY + ["-xtb.hybrid_embedding", "bogus"]) is None, "unknown hybrid_embedding is refused")
check(run(atoms, EM + ["-xtb.hybrid_env_charges", qf + ".missing"]) is None, "missing charge file is refused")

check(run(atoms, ["-method", "gfn2-in-gfnff"]) is None, "no region given is refused")
check(run(atoms, ["-method", "gfn2-in-gfnff", "-xtb.hybrid_qm_atoms", "1-16"]) is None, "region = whole system is refused")
check(run(atoms, ["-method", "gfn2-in-gfnff", "-xtb.hybrid_qm_atoms", "1-40"]) is None, "region beyond the atom count is refused")
check(run(atoms, HY + ["-spin", "2"]) is None, "-spin 2 is refused")
print("%d check(s) failed" % fails if fails else "all checks passed")
sys.exit(1 if fails else 0)
