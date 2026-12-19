#!/usr/bin/env python3
"""Claude Generated (Dec 2026): put N solvent molecules (default chloroform) on a face-centred grid around a solute and
write one xyz with the solute atoms first. A starting structure only: the molecules are randomly rotated and the grid
spacing gives the liquid density, so contacts are rough; relax with -opt / a short MD (docs/HYBRID_QM_FF.md).
Usage: solvent_droplet.py solute.xyz out.xyz [--n 200] [--density 1.489] [--seed 1] [--clearance 3.3]
No numpy needed. The geometry of CHCl3 is a fixed idealised one (C-H 1.09, C-Cl 1.77 A, Cl-C-Cl 110.4 deg).
"""
import argparse, math, random, sys

ap = argparse.ArgumentParser()
ap.add_argument("solute"); ap.add_argument("out")
ap.add_argument("--n", type=int, default=200)
ap.add_argument("--density", type=float, default=1.489, help="g/cm3, grid spacing follows from it")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--clearance", type=float, default=3.3, help="minimal distance (A) of a solvent C or Cl from any solute atom")
a = ap.parse_args()

MASS = 119.378  # g/mol CHCl3
vol = MASS / 6.02214076e23 / a.density * 1e24          # A^3 per molecule
cell = (4.0 * vol) ** (1.0 / 3.0)                        # fcc cubic cell edge

# idealised CHCl3: C at origin, H on +z, three Cl on a cone
th = math.radians(180.0 - 109.4)   # H-C-Cl angle complement
def chcl3():
    atoms = [("C", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 1.09)]
    # Cl-C-Cl 110.4 deg: Cl at polar angle t from -z with cos(110.4)=3 cos^2(a)... solve numerically
    best = None
    for k in range(1, 9000):
        t = k * math.pi / 18000.0
        s, c = math.sin(t), math.cos(t)
        cosang = c * c + s * s * math.cos(math.radians(120.0))
        if best is None or abs(cosang - math.cos(math.radians(110.4))) < best[0]:
            best = (abs(cosang - math.cos(math.radians(110.4))), t)
    t = best[1]
    for i in range(3):
        ph = math.radians(120.0 * i)
        atoms.append(("Cl", 1.77 * math.sin(t) * math.cos(ph), 1.77 * math.sin(t) * math.sin(ph), -1.77 * math.cos(t)))
    return atoms
MOL = chcl3()

def rot(rng):
    # uniform random rotation matrix from a random unit quaternion
    while True:
        q = [rng.gauss(0, 1) for _ in range(4)]
        n = math.sqrt(sum(x * x for x in q))
        if n > 1e-6: break
    w, x, y, z = [v / n for v in q]
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]

L = open(a.solute).read().split("\n")
ns = int(L[0]); solute = [(l.split()[0], *[float(v) for v in l.split()[1:4]]) for l in L[2:2 + ns]]
cen = [sum(s[k + 1] for s in solute) / ns for k in range(3)]
rmax = max(math.dist(cen, s[1:]) for s in solute)

# fcc grid points sorted by distance from the solute centre; keep those clear of the solute
rng = random.Random(a.seed)
pts = []
h = cell / 2.0
span = int(math.ceil((rmax + 4 * cell) / h)) + 1
basis = [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]
for i in range(-span, span + 1):
    for j in range(-span, span + 1):
        for k in range(-span, span + 1):
            for b in basis:
                p = [cen[0] + (i + b[0]) * cell, cen[1] + (j + b[1]) * cell, cen[2] + (k + b[2]) * cell]
                pts.append(p)
pts.sort(key=lambda p: math.dist(p, cen))
out = list(solute)
placed = 0
for p in pts:
    if placed >= a.n: break
    if min(math.dist(p, s[1:]) for s in solute) < a.clearance + 0.5:
        continue
    R = rot(rng)
    mol = []
    ok = True
    for el, x, y, z in MOL:
        q = [R[r][0] * x + R[r][1] * y + R[r][2] * z + p[r] for r in range(3)]
        mol.append((el, *q))
        lim = a.clearance if el != "H" else a.clearance - 1.0
        if min(math.dist(q, s[1:]) for s in solute) < lim: ok = False
    if ok:
        out += mol; placed += 1
if placed < a.n:
    sys.exit("only %d of %d molecules fit" % (placed, a.n))
with open(a.out, "w") as f:
    f.write("%d\n%s + %d CHCl3, seed %d, density %.3f g/cm3, droplet radius about %.1f A\n" %
            (len(out), a.solute, a.n, a.seed, a.density, max(math.dist(cen, s[1:]) for s in out[ns:])))
    for s in out:
        f.write("%s %.6f %.6f %.6f\n" % s)
print("solute atoms %d, placed %d CHCl3, total %d atoms; fcc cell %.2f A; droplet radius %.1f A" % (ns, placed, len(out), cell, max(math.dist(cen, s[1:]) for s in out[ns:])))
