#!/usr/bin/env python3
"""Claude Generated (Dec 2026): put N solvent molecules (default chloroform) on a face-centred grid around a solute and
write one xyz with the solute atoms first. A starting structure only: the molecules are randomly rotated and the grid
spacing gives the liquid density, so contacts are rough; relax with -opt / a short MD (docs/HYBRID_QM_FF.md).
Usage: solvent_droplet.py solute.xyz out.xyz [--solvent chcl3|water] [--n 200] [--density 1.489] [--seed 1] [--clearance 3.3] [--relax 400]
After the grid placement rigid-body Monte Carlo (downhill moves only) removes contacts closer than a per-element-pair distance
(Cl...Cl 3.3, Cl...H 2.5, C...C 3.5 A, ...); the fcc grid with random rotations alone leaves Cl...Cl pairs at 2.4 A.
No numpy needed. The geometry of CHCl3 is a fixed idealised one (C-H 1.09, C-Cl 1.77 A, Cl-C-Cl 110.4 deg).
"""
import argparse, math, random, sys

ap = argparse.ArgumentParser()
ap.add_argument("solute"); ap.add_argument("out")
ap.add_argument("--n", type=int, default=200)
ap.add_argument("--solvent", choices=["chcl3", "water"], default="chcl3")
ap.add_argument("--density", type=float, default=None, help="g/cm3 (default 1.489 CHCl3, 0.997 water), grid spacing follows from it")
ap.add_argument("--seed", type=int, default=1)
ap.add_argument("--relax", type=int, default=400, help="sweeps of rigid-body contact relaxation (0 = off), see below")
ap.add_argument("--clearance", type=float, default=3.3, help="minimal distance (A) of a solvent C or Cl from any solute atom")
a = ap.parse_args()

a.density = a.density or (1.489 if a.solvent == "chcl3" else 0.997)
MASS = 119.378 if a.solvent == "chcl3" else 18.015  # g/mol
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
def water():
    h = math.radians(104.52 / 2.0)
    return [("O", 0.0, 0.0, 0.0), ("H", 0.9572 * math.sin(h), 0.0, 0.9572 * math.cos(h)), ("H", -0.9572 * math.sin(h), 0.0, 0.9572 * math.cos(h))]
MOL = chcl3() if a.solvent == "chcl3" else water()
NM = len(MOL)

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
    if min(math.dist(p, s[1:]) for s in solute) < a.clearance + (0.5 if a.solvent == "chcl3" else -0.3):
        continue
    R = rot(rng)
    mol = []
    ok = True
    for el, x, y, z in MOL:
        q = [R[r][0] * x + R[r][1] * y + R[r][2] * z + p[r] for r in range(3)]
        mol.append((el, *q))
        lim = a.clearance if el != "H" else a.clearance - 1.0
        if a.solvent == "water": lim = a.clearance - 0.8
        if min(math.dist(q, s[1:]) for s in solute) < lim: ok = False
    if ok:
        out += mol; placed += 1
if placed < a.n:
    sys.exit("only %d of %d molecules fit" % (placed, a.n))

# --- contact relaxation: rigid-body moves, accepted when the contact penalty does not rise ---
def d0(e1, e2):
    k = tuple(sorted((e1, e2)))
    if "O" in k and "O" in k and a.solvent == "water" and k == ("O", "O"): return 2.5
    if a.solvent == "water":
        if k == ("H", "O"): return 1.7
        if k == ("H", "H"): return 1.6
        return 2.8 if "H" not in k else 2.0
    tab = {("Cl", "Cl"): 3.3, ("Cl", "H"): 2.5, ("C", "Cl"): 3.3, ("C", "C"): 3.5, ("C", "H"): 2.7, ("H", "H"): 2.2}
    if k in tab: return tab[k]
    if "Cl" in k: return 2.6 if "H" in k else 3.2
    if "H" in k: return 2.4
    return 3.0
def penalty(m_atoms, others):
    e = 0.0
    for el, x, y, z in m_atoms:
        for el2, x2, y2, z2 in others:
            dx = x - x2
            if dx > 3.6 or dx < -3.6: continue
            d = math.sqrt(dx * dx + (y - y2) ** 2 + (z - z2) ** 2)
            lim = d0(el, el2)
            if d < lim: e += (lim - d) ** 2
    return e
if a.relax > 0:
    mols = [out[ns + NM * m: ns + NM * m + NM] for m in range(placed)]
    rwall = max(math.dist(cen, at[1:]) for m in mols for at in m) + 1.5
    def near(i):  # solute atoms and molecules within reach of molecule i, as one atom list
        c = mols[i][0][1:]
        lst = [at for at in solute if math.dist(c, at[1:]) < 12.0]
        for j in range(placed):
            if j != i and math.dist(c, mols[j][0][1:]) < 7.5: lst += mols[j]
        return lst
    for sweep in range(a.relax):
        tot = 0.0
        for i in range(placed):
            others = near(i); e0 = penalty(mols[i], others)
            if e0 < 1e-6: continue
            step = 0.25 if sweep < a.relax // 2 else 0.1
            for _ in range(8):
                R = rot(rng); ang = rng.uniform(0.0, 0.25)
                # small rotation: blend identity and a random rotation by interpolation of axis-angle is overkill; use rotation about a random axis
                ax = [rng.gauss(0, 1) for _ in range(3)]; nn = math.sqrt(sum(v * v for v in ax)); ax = [v / nn for v in ax]
                c_, s_ = math.cos(ang), math.sin(ang)
                Rm = [[c_ + ax[0] ** 2 * (1 - c_), ax[0] * ax[1] * (1 - c_) - ax[2] * s_, ax[0] * ax[2] * (1 - c_) + ax[1] * s_],
                      [ax[1] * ax[0] * (1 - c_) + ax[2] * s_, c_ + ax[1] ** 2 * (1 - c_), ax[1] * ax[2] * (1 - c_) - ax[0] * s_],
                      [ax[2] * ax[0] * (1 - c_) - ax[1] * s_, ax[2] * ax[1] * (1 - c_) + ax[0] * s_, c_ + ax[2] ** 2 * (1 - c_)]]
                cc = mols[i][0][1:]
                new = []
                for el, x, y, z in mols[i]:
                    v = [x - cc[0], y - cc[1], z - cc[2]]
                    q = [sum(Rm[r][k] * v[k] for k in range(3)) + cc[r] + rng.uniform(-step, step) * 0 for r in range(3)]
                    new.append([el, *q])
                t = [rng.uniform(-step, step) for _ in range(3)]
                new = [(el, x + t[0], y + t[1], z + t[2]) for el, x, y, z in new]
                if math.dist(cen, new[0][1:]) > rwall: continue
                e1 = penalty(new, others)
                if e1 <= e0:
                    mols[i] = new; e0 = e1
                    if e0 < 1e-6: break
            tot += e0
        if tot < 1e-4: break
    out = list(solute) + [at for m in mols for at in m]
    print("contact relaxation: %d sweeps, remaining penalty %.4f" % (sweep + 1, tot))
with open(a.out, "w") as f:
    f.write("%d\n%s + %d %s, seed %d, density %.3f g/cm3, droplet radius about %.1f A\n" %
            (len(out), a.solute, a.n, a.solvent, a.seed, a.density, max(math.dist(cen, s[1:]) for s in out[ns:])))
    for s in out:
        f.write("%s %.6f %.6f %.6f\n" % s)
print("solute atoms %d, placed %d %s, total %d atoms; fcc cell %.2f A; droplet radius %.1f A" % (ns, placed, a.solvent, len(out), cell, max(math.dist(cen, s[1:]) for s in out[ns:])))
