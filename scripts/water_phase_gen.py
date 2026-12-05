#!/usr/bin/env python3
"""Start structures for the water phase-change teaching scenarios (docs/WATER_PHASES_TEACHING.md).

Claude Generated (Dec 2026). Constructed geometries, not optimised, no reference calculation.

  ice     Ih-like cluster: wurtzite oxygen lattice (a = 4.52 A, c/a ideal), the N oxygens closest to a
          chosen centre, protons placed by a Monte Carlo search for an orientation that obeys the
          Bernal-Fowler (ice) rules inside the cluster: every O carries two H, every O...O lattice
          contact carries at most one H, no O accepts from more than two neighbours; the missing
          hydrogens of surface oxygens point to absent lattice neighbours (dangling OH). Of --tries
          valid orientations the one with the smallest net dipole is written.
  droplet N molecules at random orientation in a sphere of the liquid density (0.997 g/cm3 nominal),
          O...O >= 2.6 A, H...H and O...H of different molecules >= 1.5 A. Not an equilibrated liquid.
  seeded  ice core of --core molecules (as `ice`) surrounded by N - core liquid-like molecules (random orientation,
          shell from the core surface + 2.2 A outwards, volume of the shell molecules at liquid density x 1.15); "forced" start
          for a freezing run that grows from a seed. Not equilibrated.
  vapour  N molecules at random orientation in a sphere of given radius, O...O >= 3.4 A.

Usage: water_phase_gen.py ice|droplet|vapour|seeded|iceperiodic|liquidbox|slab N out.xyz [--seed S] [--radius R] [--tries T] [--core C]
"""
import argparse, math, random, sys

OH = 0.97          # O-H bond length of the constructed molecule, Angstrom
TETRA = math.acos(-1.0 / 3.0)  # 109.47 deg


def unit(v):
    n = math.sqrt(sum(x * x for x in v))
    return [x / n for x in v]


def rot_random(rng):
    """Random rotation matrix (uniform quaternion)."""
    while True:
        q = [rng.gauss(0, 1) for _ in range(4)]
        n = math.sqrt(sum(x * x for x in q))
        if n > 1e-6:
            break
    w, x, y, z = [c / n for c in q]
    return [[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]]


def water_at(c, rot):
    """O at c, H-O-H = 104.5 deg, O-H = 0.9572 A, rotated randomly."""
    r, a = 0.9572, math.radians(104.5) / 2
    hs = [[r * math.sin(a), 0.0, r * math.cos(a)], [-r * math.sin(a), 0.0, r * math.cos(a)]]
    out = [[c[0], c[1], c[2]]]
    for h in hs:
        out.append([c[i] + sum(rot[i][j] * h[j] for j in range(3)) for i in range(3)])
    return out  # O, H, H


def lattice_ice(n, seed, tries):
    rng = random.Random(seed)
    a = 4.52
    c = a * math.sqrt(8.0 / 3.0)
    basis = [(1 / 3, 2 / 3, 0.0), (2 / 3, 1 / 3, 0.5), (1 / 3, 2 / 3, 3 / 8), (2 / 3, 1 / 3, 0.5 + 3 / 8)]
    pts = []
    R = 4 if n <= 200 else int(math.ceil(2.2 * (n / 64.0) ** (1.0 / 3.0))) + 3
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            for k in range(-R, R + 1):
                for b in basis:
                    fx, fy, fz = i + b[0], j + b[1], k + b[2]
                    x = a * (fx - 0.5 * fy)          # hexagonal cell: a1 = (a,0,0), a2 = (-a/2, a sqrt3/2, 0)
                    y = a * (math.sqrt(3) / 2 * fy)
                    pts.append((x, y, c * fz))
    # centre between lattice points (breaks symmetry sensibly); N closest
    cen = (a * 0.1, a * 0.05, c * 0.3)
    pts.sort(key=lambda p: (p[0] - cen[0]) ** 2 + (p[1] - cen[1]) ** 2 + (p[2] - cen[2]) ** 2)
    O = pts[:n]
    # neighbour directions: nearest-neighbour distance of the lattice
    d_nn = min(math.dist(O[0], q) for q in pts[1:])
    # all four tetrahedral neighbour positions of every oxygen (cluster member or not); cell grid for the search,
    # candidates kept in the order of the sorted point list so that the result does not depend on the grid
    cell = d_nn * 1.1
    grid = {}
    for m, q in enumerate(pts):
        grid.setdefault((int(q[0] // cell), int(q[1] // cell), int(q[2] // cell)), []).append(m)

    def near(p):
        cx, cy, cz = int(p[0] // cell), int(p[1] // cell), int(p[2] // cell)
        c = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    c.extend(grid.get((cx + dx, cy + dy, cz + dz), []))
        return [pts[m] for m in sorted(c)]

    dirs = []
    cand = []
    for p in O:
        nb = [q for q in near(p) if 0.1 < math.dist(p, q) < d_nn * 1.1]
        ds = [unit([q[k] - p[k] for k in range(3)]) for q in nb]
        assert len(ds) == 4, (len(ds), d_nn)
        dirs.append(ds)
        cand.append(nb)
    idx = {tuple(round(x, 4) for x in p): i for i, p in enumerate(O)}
    # edges between cluster members: edge (i,j), slot s in i, slot t in j
    edges, slot_target = [], []
    for i, p in enumerate(O):
        st = []
        for qq in cand[i]:
            st.append(idx.get(tuple(round(x, 4) for x in qq)))
        slot_target.append(st)
    for i in range(n):
        for s, j in enumerate(slot_target[i]):
            if j is not None and j > i:
                edges.append((i, j))
    # orientation: ori[e] = 0 -> H on i (i donates), 1 -> H on j (j donates)
    cnt = [sum(1 for t in slot_target[i] if t is not None) for i in range(n)]

    def vcost(d, acc, i):
        return max(0, d - 2) + max(0, 2 - d - (4 - cnt[i])) + max(0, acc - 2)

    inc = [[] for _ in range(n)]
    for e, (i, j) in enumerate(edges):
        inc[i].append(e)
        inc[j].append(e)
    sols = []
    for t in range(tries * 50):
        ori = [rng.randint(0, 1) for _ in edges]
        d = [0] * n
        acc = [0] * n
        for (i, j), o in zip(edges, ori):
            if o == 0:
                d[i] += 1; acc[j] += 1
            else:
                d[j] += 1; acc[i] += 1
        v = sum(vcost(d[i], acc[i], i) for i in range(n))
        it = 0
        bad = {i for i in range(n) if vcost(d[i], acc[i], i) > 0} if n > 200 else None
        while v > 0 and it < (200000 if n <= 200 else 4000000):
            if bad is None:
                e = rng.randrange(len(edges))
            else:                                   # large clusters: flip an edge at a violating oxygen
                e = rng.choice(inc[rng.choice(tuple(bad))])
            i, j = edges[e]
            if ori[e] == 0:
                di, ai, dj, aj = d[i] - 1, acc[i], d[j] + 1, acc[j] - 1
            else:
                di, ai, dj, aj = d[i] + 1, acc[i] - 1, d[j] - 1, acc[j]
            dv = (vcost(di, ai, i) + vcost(dj, aj, j)) - (vcost(d[i], acc[i], i) + vcost(d[j], acc[j], j))
            if dv <= 0 or rng.random() < 0.02:
                ori[e] ^= 1
                d[i], acc[i], d[j], acc[j] = di, ai, dj, aj
                v += dv
                if bad is not None:
                    for x in (i, j):
                        (bad.add if vcost(d[x], acc[x], x) > 0 else bad.discard)(x)
            it += 1
        if v == 0:
            sols.append(list(ori))
        if len(sols) >= tries:
            break
    if not sols:
        sys.exit("no valid proton orientation found")
    best = None
    for ori in sols:
        # build H positions
        atoms = []
        donated = [[] for _ in range(n)]     # slots that carry H
        for (i, j), o in zip(edges, ori):
            if o == 0:
                donated[i].append(slot_target[i].index(j))
            else:
                donated[j].append(slot_target[j].index(i))
        dip = [0.0, 0.0, 0.0]
        hs_all = []
        for i in range(n):
            slots = list(donated[i])
            free = [s for s in range(4) if slot_target[i][s] is None]
            rng.shuffle(free)
            while len(slots) < 2:
                slots.append(free.pop())
            hs = [[O[i][k] + OH * dirs[i][s][k] for k in range(3)] for s in slots]
            hs_all.append(hs)
            for h in hs:
                for k in range(3):
                    dip[k] += 0.40 * (h[k] - O[i][k])      # relative dipole proxy, SPC-like point charge scale
        mag = math.sqrt(sum(x * x for x in dip))
        if best is None or mag < best[0]:
            best = (mag, hs_all)
    lines = []
    for i in range(n):
        lines.append(("O", O[i]))
        for h in best[1][i]:
            lines.append(("H", h))
    return lines


class MolGrid:
    """Cell grid of molecules (by O position) for the overlap test of the random packings."""
    CELL = 4.0

    def __init__(self):
        self.g = {}

    def key(self, p):
        return (int(p[0] // self.CELL), int(p[1] // self.CELL), int(p[2] // self.CELL))

    def add(self, m):
        self.g.setdefault(self.key(m[0][1] if isinstance(m[0], tuple) else m[0]), []).append(m)

    def near(self, o):
        kx, ky, kz = self.key(o)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for m in self.g.get((kx + dx, ky + dy, kz + dz), []):
                        yield m


def droplet(n, seed, radius):
    rng = random.Random(seed)
    if radius is None:
        vol = n * 18.015 / 0.997 / 0.6022
        radius = (3 * vol / (4 * math.pi)) ** (1 / 3)
    R = radius - 0.6
    mols = []
    grid = MolGrid()
    guard = 0
    while len(mols) < n:
        guard += 1
        if guard > 2000000:
            sys.exit("packing failed")
        p = [rng.uniform(-R, R) for _ in range(3)]
        if sum(x * x for x in p) > R * R:
            continue
        m = water_at(p, rot_random(rng))
        ok = True
        for o in grid.near(m[0]):
            if math.dist(m[0], o[0]) < 2.6:
                ok = False; break
            if min(math.dist(a, b) for a in m for b in o if a is not m[0] or b is not o[0]) < 1.5:
                ok = False; break
        if ok:
            mols.append(m)
            grid.add(m)
    return [("O" if i == 0 else "H", a) for m in mols for i, a in enumerate(m)], radius


def seeded(n, core, seed, tries):
    """Ice core (core molecules) plus a random liquid-like shell, total n molecules."""
    rng = random.Random(seed)
    ice = lattice_ice(core, seed, tries)
    ccen = [sum(a[1][k] for a in ice) / len(ice) for k in range(3)]
    ice = [(e, [p[k] - ccen[k] for k in range(3)]) for e, p in ice]
    mols = [ice[i:i + 3] for i in range(0, len(ice), 3)]
    grid = MolGrid()
    for m in mols:
        grid.add(m)
    r_core = max(math.sqrt(sum(x * x for x in m[0][1])) for m in mols)
    vol = (n - core) * 18.015 / 0.997 / 0.6022 * 1.15
    R = ((r_core + 1.4) ** 3 + 3 * vol / (4 * math.pi)) ** (1 / 3)
    guard = 0
    while len(mols) < n:
        guard += 1
        if guard > 3000000:
            sys.exit("packing failed")
        p = [rng.uniform(-R, R) for _ in range(3)]
        rr = math.sqrt(sum(x * x for x in p))
        if rr > R or rr < r_core + 2.2:
            continue
        m = water_at(p, rot_random(rng))
        m = [("O" if i == 0 else "H", a) for i, a in enumerate(m)]
        ok = True
        for o in grid.near(m[0][1]):
            if math.dist(m[0][1], o[0][1]) < 2.6 or min(math.dist(a[1], b[1]) for a in m for b in o if not (a is m[0] and b is o[0])) < 1.5:
                ok = False
                break
        if ok:
            mols.append(m)
            grid.add(m)
    return [a for m in mols for a in m], r_core


def ice_periodic(nx, ny, nz, seed, tries):
    """Periodic orthorhombic ice-Ih box (8 H2O per cell a x a sqrt(3) x c, a 4.52 A, ideal c/a): O on the wurtzite
    lattice, protons by a Monte Carlo search under the ice rules (every O donates to exactly 2 of its 4 neighbours,
    every contact carries one H, minimum-image contacts), lowest net-dipole proxy of `tries` solutions.
    Returns (atoms, (Lx, Ly, Lz)). Claude Generated (Dec 2026)."""
    rng = random.Random(seed)
    a = 4.52
    c = a * math.sqrt(8.0 / 3.0)
    L = (nx * a, ny * a * math.sqrt(3.0), nz * c)
    basis = [(1 / 3, 2 / 3, 0.0), (2 / 3, 1 / 3, 0.5), (1 / 3, 2 / 3, 3 / 8), (2 / 3, 1 / 3, 0.5 + 3 / 8)]
    O = []
    seen = set()
    N = 2 * (nx + ny + nz) + 4
    for i in range(-N, N + 1):
        for j in range(-N, N + 1):
            for k in range(0, nz + 1):
                for b in basis:
                    fx, fy, fz = i + b[0], j + b[1], k + b[2]
                    x = (a * (fx - 0.5 * fy)) % L[0]
                    y = (a * math.sqrt(3) / 2 * fy) % L[1]
                    z = (c * fz) % L[2]
                    key = tuple(int(round(v * 50)) % int(round(Lv * 50)) for v, Lv in zip((x, y, z), L))
                    if key not in seen:
                        seen.add(key)
                        O.append((x, y, z))
    n = len(O)
    assert n == 8 * nx * ny * nz, (n, 8 * nx * ny * nz)

    def mi(p, q):
        return [(q[k] - p[k] + 0.5 * L[k]) % L[k] - 0.5 * L[k] for k in range(3)]

    d_nn = c * 3.0 / 8.0                      # O...O distance of the ideal wurtzite lattice (2.76 A)
    nbr = []
    for i, p in enumerate(O):
        v = [(j, mi(p, q)) for j, q in enumerate(O) if j != i]
        v = [(j, d) for j, d in v if math.sqrt(sum(x * x for x in d)) < d_nn * 1.1]
        assert len(v) == 4 and len({j for j, _ in v}) == 4, (i, len(v))
        nbr.append(v)
    edges = [(i, j) for i in range(n) for j, _ in nbr[i] if j > i]
    inc = [[] for _ in range(n)]
    for e, (i, j) in enumerate(edges):
        inc[i].append(e)
        inc[j].append(e)
    sols = []
    for t in range(tries * 50):
        ori = [rng.randint(0, 1) for _ in edges]
        d = [0] * n
        for (i, j), o in zip(edges, ori):
            d[i if o == 0 else j] += 1
        bad = {i for i in range(n) if d[i] != 2}
        it = 0
        while bad and it < 4000000:
            e = rng.choice(inc[rng.choice(tuple(bad))])
            i, j = edges[e]
            gain, lose = (j, i) if ori[e] == 0 else (i, j)     # flipping moves one donation from `lose` to `gain`
            dv = (abs(d[gain] + 1 - 2) + abs(d[lose] - 1 - 2)) - (abs(d[gain] - 2) + abs(d[lose] - 2))
            if dv <= 0 or rng.random() < 0.02:
                ori[e] ^= 1
                d[gain] += 1
                d[lose] -= 1
                for x in (i, j):
                    (bad.add if d[x] != 2 else bad.discard)(x)
            it += 1
        if not bad:
            sols.append(list(ori))
        if len(sols) >= tries:
            break
    if not sols:
        sys.exit("no valid proton orientation found")
    best = None
    for ori in sols:
        don = [[] for _ in range(n)]
        for (i, j), o in zip(edges, ori):
            don[i if o == 0 else j].append(j if o == 0 else i)
        hs_all, dip = [], [0.0, 0.0, 0.0]
        for i in range(n):
            hs = []
            for t in don[i]:
                v = unit(dict(nbr[i])[t])
                hs.append([O[i][k] + OH * v[k] for k in range(3)])
                for k in range(3):
                    dip[k] += 0.40 * OH * v[k]
            hs_all.append(hs)
        mag = math.sqrt(sum(x * x for x in dip))
        if best is None or mag < best[0]:
            best = (mag, hs_all)
    atoms = []
    for i in range(n):
        atoms.append(("O", list(O[i])))
        for h in best[1][i]:
            atoms.append(("H", h))
    return atoms, L


def liquid_box(n, L, seed, existing=None, zrange=None):
    """n H2O at random orientation in an orthorhombic periodic box L = (Lx, Ly, Lz); minimum-image O...O >= 2.6 A,
    other contacts >= 1.5 A. `existing` (list of molecules [O, H, H]) are obstacles of the packing, `zrange` limits the
    new O to z in [zlo, zhi). Claude Generated (Dec 2026)."""
    rng = random.Random(seed)

    def mi(p, q):
        return [(q[k] - p[k] + 0.5 * L[k]) % L[k] - 0.5 * L[k] for k in range(3)]

    mols, grid, guard = [], {}, 0
    cell = 4.0

    def key(p):
        return tuple(int((p[k] % L[k]) // cell) for k in range(3))

    ncell = [int(L[k] // cell) for k in range(3)]
    for m in (existing or []):
        grid.setdefault(tuple(min(int((m[0][k] % L[k]) // cell), ncell[k] - 1) for k in range(3)), []).append(m)
    while len(mols) < n:
        guard += 1
        if guard > 5000000:
            sys.exit("packing failed")
        p = [rng.uniform(0, L[k]) for k in range(3)]
        if zrange:
            p[2] = rng.uniform(zrange[0], zrange[1])
        m = water_at(p, rot_random(rng))
        ok = True
        kx, ky, kz = [min(int(p[k] // cell), ncell[k] - 1) for k in range(3)]
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for o in grid.get(((kx + dx) % ncell[0], (ky + dy) % ncell[1], (kz + dz) % ncell[2]), ()):
                        d = [mi(m[0], o[0])]
                        if math.dist([0, 0, 0], d[0]) < 2.6:
                            ok = False
                        else:
                            for aa in m:
                                for bb in o:
                                    if aa is m[0] and bb is o[0]:
                                        continue
                                    v = mi(aa, bb)
                                    if v[0] * v[0] + v[1] * v[1] + v[2] * v[2] < 2.25:
                                        ok = False
                        if not ok:
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            mols.append(m)
            grid.setdefault((kx, ky, kz), []).append(m)
    return [("O" if i == 0 else "H", a) for m in mols for i, a in enumerate(m)]


def slab_box(nx, ny, nz, nliq, seed, tries):
    """Ice-Ih slab (as ice_periodic) in the lower half of a box of twice the height, nliq random H2O in the upper half:
    two ice-liquid interfaces (z = Lz_ice and z = 0 = 2 Lz_ice). Returns (atoms, (Lx, Ly, 2 Lz_ice)); the first
    8 nx ny nz molecules are the ice. Claude Generated (Dec 2026)."""
    ice, L = ice_periodic(nx, ny, nz, seed, tries)
    Lb = (L[0], L[1], 2.0 * L[2])
    ice_m = [[a[1] for a in ice[i:i + 3]] for i in range(0, len(ice), 3)]
    liq = liquid_box(nliq, Lb, seed, existing=ice_m, zrange=(L[2] + 0.8, Lb[2] - 0.8))
    return ice + liq, Lb


def vapour(n, seed, radius):
    rng = random.Random(seed)
    mols = []
    guard = 0
    while len(mols) < n:
        guard += 1
        if guard > 2000000:
            sys.exit("packing failed")
        p = [rng.uniform(-radius, radius) for _ in range(3)]
        if sum(x * x for x in p) > radius * radius:
            continue
        if any(math.dist(p, o[0]) < 3.4 for o in mols):
            continue
        mols.append(water_at(p, rot_random(rng)))
    return [("O" if i == 0 else "H", a) for m in mols for i, a in enumerate(m)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=["ice", "droplet", "vapour", "seeded", "iceperiodic", "liquidbox", "slab"])
    ap.add_argument("n", type=int)
    ap.add_argument("out")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--radius", type=float, default=None)
    ap.add_argument("--tries", type=int, default=50)
    ap.add_argument("--core", type=int, default=24)
    ap.add_argument("--cells", default="6,3,4", help="iceperiodic: unit cells of 8 H2O along a, b, c")
    ap.add_argument("--box", default="", help="liquidbox: Lx,Ly,Lz in Angstrom")
    a = ap.parse_args()
    if a.kind == "ice":
        at = lattice_ice(a.n, a.seed, a.tries)
        cm = a.kind
    elif a.kind == "iceperiodic":
        nx, ny, nz = [int(v) for v in a.cells.split(",")]
        at, L = ice_periodic(nx, ny, nz, a.seed, a.tries)
        cm = "periodic ice Ih of %d H2O unitcell %.6f %.6f %.6f 90.0 90.0 90.0" % (len(at) // 3, L[0], L[1], L[2])
    elif a.kind == "slab":
        nx, ny, nz = [int(v) for v in a.cells.split(",")]
        at, L = slab_box(nx, ny, nz, a.n, a.seed, a.tries)
        cm = "periodic ice-liquid slab box of %d ice + %d liquid H2O unitcell %.6f %.6f %.6f 90.0 90.0 90.0" % (8 * nx * ny * nz, a.n, L[0], L[1], L[2])
    elif a.kind == "liquidbox":
        L = [float(v) for v in a.box.split(",")]
        at = liquid_box(a.n, L, a.seed)
        cm = "periodic liquid box of %d H2O unitcell %.6f %.6f %.6f 90.0 90.0 90.0" % (a.n, L[0], L[1], L[2])
    elif a.kind == "seeded":
        at, rc = seeded(a.n, a.core, a.seed, a.tries)
        cm = "ice core of %d H2O (radius %.1f A) in a liquid-like shell, total" % (a.core, rc)
    elif a.kind == "droplet":
        at, r = droplet(a.n, a.seed, a.radius)
        cm = "droplet radius %.2f A" % r
    else:
        at = vapour(a.n, a.seed, a.radius or 14.0)
        cm = "vapour"
    periodic = a.kind in ("iceperiodic", "liquidbox", "slab")
    # centre on the centroid of all atoms (not for periodic boxes: the coordinates stay inside the cell)
    c = [0.0, 0.0, 0.0] if periodic else [sum(x[1][k] for x in at) / len(at) for k in range(3)]
    with open(a.out, "w") as f:
        if periodic:
            f.write("%d\n%s seed %d, constructed (water_phase_gen.py), not optimised\n" % (len(at), cm, a.seed))
        else:
            f.write("%d\n%s of %d H2O, seed %d, constructed (water_phase_gen.py), not optimised\n" % (len(at), cm, a.n, a.seed))
        for e, p in at:
            f.write("%-2s %12.6f %12.6f %12.6f\n" % (e, p[0] - c[0], p[1] - c[1], p[2] - c[2]))


if __name__ == "__main__":
    main()
