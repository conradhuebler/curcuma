"""Generator of the synthetic structures for the locality scenarios (not committed as files; seeded, reproducible).

Claude Generated (Dec 2026), AI-written, machine-run only; not reviewed by a human.
  diamond_<R>   hydrogen-terminated diamond nanocrystal, ONE covalent fragment, compact 3D (worst case for the
                algebraic tail of the constrained inverse K); R = carving radius in Angstrom
  graphene_<n>  hydrogen-terminated graphene patch n x n hexagons, ONE fragment, compact 2D
  waterbox_<s>  s x s x s waters, random orientation, 3.104 A lattice (about 1 g/cm3), many neutral fragments
  dilute_<s>    s x s x s waters on an 8 A lattice (vacuum between the molecules)
Geometries are NOT relaxed: only the EEQ matrix A (geometry and topology) matters for the measurement, but
GFN-FF energies/charges of these structures must not be quoted as chemistry.

Usage: python gen_scenarios.py OUTDIR            (needs numpy and scipy)
"""
import os
import sys

import numpy as np
from scipy.spatial import cKDTree


def write_xyz(path, el, X, comment):
    with open(path, "w") as f:
        f.write(f"{len(el)}\n{comment}\n")
        for e, x in zip(el, X):
            f.write(f"{e} {x[0]:.8f} {x[1]:.8f} {x[2]:.8f}\n")


def diamond(Rc, a=3.567, ch=1.09):
    """Carve a sphere of radius Rc (A) from the diamond lattice, drop atoms with < 2 C neighbours, cap with H."""
    n = int(Rc / a) + 2
    sites = {}
    fcc = [(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)]
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            for k in range(-n, n + 1):
                for t in fcc:
                    pa = (4 * i + t[0], 4 * j + t[1], 4 * k + t[2])
                    sites[pa] = "A"
                    sites[(pa[0] + 1, pa[1] + 1, pa[2] + 1)] = "B"
    vecA = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    keep = {p for p in sites if np.linalg.norm(np.array(p) * a / 4.0) < Rc}
    while True:
        drop = set()
        for p in keep:
            vs = vecA if sites[p] == "A" else [tuple(-c for c in v) for v in vecA]
            nb = sum(1 for v in vs if (p[0] + v[0], p[1] + v[1], p[2] + v[2]) in keep)
            if nb < 2:
                drop.add(p)
        if not drop:
            break
        keep -= drop
    C = []
    H = []
    for p in sorted(keep):
        vs = vecA if sites[p] == "A" else [tuple(-c for c in v) for v in vecA]
        pos = np.array(p) * a / 4.0
        C.append(pos)
        for v in vs:
            if (p[0] + v[0], p[1] + v[1], p[2] + v[2]) not in keep:
                u = np.array(v, float) / np.sqrt(3.0)
                H.append(pos + ch * u)
    C = np.array(C)
    H = np.array(H)
    # drop capping hydrogens that sit closer than 1.3 A to another H (concave corners)
    if len(H) > 1:
        t = cKDTree(H)
        bad = set()
        for i, j in t.query_pairs(1.3):
            bad.add(max(i, j))
        H = np.array([h for i, h in enumerate(H) if i not in bad])
    el = ["C"] * len(C) + ["H"] * len(H)
    return el, np.vstack([C, H])


def graphene(n, dcc=1.42, ch=1.09):
    """Rectangular graphene patch of about n x n hexagons, edge carbons capped with one H pointing outward."""
    a1 = np.array([np.sqrt(3) * dcc, 0.0])
    a2 = np.array([np.sqrt(3) / 2 * dcc, 1.5 * dcc])
    basis = [np.array([0.0, 0.0]), np.array([np.sqrt(3) / 2 * dcc, 0.5 * dcc])]
    pts = []
    for i in range(n):
        for j in range(n):
            for b in basis:
                pts.append(i * a1 + j * a2 + b)
    P = np.array(pts)
    while True:
        t = cKDTree(P)
        cnt = np.array([len(t.query_ball_point(p, dcc * 1.1)) - 1 for p in P])
        if (cnt >= 2).all():
            break
        P = P[cnt >= 2]
    t = cKDTree(P)
    H = []
    for i, p in enumerate(P):
        nb = [j for j in t.query_ball_point(p, dcc * 1.1) if j != i]
        if len(nb) == 2:
            v = sum((P[j] - p) / np.linalg.norm(P[j] - p) for j in nb)
            u = -v / np.linalg.norm(v)
            H.append(p + ch * u)
    H = np.array(H)
    Pxyz = np.hstack([P, np.zeros((len(P), 1))])
    Hxyz = np.hstack([H, np.zeros((len(H), 1))])
    return ["C"] * len(P) + ["H"] * len(H), np.vstack([Pxyz, Hxyz])


def waters(side, spacing, seed=0, jitter=0.15):
    rng = np.random.default_rng(seed)
    th = np.deg2rad(104.52) / 2
    d = 0.9572
    loc = np.array([[0, 0, 0], [d * np.sin(th), 0, d * np.cos(th)], [-d * np.sin(th), 0, d * np.cos(th)]])
    el, X = [], []
    for a in range(side):
        for b in range(side):
            for c in range(side):
                cen = np.array([a, b, c]) * spacing + rng.normal(0, jitter, 3)
                for _ in range(200):
                    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
                    m = loc @ Q.T + cen
                    if not X or np.min(np.linalg.norm(np.array(X)[:, None, :] - m[None, :, :], axis=2)) > 1.55:
                        break
                el += ["O", "H", "H"]
                X += list(m)
    return el, np.array(X)


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for Rc in (6.0, 9.0, 13.0, 17.0, 22.0):
        el, X = diamond(Rc)
        write_xyz(f"{out}/diamond_{int(Rc)}.xyz", el, X, f"id=diamond_{int(Rc)} charge=0 spin=0 source=generated gen_scenarios.py unrelaxed")
        print(f"diamond_{int(Rc)}: {len(el)} atoms")
    for n in (5, 9, 14, 22, 30):
        el, X = graphene(n)
        write_xyz(f"{out}/graphene_{n}.xyz", el, X, f"id=graphene_{n} charge=0 spin=0 source=generated gen_scenarios.py unrelaxed")
        print(f"graphene_{n}: {len(el)} atoms")
    for s in (4, 6, 8, 10, 12, 14):
        el, X = waters(s, 3.104)
        write_xyz(f"{out}/waterbox_{s}.xyz", el, X, f"id=waterbox_{s} charge=0 spin=0 source=generated gen_scenarios.py unrelaxed")
        print(f"waterbox_{s}: {len(el)} atoms")
    el, X = waters(7, 8.0)
    write_xyz(f"{out}/dilute_7.xyz", el, X, "id=dilute_7 charge=0 spin=0 source=generated gen_scenarios.py unrelaxed")
    print(f"dilute_7: {len(el)} atoms")


if __name__ == "__main__":
    main()
