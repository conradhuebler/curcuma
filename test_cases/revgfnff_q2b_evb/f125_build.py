#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP-Q F1.25 part B; AI-generated, machine-run only, not reviewed).
"""F1.25 part B start structures (constructed, not equilibrated), procedure of f122_build.py (OH- in the cl_w30 shell):
  amide-water30         cl_w30 with Cl -> N of NH2- (N-H 1.03 A, H-N-H 103 deg), orientation of 4000 Fibonacci axes x 36
                        spins that maximises the smallest distance to the water atoms (q -1, 93 atoms)
  methylamide-water25   CH3NH- (C-N 1.46, N-H 1.03, C-H 1.10, C-N-H 105 deg, tetrahedral CH3) with N at the Cl site; the 5 waters
                        closest to the anion (smallest atom-atom distance after a first orientation search) removed, orientation
                        searched again (q -1, 81 atoms)
  nh3-hydroxide-water6  hydroxide-water30: the water whose H is closest to the O of OH- becomes NH3 (O -> N at its place,
                        both H kept, third H tetrahedral), plus the 6 other waters closest to the N...O midpoint (q -1, 24 atoms);
                        start of the relaxed GFN2 scan in f125_scan.py (xtb 6.7.1), not used as is
usage: f125_build.py OUTDIR
"""
import math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from f122_build import read_xyz, write, zmat  # noqa: E402


def rot(axis, ang):
    a = axis / np.linalg.norm(axis); K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    return np.eye(3) + math.sin(ang) * K + (1 - math.cos(ang)) * K @ K


def orient(frag, centre, others, nax=4000, nspin=36):
    """frag: list (el, x) with the anchor atom at 0; best rotation (max of the smallest distance to others)."""
    X = np.array([x for _, x in frag]); X = X - X[0]; best, bd = None, -1.0
    for k in range(nax):
        z = 1 - 2 * (k + 0.5) / nax; rr = math.sqrt(1 - z * z); ph = k * math.pi * (3 - math.sqrt(5))
        ax = np.array([rr * math.cos(ph), rr * math.sin(ph), z])
        # rotate the frame so that its first bond points along ax, then spin about ax
        b = X[1] / np.linalg.norm(X[1]); c = np.cross(b, ax)
        R0 = rot(c, math.acos(max(-1, min(1, b @ ax)))) if np.linalg.norm(c) > 1e-9 else (np.eye(3) if b @ ax > 0 else -np.eye(3))
        for s in range(nspin):
            Y = (rot(ax, 2 * math.pi * s / nspin) @ R0 @ X.T).T + centre
            d = np.min(np.linalg.norm(others[None, :, :] - Y[:, None, :], axis=2))
            if d > bd: best, bd = Y, d
    return [(e, best[i]) for i, (e, _) in enumerate(frag)], bd


def main(out):
    os.makedirs(out, exist_ok=True)
    cw = read_xyz(f'{REPO}/test_cases/revgfnff_q7/structs/cl_w30.xyz')
    ic = [k for k, (e, _) in enumerate(cw) if e == 'Cl'][0]; c0 = cw[ic][1]
    wat = [a for k, a in enumerate(cw) if k != ic]; W = np.array([x for _, x in wat])
    nh2 = zmat([('N', 0, 0, 0, 0, 0, 0), ('H', 0, 1.03, 0, 0, 0, 0), ('H', 0, 1.03, 1, 103.0, 0, 0)])
    a, d = orient(nh2, c0, W); write(f'{out}/amide-water30.xyz', a + wat); print('amide-water30 min contact', round(d, 3))
    T = 109.47
    mna = zmat([('N', 0, 0, 0, 0, 0, 0), ('C', 0, 1.46, 0, 0, 0, 0), ('H', 0, 1.03, 1, 105.0, 0, 0),
                ('H', 1, 1.10, 0, T, 2, 60.0), ('H', 1, 1.10, 0, T, 2, 180.0), ('H', 1, 1.10, 0, T, 2, -60.0)])
    a, _ = orient(mna, c0, W, 1000, 12); A = np.array([x for _, x in a])
    mol = [wat[3 * k:3 * k + 3] for k in range(len(wat) // 3)]
    assert all(m[0][0] == 'O' for m in mol), 'cl_w30 water order O H H expected'
    dm = [np.min(np.linalg.norm(A[None, :, :] - np.array([x for _, x in m])[:, None, :], axis=2)) for m in mol]
    keep = [m for k, m in enumerate(mol) if k not in set(np.argsort(dm)[:5])]; wat25 = [x for m in keep for x in m]
    a, d = orient(mna, c0, np.array([x for _, x in wat25])); write(f'{out}/methylamide-water25.xyz', a + wat25)
    print('methylamide-water25 min contact', round(d, 3))
    ow = read_xyz(f'{REPO}/test_cases/structures/clusters/hydroxide-water30.xyz')
    oh = ow[:2]; mo = [ow[2 + 3 * k:5 + 3 * k] for k in range((len(ow) - 2) // 3)]
    assert oh[0][0] == 'O' and all(m[0][0] == 'O' for m in mo)
    dist = [min(np.linalg.norm(m[1][1] - oh[0][1]), np.linalg.norm(m[2][1] - oh[0][1])) for m in mo]; j = int(np.argmin(dist))
    n, h1, h2 = mo[j][0][1], mo[j][1][1], mo[j][2][1]
    u1, u2 = (h1 - n) / np.linalg.norm(h1 - n), (h2 - n) / np.linalg.norm(h2 - n)
    bis = -(u1 + u2); bis /= np.linalg.norm(bis); pn = np.cross(u1, u2); pn /= np.linalg.norm(pn)
    h3 = n + 1.02 * (0.33 * bis + 0.94 * pn) / np.linalg.norm(0.33 * bis + 0.94 * pn)   # roughly tetrahedral; GFN2 relaxes it
    nh3 = [('N', n), ('H', n + 1.02 * u1), ('H', n + 1.02 * u2), ('H', h3)]
    mid = (n + oh[0][1]) / 2; rest = [m for k, m in enumerate(mo) if k != j]
    rest.sort(key=lambda m: np.linalg.norm(m[0][1] - mid))
    cl = nh3 + oh + [x for m in rest[:6] for x in m]
    write(f'{out}/nh3-hydroxide-water6.xyz', cl)
    X = np.array([x for _, x in cl]); print('nh3-hydroxide-water6 min distance', round(min(np.linalg.norm(X[i] - X[k]) for i in range(len(X)) for k in range(i)), 3),
                                          'N...O', round(float(np.linalg.norm(n - oh[0][1])), 3), 'water index', j)


if __name__ == '__main__':
    main(sys.argv[1])
