#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 14, 2026, RWP-Q F1.22; AI-generated, machine-run only, not reviewed).
"""F1.22 test structures (constructed, no optimisation): ion pairs and multi-site anions for rev_anion_hyb_protonated.

Writes plain xyz files into OUTDIR; scripts/structlib.py add puts them into test_cases/structures/ (provenance 'constructed').
  methoxide-na-6a / -12a       methoxide.r2scan3c unchanged + Na on the C-O axis, r(O...Na) = 6 / 12 A (q 0)
  methoxide-ammonium-6a        methoxide.r2scan3c + ammonium.ideal-td, N on the C-O axis, r(O...N) = 6 A (q 0)
  acetate-ammonium-6a          acetate (z-matrix: C-C 1.53, C-O 1.26, O-C-O 126, C-H 1.09, tetrahedral) + ammonium, r(C...N) = 6 A (q 0)
  glycine-zwitterion           NH3+-CH2-COO- (z-matrix: N-C 1.49, C-C 1.53, C-O 1.25, N-H 1.03, C-H 1.09), one fragment (q 0)
  ethanediolate                -O-CH2-CH2-O- anti (z-matrix: C-C 1.53, C-O 1.36, C-H 1.10), two equivalent alkoxide sites
usage: f122_build.py OUTDIR
"""
import math, os, sys
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LIB = f'{REPO}/test_cases/structures'


def read_xyz(p):
    L = open(p).read().split('\n'); n = int(L[0])
    return [(l.split()[0], np.array([float(x) for x in l.split()[1:4]])) for l in L[2:2 + n]]


def zmat(rows):
    """rows: (el, i_bond, r, i_angle, theta_deg, i_dihedral, phi_deg), indices 0-based into the atoms placed so far."""
    out = []
    for k, (el, a, r, b, th, c, ph) in enumerate(rows):
        if k == 0: out.append((el, np.zeros(3))); continue
        if k == 1: out.append((el, np.array([r, 0.0, 0.0]))); continue
        A, B = out[a][1], out[b][1]
        C = out[c][1] if k > 2 else B + np.array([0.0, 1.0, 0.0])
        th, ph = math.radians(th), math.radians(ph)
        bc = (A - B) / np.linalg.norm(A - B); nrm = np.cross(B - C, bc); nrm /= np.linalg.norm(nrm); m = np.cross(nrm, bc)
        d = np.array([-r * math.cos(th), r * math.sin(th) * math.cos(ph), r * math.sin(th) * math.sin(ph)])
        out.append((el, A + d[0] * bc + d[1] * m + d[2] * nrm))
    return out


def write(p, atoms):
    with open(p, 'w') as f:
        f.write(f'{len(atoms)}\n\n' + ''.join(f'{e} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n' for e, x in atoms))


def main(out):
    os.makedirs(out, exist_ok=True)
    meo = read_xyz(f'{LIB}/small/methoxide.r2scan3c.xyz'); nh4 = read_xyz(f'{LIB}/small/ammonium.ideal-td.xyz')
    o = meo[4][1]; axis = (o - meo[0][1]) / np.linalg.norm(o - meo[0][1])
    for d in (6, 12):
        write(f'{out}/methoxide-na-{d}a.xyz', meo + [('Na', o + d * axis)])
    write(f'{out}/methoxide-ammonium-6a.xyz', meo + [(e, x + o + 6 * axis) for e, x in nh4])
    T = 109.47
    ac = zmat([('C', 0, 0, 0, 0, 0, 0), ('C', 0, 1.53, 0, 0, 0, 0), ('O', 1, 1.26, 0, 117.0, 0, 0), ('O', 1, 1.26, 0, 117.0, 2, 180.0),
               ('H', 0, 1.09, 1, T, 2, 0.0), ('H', 0, 1.09, 1, T, 2, 120.0), ('H', 0, 1.09, 1, T, 2, -120.0)])
    cc = (ac[2][1] + ac[3][1]) / 2; ax = (cc - ac[0][1]) / np.linalg.norm(cc - ac[0][1])
    write(f'{out}/acetate-ammonium-6a.xyz', ac + [(e, x + ac[1][1] + 6 * ax) for e, x in nh4])
    gly = zmat([('N', 0, 0, 0, 0, 0, 0), ('C', 0, 1.49, 0, 0, 0, 0), ('C', 1, 1.53, 0, 111.0, 0, 0), ('O', 2, 1.25, 1, 117.0, 0, 0.0),
                ('O', 2, 1.25, 1, 117.0, 0, 180.0), ('H', 0, 1.03, 1, T, 2, 180.0), ('H', 0, 1.03, 1, T, 2, 60.0),
                ('H', 0, 1.03, 1, T, 2, -60.0), ('H', 1, 1.09, 2, T, 0, 120.0), ('H', 1, 1.09, 2, T, 0, -120.0)])
    write(f'{out}/glycine-zwitterion.xyz', gly)
    ed = zmat([('C', 0, 0, 0, 0, 0, 0), ('C', 0, 1.53, 0, 0, 0, 0), ('O', 0, 1.36, 1, 112.0, 0, 0), ('O', 1, 1.36, 0, 112.0, 2, 180.0),
               ('H', 0, 1.10, 1, T, 2, 120.0), ('H', 0, 1.10, 1, T, 2, -120.0), ('H', 1, 1.10, 0, T, 3, 120.0), ('H', 1, 1.10, 0, T, 3, -120.0)])
    write(f'{out}/ethanediolate.xyz', ed)
    # OH- in the water shell of cl_w30: Cl replaced by O, H at 0.97 A in the direction (of 2000 Fibonacci points) farthest
    # from every other atom; not equilibrated
    cw = read_xyz(f'{REPO}/test_cases/revgfnff_q7/structs/cl_w30.xyz')
    ic = [k for k, (e, _) in enumerate(cw) if e == 'Cl'][0]; c0 = cw[ic][1]
    others = np.array([x for k, (_, x) in enumerate(cw) if k != ic]); best, bd = None, -1.0
    for k in range(2000):
        z = 1 - 2 * (k + 0.5) / 2000; rr = math.sqrt(1 - z * z); ph = k * math.pi * (3 - math.sqrt(5))
        h = c0 + 0.97 * np.array([rr * math.cos(ph), rr * math.sin(ph), z]); dm = np.min(np.linalg.norm(others - h, axis=1))
        if dm > bd: best, bd = h, dm
    write(f'{out}/hydroxide-water30.xyz', [('O', c0), ('H', best)] + [a for k, a in enumerate(cw) if k != ic])
    for f in sorted(os.listdir(out)):
        A = read_xyz(f'{out}/{f}'); X = np.array([x for _, x in A])
        dmin = min(np.linalg.norm(X[i] - X[j]) for i in range(len(X)) for j in range(i))
        print(f, len(A), f'min distance {dmin:.3f} A')


if __name__ == '__main__':
    main(sys.argv[1])
