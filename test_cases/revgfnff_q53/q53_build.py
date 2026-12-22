#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q53; AI-generated, machine-run only, not reviewed).
"""Start geometries of the Q53 complexes. Fragment A first, fragment B last. Writes start/<name>.xyz and system table.
Coordinate of the scan: atom IH (index in A or B, a hydrogen) ... atom IX (acceptor in the other fragment); B moves rigidly along IH->IX."""
import os, subprocess, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
COV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.63, 'Cl': 0.99}
# name: (A smiles, B smiles, kind) ; kind says how B is placed
SYS = {
 'chcl3_oh2': ('ClC(Cl)Cl', 'O', 'cl_acc_water'),     # A = CHCl3 acceptor Cl, B = water donor H
 'ch3cl_oh2': ('CCl', 'O', 'cl_acc_water'),
 'ch2cl2_oh2': ('ClCCl', 'O', 'cl_acc_water'),
 'chcl3_chcl3': ('ClC(Cl)Cl', 'ClC(Cl)Cl', 'ch_cl'),  # A donor C-H, B acceptor Cl
 'chcl3_nh3': ('ClC(Cl)Cl', 'N', 'ch_n'),              # A donor C-H, B acceptor N
 'hcl_oh2': ('Cl', 'O', 'hcl_o'),                      # A donor H-Cl, B acceptor O
 'h2o_h2o': ('O', 'O', 'ho_o'),                        # A donor O-H, B acceptor O
}

def mono(smi):
    p = subprocess.run(['obabel', f'-:{smi}', '-oxyz', '--gen3d', '-h'], capture_output=True, text=True).stdout.splitlines()
    n = int(p[0]); return [l.split()[0] for l in p[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in p[2:2 + n]])

def nb(sym, X, a):
    return [b for b in range(len(sym)) if b != a and np.linalg.norm(X[a] - X[b]) < 1.25 * (COV[sym[a]] + COV[sym[b]])]

def rot_to(v_from, v_to):
    a = v_from / np.linalg.norm(v_from); b = v_to / np.linalg.norm(v_to); v = np.cross(a, b); c = a.dot(b)
    if np.linalg.norm(v) < 1e-9: return np.eye(3) if c > 0 else -np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]]); return np.eye(3) + K + K @ K / (1 + c)

def place(symA, XA, symB, XB, ia_axis_from, ia_axis_to, ih_B, ix_B, dist, donor_in_A):
    """Move B so that the donor-H...acceptor line is collinear with the given axis of A; B atom ih (donor in B) or ix (acceptor in B) at distance dist."""
    pass

def build(name):
    sA, sB, kind = SYS[name]; A, XA = mono(sA); B, XB = mono(sB)
    if kind in ('cl_acc_water', 'ch_cl'):
        # acceptor Cl: in A for cl_acc_water, in B for ch_cl
        if kind == 'cl_acc_water':
            icl = [i for i, s in enumerate(A) if s == 'Cl'][0]; c = nb(A, XA, icl)[0]; ax = XA[icl] - XA[c]; ax /= np.linalg.norm(ax)
            # water: donor H = first H, axis O->H
            io = B.index('O'); ih = [i for i, s in enumerate(B) if s == 'H'][0]; v = XB[ih] - XB[io]
            R = rot_to(v, -ax); XB = (XB - XB[ih]) @ R.T          # H at origin, O->H pointing along -ax, i.e. O side away from Cl
            XB = XB + XA[icl] + 2.45 * ax
            S = A + B; Y = np.vstack([XA, XB]); return S, Y, len(A), icl, len(A) + ih   # (ix = acceptor, ih = H)
        else:
            ih = A.index('H'); c = nb(A, XA, ih)[0]; ax = XA[ih] - XA[c]; ax /= np.linalg.norm(ax)
            icl = [i for i, s in enumerate(B) if s == 'Cl'][0]; cc = nb(B, XB, icl)[0]; v = XB[icl] - XB[cc]
            R = rot_to(v, -ax); XB = (XB - XB[icl]) @ R.T          # Cl at origin, C->Cl along -ax ... C side away from A
            XB = XB + XA[ih] + 2.7 * ax
            return A + B, np.vstack([XA, XB]), len(A), len(A) + icl, ih
    if kind == 'ch_n':
        ih = A.index('H'); c = nb(A, XA, ih)[0]; ax = XA[ih] - XA[c]; ax /= np.linalg.norm(ax)
        iN = B.index('N'); hs = [i for i, s in enumerate(B) if s == 'H']; lp = -np.sum([(XB[h] - XB[iN]) / np.linalg.norm(XB[h] - XB[iN]) for h in hs], axis=0)
        R = rot_to(lp, -ax); XB = (XB - XB[iN]) @ R.T + XA[ih] + 2.2 * ax
        return A + B, np.vstack([XA, XB]), len(A), len(A) + iN, ih
    if kind in ('hcl_o', 'ho_o'):
        dA = 'Cl' if kind == 'hcl_o' else 'O'
        idon = [i for i, s in enumerate(A) if s == dA][0]; ih = A.index('H'); ax = XA[ih] - XA[idon]; ax /= np.linalg.norm(ax)
        iO = B.index('O'); hs = [i for i, s in enumerate(B) if s == 'H']; lp = -np.sum([(XB[h] - XB[iO]) / np.linalg.norm(XB[h] - XB[iO]) for h in hs], axis=0)
        R = rot_to(lp, -ax); XB = (XB - XB[iO]) @ R.T + XA[ih] + 1.9 * ax
        return A + B, np.vstack([XA, XB]), len(A), len(A) + iO, ih

if __name__ == '__main__':
    os.makedirs(f'{HERE}/start', exist_ok=True); tab = {}
    for n in SYS:
        S, Y, na, ix, ih = build(n); N = len(S)
        d = min(np.linalg.norm(Y[i] - Y[j]) for i in range(na) for j in range(na, N) if {i, j} != {ix, ih})
        open(f'{HERE}/start/{n}.xyz', 'w').write(f'{N}\n{n} A=first {na} atoms, B=rest; scan atoms: H {ih + 1}, acceptor {ix + 1} (1-based)\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(S, Y)))
        tab[n] = {'na': na, 'ih': ih, 'ix': ix, 'natoms': N}; print(n, N, 'na', na, 'H', ih, S[ih], 'acc', ix, S[ix], f'dmin(other) {d:.2f}', f'd={np.linalg.norm(Y[ih]-Y[ix]):.2f}')
    json.dump(tab, open(f'{HERE}/systems.json', 'w'), indent=1)
