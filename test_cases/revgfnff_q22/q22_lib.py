#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q22; AI-generated, machine-run only, not reviewed). Criteria: PREREG.md.
"""Hessian reading, projection, frequencies, metrics (reference and model share every step)."""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(HERE); Q0 = os.path.abspath(f'{R}/../../_q0_orca/jobs')
K = 627.5094740631; B2A = 0.529177210903; A2B = 1 / B2A; CONV = 5140.4871   # cm^-1 per sqrt(Eh/(Bohr^2 amu))
ORDER = ['ch3nh_m', 'ch3nh2', 'ch3ph_m', 'ch3ph2', 'ch3o_m', 'ch3oh', 'ch3s_m', 'ch3sh', 'me2n_m', 'me2nh', 'n2h3_m', 'n2h4', 'vinylamide_m', 'vinylamine']
HS = {'ch3nh_m': 'A8b_CH3NH_m', 'ch3nh2': 'A1n_mol_CH3NH2', 'ch3ph_m': 'A8b_CH3PH_m', 'ch3ph2': 'A1n_mol_CH3PH2', 'ch3o_m': 'A8_CH3O_m', 'ch3oh': 'A1_mol_CH3OH', 'ch3s_m': 'A8_CH3S_m',
      'ch3sh': 'A1_mol_CH3SH', 'me2n_m': 'A9_Me2N', 'me2nh': 'A9_Me2NH', 'n2h3_m': 'H13_N2H3_A', 'n2h4': 'H13b_N2H3_HA'}
ref = json.load(open(f'{R}/revgfnff_q15/q15_ref.json')); META = json.load(open(f'{R}/revgfnff_q15/frames/meta.json'))['species']
def hess_path(sp): return f'{Q0}/{HS[sp]}/inp.hess' if sp in HS else f'{R}/revgfnff_q15/runs_orca/opt_{sp}/inp.hess'

def read_hess(path):
    L = open(path).read().split('\n'); i = L.index('$hessian'); n = int(L[i + 1]); H = np.zeros((n, n)); i += 2; done = 0
    while done < n:
        cols = [int(x) for x in L[i].split()]; i += 1
        for r in range(n): p = L[i + r].split(); H[int(p[0]), cols] = [float(x) for x in p[1:]]
        i += n; done += len(cols)
    j = L.index('$atoms'); na = int(L[j + 1]); sym = []; m = []; X = []
    for a in range(na):
        p = L[j + 2 + a].split(); sym.append(p[0]); m.append(float(p[1])); X.append([float(x) for x in p[2:5]])
    k = L.index('$vibrational_frequencies'); nf = int(L[k + 1]); fr = np.array([float(L[k + 2 + a].split()[1]) for a in range(nf)])
    return H, sym, np.array(m), np.array(X), fr          # H Eh/Bohr^2, X Bohr

def tr_basis(X, m):
    """Mass-weighted orthonormal translations + rotations (Eckart), 3N x 6 (rank may be 5 for linear)."""
    n = len(m); com = (m[:, None] * X).sum(0) / m.sum(); Y = X - com; D = np.zeros((3 * n, 6))
    for a in range(n):
        sm = np.sqrt(m[a])
        for c in range(3): D[3 * a + c, c] = sm
        # rotation about x,y,z: d = e_k x Y
        for k in range(3):
            e = np.zeros(3); e[k] = 1; D[3 * a:3 * a + 3, 3 + k] = sm * np.cross(e, Y[a])
    q, s, _ = np.linalg.svd(D, full_matrices=False); return q[:, s > 1e-8 * s[0]]

def vib(H, X, m):
    """H Eh/Bohr^2 (3N x 3N), X Bohr, m amu. Returns (freq cm^-1 ascending, imaginary negative; vectors v (mass-weighted, 3N x (3N-6)); Cartesian displacement l)."""
    n = len(m); M = np.repeat(m, 3); Hm = 0.5 * (H + H.T) / np.sqrt(np.outer(M, M))
    T = tr_basis(X, m); P = np.eye(3 * n) - T @ T.T; Hp = P @ Hm @ P
    w, V = np.linalg.eigh(Hp)
    # drop the projected-out (near-zero, in the T/R space) eigenvectors: those with the largest overlap with T
    ov = np.linalg.norm(T.T @ V, axis=0); keep = np.argsort(ov)[:3 * n - T.shape[1]]; keep = keep[np.argsort(w[keep])]
    w = w[keep]; V = V[:, keep]; nu = np.sign(w) * np.sqrt(np.abs(w)) * CONV
    L = V / np.sqrt(M)[:, None]; L /= np.linalg.norm(L, axis=0); return nu, V, L

def krr(H, X, i, j, mv):
    e = (X[j] - X[i]) / np.linalg.norm(X[j] - X[i]); u = np.zeros(3 * len(X))
    for a in mv: u[3 * a:3 * a + 3] = e
    return float(u @ H @ u) * K / B2A ** 2          # kcal/mol/Angstrom^2

def bvec(X, i, j):
    e = (X[j] - X[i]) / np.linalg.norm(X[j] - X[i]); b = np.zeros(3 * len(X)); b[3 * i:3 * i + 3] = -e; b[3 * j:3 * j + 3] = e; return b

def stretch(H, X, m, i, j):
    nu, V, L = vib(H, X, m); b = bvec(X, i, j); ov = np.abs(b @ L) / np.linalg.norm(b); k = int(np.argmax(ov))
    F = b @ H @ b; G = 1 / m[i] + 1 / m[j]; nss = np.sign(F) * np.sqrt(abs(F * G)) * CONV
    return nu[k], float(ov[k]), k, nu, float(nss)
