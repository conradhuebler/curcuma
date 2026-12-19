#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q38 preparation; AI-generated, not reviewed). Geometry-only check: the V-4 bridging count n_acc of
# every X-H hydrogen at f = 1.00 and 1.25 (rigid H move along X-H) for the planned K1 species whose r2SCAN-3c minimum exists in
# _q0_orca/jobs or test_cases/revgfnff_q15/runs_orca; atoms within two bonds of X (bond-detection rule 1.3 (R_i + R_j)) excluded.
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import q38_lib as L
Q0 = os.path.abspath(L.ROOT + '/../_q0_orca/jobs'); Q15 = L.ROOT + '/test_cases/revgfnff_q15/runs_orca'
SP = {'CH4': 'A8_CH4', 'C2H4': 'A9_C2H4', 'CH3O-': 'A8_CH3O_m', 'CH3S-': 'A8_CH3S_m', 'CH3NH-': 'A8b_CH3NH_m', 'NH3': 'A1h_mol_NH3',
      'CH3NH2': 'A1n_mol_CH3NH2', 'NH2-': 'A1n_ion_NH2', 'H2O': 'A1h_mol_H2O', 'CH3OH': 'A1_mol_CH3OH', 'OH-': 'A1_ion_OH',
      'H2S': 'A1h_mol_H2S', 'CH3SH': 'A1_mol_CH3SH', 'SH-': 'A1_ion_SH', 'PH3': 'A1h_mol_PH3', 'CH3PH2': 'A1n_mol_CH3PH2',
      'PH2-': 'A1n_ion_PH2', 'CH3PH-': 'A8b_CH3PH_m', 'CH2=CHPH2': 'A9_vinylPH2', 'HF': 'A1h_mol_HF', 'HCl': 'A1h_mol_HCl'}
def rd(p):
    t = open(p).read().splitlines(); n = int(t[0]); return [l.split()[0] for l in t[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in t[2:2 + n]])
items = [(k, f'{Q0}/{v}/inp.xyz') for k, v in SP.items()] + [('CH2=CHNH2', f'{Q15}/opt_vinylamine/inp.xyz')]
for name, p in items:
    if not os.path.exists(p): print(name, 'missing', p); continue
    sym, X = rd(p); Z = [L.EL.index(s.capitalize()) for s in sym]; n = len(Z); worst = (0.0, '')
    R = lambda a, b: 1.3 * (L.ATOMIC_RAD[Z[a] - 1] + L.ATOMIC_RAD[Z[b] - 1])
    for h in range(n):
        if Z[h] != 1: continue
        xa = min((k for k in range(n) if k != h and Z[k] > 1), key=lambda k: np.linalg.norm(X[k] - X[h]), default=None)
        if xa is None: continue
        nb1 = {k for k in range(n) if k != xa and np.linalg.norm(X[k] - X[xa]) < R(k, xa)}
        nbx = nb1 | {k for k in range(n) for j in nb1 if k != j and np.linalg.norm(X[k] - X[j]) < R(k, j)}
        for f in (1.00, 1.25, 1.60):
            Y = X.copy(); Y[h] = X[xa] + f * (X[h] - X[xa]); s = 0.0
            for k in range(n):
                if k in (h, xa) or Z[k] == 1 or k in nbx: continue
                rc = 1.78 * 4 / 3 * (L.COV_D3[0] + L.COV_D3[Z[k] - 1]); r = np.linalg.norm(Y[h] - Y[k])
                s += 0.5 * (1 + math.erf(-27.5 * (r - rc) / rc))
            if s > worst[0]: worst = (s, f'H{h + 1}-{sym[xa]}{xa + 1} f={f}')
    print(f'{name:10s} largest n_acc over all X-H and f in (1.00, 1.25, 1.60): {worst[0]:.3f} {worst[1]}')
