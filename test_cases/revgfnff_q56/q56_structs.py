#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q56; AI-generated, machine-run only, not reviewed).
"""Q56 K-e: the counter-example set, fixed before the build (PREREG.md section 3). Writes runs/ke/*.xyz and runs/ke.json
(key -> file, charge, expectation ION | SAME | GUARD). Sources: Q55 runs/structures (copies of the Q2 structures and the
constructed small systems), GMTKN55 BH76 and IL16 of the revgfnff main checkout, and structures constructed here.
ION   = every isolated halogen carries -1.00 +- 0.01 (alkali +1.00 +- 0.01) with the switch
SAME  = gradient dump with the switch byte-identical to the dump without it
GUARD = abs(E_on - E_off) <= 0.25 abs(E_on(guard off) - E_off)   (contact guard; only if the unguarded effect is > 1 kcal/mol)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, f'{HERE}/../revgfnff_q55')
import q55_lib as L  # noqa: E402

ROOT = '/home/conrad/src/curcuma_branches/revgfnff/curcuma'
Q55 = f'{HERE}/../revgfnff_q55/runs'
D = f'{HERE}/runs/ke'; os.makedirs(D, exist_ok=True)
man = {}


def put(key, at, X, Q, expect, src):
    f = f'{D}/{key}.xyz'; L.wxyz(f, at, np.array(X, float), f'{key} charge {Q}')
    man[key] = dict(file=f, Q=Q, expect=expect, n=len(at), md5=L.md5(f), source=src)


def take(key, f, Q, expect):
    at, X = L.rxyz(f); put(key, at, X, Q, expect, f)


s55 = json.load(open(f'{Q55}/structures.json'))
for k, e in (('ideal_NH4p_Clm', 'ION'), ('ideal_MeNH3p_Clm', 'ION'), ('NaCl_r4p00', 'ION'), ('NaCl_r8p00', 'ION'), ('Clm_H2O', 'SAME'), ('Clm_H2O6', 'SAME')):
    take(k, s55[k]['file'], s55[k]['Q'], e)
take('h3o_cl_w30', f'{Q55}/k7/start.xyz', 0, 'ION')
take('IL16_008', f'{ROOT}/test_cases/GMTKN55-testset/IL16/008/struc.xyz', 0, 'ION')
for k in ('clch3clts', 'fch3fts', 'fch3clts', 'clch3clcomp', 'fch3fcomp', 'fch3clcomp1', 'fch3clcomp2'):
    take(f'BH76_{k}', f'{ROOT}/test_cases/GMTKN55-testset/BH76/{k}/struc.xyz', -1, 'SAME')
# constructed
c, s = np.cos(np.radians(120)), np.sin(np.radians(120))
ch3 = [[1.07, 0, 0], [1.07 * c, 1.07 * s, 0], [1.07 * c, -1.07 * s, 0]]
for X_, r in (('Br', 2.47), ('I', 2.70)):
    put(f'sn2ts_{X_}', [X_, 'C', 'H', 'H', 'H', X_], [[0, 0, r], [0, 0, 0]] + ch3 + [[0, 0, -r]], -1, 'SAME', 'constructed D3h, r(C-X) %.2f A' % r)
put('triple_Cl_4A', ['Cl', 'C', 'H', 'H', 'H', 'Cl'], [[0, 0, 4.0], [0, 0, 0]] + ch3 + [[0, 0, -4.0]], -1, 'SAME', 'constructed D3h, r(C-Cl) 4.00 A')
# SN2 transition state at a carbon that carries a hetero atom: BH76 clch3clts with one H replaced by NH2
at, X = L.rxyz(f'{ROOT}/test_cases/GMTKN55-testset/BH76/clch3clts/struc.xyz')
iC = at.index('C'); iH = at.index('H'); v = (X[iH] - X[iC]) / np.linalg.norm(X[iH] - X[iC])
ax = X[at.index('Cl')] - X[iC]; ax /= np.linalg.norm(ax); t = np.cross(v, ax); t /= np.linalg.norm(t)
N = X[iC] + 1.40 * v
hs = [N + 1.01 * (0.5 * v + 0.866 * (np.cos(a) * ax + np.sin(a) * t) * 1.0) / np.linalg.norm(0.5 * v + 0.866 * (np.cos(a) * ax + np.sin(a) * t)) for a in (0.5 * np.pi, 1.5 * np.pi)]
at2 = [a for i, a in enumerate(at) if i != iH] + ['N', 'H', 'H']; X2 = [x for i, x in enumerate(X) if i != iH] + [N] + hs
put('sn2ts_Cl_CH2NH2', at2, X2, -1, 'GUARD', 'constructed from BH76 clch3clts, one H replaced by NH2 (r(C-N) 1.40 A)')
# guanidinium chloride: planar C(NH2)3+, Cl in the plane on the bisector between two N-H
gat, gX = ['C'], [np.zeros(3)]
for a in (0, 120, 240):
    u = np.array([np.cos(np.radians(a)), np.sin(np.radians(a)), 0]); n = 1.33 * u; gat.append('N'); gX.append(n)
    for b in (a + 60, a - 60):
        gat.append('H'); gX.append(n + 1.01 * np.array([np.cos(np.radians(b)), np.sin(np.radians(b)), 0]))
gat.append('Cl'); gX.append(np.array([np.cos(np.radians(60)), np.sin(np.radians(60)), 0]) * 3.85)
put('guanidinium_Cl', gat, gX, 0, 'ION', 'constructed, planar, C...Cl 3.85 A')
# methylammonium with two chlorides (anion-rich, Q = -1): second Cl on a second N-H at the same H...Cl distance
at, X = L.rxyz(s55['ideal_MeNH3p_Clm']['file']); adj = L.adjacency(at, X)
iN = at.index('N'); iCl = at.index('Cl'); hN = [k for k in adj[iN] if at[k] == 'H']
d = [np.linalg.norm(X[k] - X[iCl]) for k in hN]; h1 = hN[int(np.argmin(d))]; h2 = [k for k in hN if k != h1][0]
u = (X[h2] - X[iN]) / np.linalg.norm(X[h2] - X[iN])
put('MeNH3p_2Clm', at + ['Cl'], list(X) + [X[h2] + min(d) * u], -1, 'ION', 'constructed from ideal_MeNH3p_Clm, second Cl on a second N-H')
# tert-butyl cation + Cl-: a carbenium salt; by design NOT made an ion pair (no host atom): stays as without the switch
tat, tX = ['C'], [np.zeros(3)]
for a in (0, 120, 240):
    u = np.array([np.cos(np.radians(a)), np.sin(np.radians(a)), 0]); cm = 1.46 * u; tat.append('C'); tX.append(cm)
    w = np.cross(u, [0, 0, 1])
    for hv in (0.36 * u + 1.03 * np.array([0, 0, 1.0]), 0.36 * u - 0.515 * np.array([0, 0, 1.0]) + 0.89 * w, 0.36 * u - 0.515 * np.array([0, 0, 1.0]) - 0.89 * w):
        tat.append('H'); tX.append(cm + 1.09 * hv / np.linalg.norm(hv))
tat.append('Cl'); tX.append(np.array([0, 0, -3.5]))
put('tBu_Cl_3p5A', tat, tX, 0, 'SAME', 'constructed, planar C(CH3)3, Cl 3.5 A below the central C')
json.dump(man, open(f'{HERE}/runs/ke.json', 'w'), indent=1)
for k, v in man.items():
    at, X = L.rxyz(v['file']); dm = min(np.linalg.norm(X[i] - X[j]) for i in range(len(at)) for j in range(i))
    print(f"{k:22s} n {v['n']:3d} Q {v['Q']:+d} {v['expect']:5s} min dist {dm:.2f} md5 {v['md5'][:8]}")
print(len(man), 'structures;', {e: sum(v['expect'] == e for v in man.values()) for e in ('ION', 'SAME', 'GUARD')})
