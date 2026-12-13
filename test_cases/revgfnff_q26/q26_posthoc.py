#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q26; AI-generated). POST HOC (not in PREREG, enters no rule): (1) gas-phase CH3NH- rise E(1.70)-E(1.50) from the Q15 curves
# (cubic spline on the 15 rigid frames, DLPNO and models, 1 species, n = 1); (2) correlation of model and reference rise over the 6 clusters.
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); Q15 = f'{HERE}/../revgfnff_q15'; KC = 627.5094740631
r = json.load(open(f'{Q15}/q15_ref.json')); s = r['species']['ch3nh_m']; f = np.array(r['f']); re_ = s['re']; x = f * re_
def at(x0, E):  # 4-point Lagrange (cubic) through the nearest grid points
    i = int(np.argsort(abs(x - x0))[:4].min()); idx = np.sort(np.argsort(abs(x - x0))[:4]); y = np.array(E)[idx] * KC; xs = x[idx]; v = 0.0
    for a in range(4):
        w = 1.0
        for b in range(4):
            if a != b: w *= (x0 - xs[b]) / (xs[a] - xs[b])
        v += w * y[a]
    return v
def rise(E): return float(at(1.70, E) - at(1.50, E))
print(f'gas-phase CH3NH- (n = 1 curve, Re {re_:.4f} A, rigid, r2SCAN-3c geometry): rise E(1.70)-E(1.50) kcal/mol')
print(f'  DLPNO {rise(s["E"]):.2f}')
m = json.load(open(f'{Q15}/q15_models.json'))['ch3nh_m']
for k in ('gfn2|fresh', 'gfnff|fresh', 'B0|fresh', 'B0_V1a|fresh'): print(f'  {k} {rise(m[k]["E"]):.2f}')
R = json.load(open(f'{HERE}/q26_results.json'))['clusters']; ref = np.array([c['ref']['rise170'] for c in R]); nh = np.array([c['n_HN'] for c in R])
print('hydrated cluster rises per cluster (ref):', ' '.join(f'{v:.2f}' for v in ref), ' n_HN', nh.tolist())
for arm in ('A', 'B'):
    y = np.array([c[arm]['rise170'] for c in R]); print(f'arm {arm}: spread (max-min) {y.max() - y.min():.2f}, Pearson r with ref {np.corrcoef(ref, y)[0, 1]:.2f} (n = 6)')
print(f'ref spread (max-min) {ref.max() - ref.min():.2f}; mean by n_HN: ' + ', '.join(f'{k}: {ref[nh == k].mean():.2f}' for k in sorted(set(nh))))

# (3) rigid 1D Boltzmann estimate P(r > 1.70) on each curve (no relaxation, no coupling; ratio model/reference is the point, not the absolute value)
G = np.array(json.load(open(f'{HERE}/q26_frames.json'))['grid']); KB = 0.0019872041
def prob(Ev, T):
    Gx = np.array([1.30, 1.35] + list(G)); ok = np.array([v is not None for v in Ev]); xs, ys = Gx[ok], np.array([v for v in Ev if v is not None])
    fine = np.arange(1.35, 1.9001, 0.0025); E = []
    for x0 in fine:
        idx = np.sort(np.argsort(abs(xs - x0))[:4]); v = 0.0
        for a in range(4):
            w = 1.0
            for b in range(4):
                if a != b: w *= (x0 - xs[idx[b]]) / (xs[idx[a]] - xs[idx[b]])
            v += w * ys[idx[a]]
        E.append(v)
    E = np.array(E); p = np.exp(-(E - E.min()) / (KB * T)); return float(p[fine > 1.70].sum() / p.sum())
for T in (800, 1000):
    pr = {a: np.array([prob(c[a]['E'], T) for c in R]) for a in ('ref', 'A', 'B')}
    print(f'P(r>1.70) rigid 1D Boltzmann, {T} K, per cluster (ref): ' + ' '.join(f'{v:.1e}' for v in pr['ref']))
    for a in ('A', 'B'):
        q = pr[a] / pr['ref']; print(f'   {a}/ref ratio per cluster: ' + ' '.join(f'{v:.2f}' for v in q) + f'  median {np.median(q):.2f} (n = 6)')
