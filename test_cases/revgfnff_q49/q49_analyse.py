#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q49; AI-generated, machine-run only, not reviewed).
"""Metrics M1-M5 of PREREG.md. usage: q49_analyse.py [LEVEL_COMPLEX=T] [LEVEL_SCAN=T]"""
import json, sys, numpy as np
from q49_orca import NAMES, SCAN, RS
LC = sys.argv[1] if len(sys.argv) > 1 else 'T'; LS = sys.argv[2] if len(sys.argv) > 2 else LC
KC, KJ = 627.5095, 2625.4996
NSET = ['nh3', 'ch3nh2', 'me2nh', 'me3n', 'pyridine']; NALL = NSET + ['aniline']; OSET = ['h2o', 'ch3oh', 'me2o']; OALL = OSET + ['formamide']
MOD = ['gfnff', 'revgfnff', 'gfn2']
ref = {}
for L in sorted(set([LC, LS])): ref[L] = json.load(open(f'q49_ref_{L}.json'))
mod = json.load(open('q49_models.json')); runs = mod['runs']


def eint_ref(tag, L):
    d = ref[L].get(tag)
    if not d or any(d[x]['E'] is None for x in d): return None
    return (d['ab']['E'] - d['a']['E'] - d['b']['E']) * KC


def eint_mod(tag, m):
    r = runs[tag][m]; return (r['ab']['E'] - r['a']['E'] - r['b']['E']) * KC


def ehb_mod(tag, m):
    r = runs[tag][m]; return (r['ab']['E_HB'] - r['a']['E_HB'] - r['b']['E_HB']) * KC


def ms(v): v = np.array(v); return f'{v.mean():+.2f} +- {v.std(ddof=1) if len(v) > 1 else float("nan"):.2f} (n={len(v)})'


print(f'binary md5 of the model runs: {mod["binary_md5"]}')
print('\n## Complexes: E_int (kcal/mol), reference = DLPNO-CCSD(T) CP level', LC)
E = {n: eint_ref(n, LC) for n in NAMES}
print('| complex | DLPNO | gfnff | b2 | gfn2 | e gfnff | e b2 | e gfn2 | E_HB,int gfnff | E_HB,int b2 | T1 max |')
print('|---|---|---|---|---|---|---|---|---|---|---|')
for n in NAMES:
    if E[n] is None: print(f'| {n} | missing |'); continue
    t1 = max(ref[LC][n][x]['T1'] or 0 for x in ('ab', 'a', 'b'))
    print(f'| {n} | {E[n]:.2f} | ' + ' | '.join(f'{eint_mod(n, m):.2f}' for m in MOD) + ' | ' + ' | '.join(f'{eint_mod(n, m) - E[n]:+.2f}' for m in MOD)
          + f' | {ehb_mod(n, "gfnff"):.2f} | {ehb_mod(n, "revgfnff"):.2f} | {t1:.3f} |')
ok = [n for n in NAMES if E[n] is not None]
print('\n## M1 error e = E_int(model) - E_int(DLPNO), mean +- sd (kcal/mol); 1 kcal/mol = 4.184 kJ/mol')
for nm, S in (('N all', NALL), ('N set (no aniline)', NSET), ('O all', OALL), ('O set (no formamide)', OSET)):
    S = [n for n in S if n in ok]
    if S: print(f'- {nm}: ' + '; '.join(f'{m} {ms([eint_mod(n, m) - E[n] for n in S])}' for m in MOD))
print('\n## M2 (rule: mean e over N set <= -1.5 and >= 1.5 below mean e over O set)')
for m in ('gfnff', 'revgfnff'):
    eN = np.mean([eint_mod(n, m) - E[n] for n in NSET if n in ok]); eO = np.mean([eint_mod(n, m) - E[n] for n in OSET if n in ok])
    print(f'- {m}: mean e N set {eN:+.2f} (n={len([n for n in NSET if n in ok])}), O set {eO:+.2f} (n={len([n for n in OSET if n in ok])}), difference {eN - eO:+.2f}: ' + ('TRUE' if eN <= -1.5 and eN <= eO - 1.5 else 'FALSE'))
print('\n## M3 mean |e| of GFN2 (rule <= 1.0 kcal/mol)')
for nm, S in (('N all', NALL), ('O all', OALL)):
    S = [n for n in S if n in ok]; v = [abs(eint_mod(n, 'gfn2') - E[n]) for n in S]
    print(f'- {nm}: {np.mean(v):.2f} (n={len(v)}, max {max(v):.2f}): ' + ('TRUE' if np.mean(v) <= 1.0 else 'FALSE'))
print('\n## M4 emulation of the basicity scale (E_int - (1-f) E_HB,int; f = 0.5, aniline 0.15)')
for m in ('gfnff', 'revgfnff'):
    for nm, S in (('N all', NALL), ('N set', NSET)):
        S = [n for n in S if n in ok]
        old = [eint_mod(n, m) - E[n] for n in S]
        new = [eint_mod(n, m) - (1 - (0.15 if n == 'aniline' else 0.5)) * ehb_mod(n, m) - E[n] for n in S]
        print(f'- {m} {nm}: mean e {np.mean(old):+.2f} -> {np.mean(new):+.2f}, sd {np.std(old, ddof=1):.2f} -> {np.std(new, ddof=1):.2f} (n={len(S)}); per complex: '
              + ', '.join(f'{n} {o:+.2f}->{w:+.2f}' for n, o, w in zip(S, old, new)))


def spline_eval(x, y, xq):
    n = len(x); h = np.diff(x); A = np.zeros((n, n)); b = np.zeros(n); A[0, 0] = A[-1, -1] = 1
    for i in range(1, n - 1):
        A[i, i - 1], A[i, i], A[i, i + 1] = h[i - 1], 2 * (h[i - 1] + h[i]), h[i]; b[i] = 6 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
    M = np.linalg.solve(A, b); i = min(max(np.searchsorted(x, xq) - 1, 0), n - 2); t = xq - x[i]
    c = (y[i + 1] - y[i]) / h[i] - h[i] * (2 * M[i] + M[i + 1]) / 6
    return y[i] + c * t + M[i] * t * t / 2 + (M[i + 1] - M[i]) * t ** 3 / (6 * h[i])


def shape(r, e):
    r = np.array(r); e = np.array(e); i = int(np.argmin(e)); edge = i in (0, len(e) - 1); j = min(max(i, 1), len(e) - 2)
    c = np.polyfit(r[j - 1:j + 2], e[j - 1:j + 2], 2); rm = -c[1] / (2 * c[0]) if c[0] > 0 else r[i]
    em = np.polyval(c, rm) if c[0] > 0 else e[i]; rise = spline_eval(r, e, 1.25 * rm) - em
    return rm, em, rise, edge


print('\n## M5 curve shape (H...A scan, 7 points; r_min by 3-point parabola, rise = E(1.25 r_min) - E(r_min) by natural cubic spline)')
print('| acceptor | curve | r_min (A) | E(r_min) | rise | edge | r_min - ref (A) | rise / ref |')
print('|---|---|---|---|---|---|---|---|')
for n in SCAN:
    tags = [f'{n}_s{k}' for k in range(7)]
    if any(eint_ref(t, LS) is None for t in tags): print(f'| {n} | reference incomplete |'); continue
    cur = {'DLPNO ' + LS: [eint_ref(t, LS) for t in tags]}
    for m in MOD: cur[m] = [eint_mod(t, m) for t in tags]
    s0 = shape(RS, cur['DLPNO ' + LS])
    for k, v in cur.items():
        s = shape(RS, v); print(f'| {n} | {k} | {s[0]:.3f} | {s[1]:.2f} | {s[2]:.2f} | {"yes" if s[3] else "no"} | {s[0] - s0[0]:+.3f} | {s[2] / s0[2]:.2f} |')
    print('| | E_int by point (kcal/mol), H...A = ' + ' '.join(f'{r:.3f}' for r in RS) + ' | | | | | | |')
    for k, v in cur.items(): print(f'| | {k}: ' + ' '.join(f'{x:.2f}' for x in v) + ' | | | | | | |')

if LS != LC:
    print(f'\n## Calibration: aug-cc-pVDZ ({LS}) against aug-cc-pVTZ ({LC}) on the same curves (NH3, H2O; n = 2 curves, 7 points each)')
    for n in ('nh3', 'h2o'):
        tags = [f'{n}_s{k}' for k in range(7)]
        eT = [eint_ref(t, LC) for t in tags]; eD = [eint_ref(t, LS) for t in tags]
        if None in eT or None in eD: print(n, 'incomplete'); continue
        sT, sD = shape(RS, eT), shape(RS, eD)
        print(f'- {n}: E_int {LC}: ' + ' '.join(f'{x:.2f}' for x in eT) + f'; {LS}: ' + ' '.join(f'{x:.2f}' for x in eD)
              + f'; max |D - T| {max(abs(a - b) for a, b in zip(eT, eD)):.2f}; r_min {sT[0]:.3f} vs {sD[0]:.3f}; rise {sT[2]:.2f} vs {sD[2]:.2f} (ratio {sD[2] / sT[2]:.2f})')
