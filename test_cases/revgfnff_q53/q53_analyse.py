#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q53; AI-generated, machine-run only, not reviewed).
"""Metrics M1-M4 of PREREG.md. usage: q53_analyse.py [LEVEL=T]   (reference part skipped if q53_ref_LEVEL.json is missing or incomplete)"""
import json, os, sys, numpy as np
from q53_orca import SYS, NAMES, RS, read_xyz
LV = sys.argv[1] if len(sys.argv) > 1 else 'T'
KC = 627.5095
MOD = ['gfnff', 'revgfnff', 'gfn2']; LAB = {'gfnff': 'gfnff', 'revgfnff': 'b2', 'gfn2': 'gfn2'}
OHCL = ['chcl3_oh2', 'ch3cl_oh2', 'ch2cl2_oh2']; CLH = OHCL + ['chcl3_chcl3']
runs = json.load(open('q53_models.json'))['runs']
ref = json.load(open(f'q53_ref_{LV}.json')) if os.path.exists(f'q53_ref_{LV}.json') else {}
TAGS = ['opt'] + [f's{k}' for k in range(9)]


def er(tag):
    d = ref.get(tag)
    if not d or any(d[x]['E'] is None or not d[x]['ok'] for x in d): return None
    return (d['ab']['E'] - d['a']['E'] - d['b']['E']) * KC


def em(tag, m, key='E'):
    r = runs[tag][m]; return (r['ab'][key] - r['a'][key] - r['b'][key]) * KC if all(r[p][key] is not None for p in r) else 0.0


def dist(n, t):
    S, X = read_xyz(f'geoms/{n}_{t}.xyz'); s = SYS[n]; return float(np.linalg.norm(X[s['ih']] - X[s['ix']]))


def spl(x, y):
    n = len(x); h = np.diff(x); A = np.zeros((n, n)); b = np.zeros(n); A[0, 0] = A[-1, -1] = 1
    for i in range(1, n - 1):
        A[i, i - 1], A[i, i], A[i, i + 1] = h[i - 1], 2 * (h[i - 1] + h[i]), h[i]; b[i] = 6 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
    M = np.linalg.solve(A, b); xs = np.linspace(x[0], x[-1], 1601); out = []
    for q in xs:
        i = min(max(np.searchsorted(x, q) - 1, 0), n - 2); t = q - x[i]; c = (y[i + 1] - y[i]) / h[i] - h[i] * (2 * M[i] + M[i + 1]) / 6
        out.append(y[i] + c * t + M[i] * t * t / 2 + (M[i + 1] - M[i]) * t ** 3 / (6 * h[i]))
    out = np.array(out); j = int(np.argmin(out)); return xs[j], out[j], j in (0, len(xs) - 1)


def curve(n, f):
    """returns r (sorted), values; f(tag) -> energy"""
    pts = []
    for t in TAGS:   # drop a point whose H...acceptor distance equals an earlier one within 1e-3 A (constrained optimum at 2.6 A = scan point)
        d_ = dist(n, t)
        if all(abs(d_ - p[0]) > 1e-3 for p in pts): pts.append((d_, f(f'{n}_{t}')))
    pts.sort()
    r = np.array([p[0] for p in pts]); v = np.array([p[1] for p in pts]); return r, v


ms = lambda v: f'{np.mean(v):+.2f} +- {np.std(v, ddof=1) if len(v) > 1 else float("nan"):.2f} (n={len(v)})'
md = json.load(open('q53_models.json'))['binary_md5']; print(f'binary md5 of the model runs: {md}\n')
print('## Contacts of the geometries (optimum H...acceptor A), all in kcal/mol')
print('## E_HB of the monomers (kcal/mol, must be ~0 for the Cl-acceptor argument of M4)')
for n in NAMES:
    t = f'{n}_opt'; print(f'- {n}: ' + '; '.join(f'{LAB[m]} E_HB(A) {runs[t][m]["a"]["E_HB"] * KC:+.3f} E_HB(B) {runs[t][m]["b"]["E_HB"] * KC:+.3f} E_HB,int {em(t, m, "E_HB"):+.2f} E_XB,int {em(t, m, "E_XB"):+.2f}' for m in MOD[:2]))
print('\n## Model E_int (kcal/mol) by H...acceptor distance (r in A, sorted; opt = optimum geometry)')
for n in NAMES:
    r = [dist(n, t) for t in TAGS]; order = np.argsort(r)
    print(f'- {n}: r = ' + ' '.join(f'{r[i]:.2f}' for i in order))
    for m in MOD: print(f'    {LAB[m]:6s} ' + ' '.join(f'{em(f"{n}_{TAGS[i]}", m):7.2f}' for i in order))
done = [n for n in NAMES if all(er(f'{n}_{t}') is not None for t in TAGS)]
print(f'\nReference {LV}: systems complete {len(done)}/{len(NAMES)}: {done}')
if not done: sys.exit()
print('\n## DLPNO E_int and model errors e = model - DLPNO (kcal/mol), per geometry')
D = {}
for n in done:
    r = [dist(n, t) for t in TAGS]; order = np.argsort(r); D[n] = {}
    print(f'- {n}: r = ' + ' '.join(f'{r[i]:.2f}' for i in order)); print('    DLPNO  ' + ' '.join(f'{er(f"{n}_{TAGS[i]}"):7.2f}' for i in order))
    for m in MOD: print(f'    e {LAB[m]:6s}' + ' '.join(f'{em(f"{n}_{TAGS[i]}", m) - er(f"{n}_{TAGS[i]}"):7.2f}' for i in order))
    t1 = max((ref[f'{n}_{t}'][x]['T1'] or 0) for t in TAGS for x in ('ab', 'a', 'b')); print(f'    max T1 {t1:.3f}')
print('\n## M1 well depth (natural cubic spline minimum over the 10 points of each curve) and errors')
dep = {}
for n in done:
    c = {'DLPNO': curve(n, er)}
    for m in MOD: c[m] = curve(n, lambda t, m=m: em(t, m))
    dep[n] = {k: spl(*v) for k, v in c.items()}
    print(f'- {n}: ' + '; '.join(f'{k} r_min {v[0]:.2f} E {v[1]:.2f}{" EDGE" if v[2] else ""}' for k, v in dep[n].items()))
E_OPT = {m: [em(f'{n}_opt', m) - er(f'{n}_opt') for n in done] for m in MOD}
E_2 = {m: [em(f'{n}_s2', m) - er(f'{n}_s2') for n in done] for m in MOD}
E_18 = {m: [em(f'{n}_s1', m) - er(f'{n}_s1') for n in done] for m in MOD}
E_D = {m: [dep[n][m][1] - dep[n]['DLPNO'][1] for n in done] for m in MOD}
for nm, E in (('(a) optimum geometry', E_OPT), ('(b) 2.0 A', E_2), ('(b2) 1.8 A', E_18), ('(c) well depth', E_D)):
    print(f'- all {len(done)} systems, {nm}: ' + '; '.join(f'{LAB[m]} {ms(E[m])}' for m in MOD))
print('\n## M2 (O-H...Cl systems: well depth; rule: gfnff and b2 mean >= 1.0 deeper than DLPNO AND mean |gfn2 - DLPNO| <= 1.0)')
oh = [n for n in OHCL if n in done]
if oh:
    dd = {m: [dep[n][m][1] - dep[n]['DLPNO'][1] for n in oh] for m in MOD}
    for m in MOD: print(f'- {LAB[m]}: well depth difference to DLPNO per system ' + ', '.join(f'{n} {x:+.2f}' for n, x in zip(oh, dd[m])) + f'; mean {np.mean(dd[m]):+.2f}, mean |.| {np.mean(np.abs(dd[m])):.2f} (n={len(oh)})')
    ok = np.mean(dd['gfnff']) <= -1.0 and np.mean(dd['revgfnff']) <= -1.0 and np.mean(np.abs(dd['gfn2'])) <= 1.0
    print(f'- M2 {"CONFIRMED" if ok else "NOT CONFIRMED"} (n={len(oh)})')
    print('  at the optimum geometry (r = 2.6 A, or free optimum): e ' + '; '.join(f'{LAB[m]} ' + ', '.join(f'{x:+.2f}' for x in [em(f"{n}_opt", m) - er(f"{n}_opt") for n in oh]) for m in MOD))
cl = [n for n in CLH if n in done]
print('\n## M3 (2.0 A point: gfnff e <= -3.0 in >= 3 of 4 Cl...H systems)')
for m in MOD: print(f'- {LAB[m]} e(2.0 A): ' + ', '.join(f'{n} {em(f"{n}_s2", m) - er(f"{n}_s2"):+.2f}' for n in cl) + ' ; e(1.8 A): ' + ', '.join(f'{n} {em(f"{n}_s1", m) - er(f"{n}_s1"):+.2f}' for n in cl))
for m in ('gfnff', 'revgfnff'):
    cnt = sum(em(f'{n}_s2', m) - er(f'{n}_s2') <= -3.0 for n in cl); print(f'- {LAB[m]}: {cnt} of {len(cl)} systems with e <= -3.0 -> ' + ('CONFIRMED' if cnt >= 3 and len(cl) == 4 else 'NOT CONFIRMED'))
print(f'- GFN2 within 3 kcal/mol of DLPNO at 2.0 A in {sum(abs(em(f"{n}_s2", "gfn2") - er(f"{n}_s2")) <= 3 for n in cl)} of {len(cl)}; DLPNO E_int(2.0 A): ' + ', '.join(f'{n} {er(f"{n}_s2"):+.2f}' for n in cl))
print('\n## M4 emulated hb_basicity_scale Cl:f (E_int - (1-f) E_HB,int), O-H...Cl systems only')
for m in ('gfnff', 'revgfnff'):
    for f in (0.5, 0.3):
        if not oh: break
        sc = lambda t, n=None: None
        def newcurve(n):
            return curve(n, lambda t: em(t, m) - (1 - f) * em(t, m, 'E_HB'))
        dn = [spl(*newcurve(n))[1] - dep[n]['DLPNO'][1] for n in oh]; do = [dep[n][m][1] - dep[n]['DLPNO'][1] for n in oh]
        e2n = [em(f'{n}_s2', m) - (1 - f) * em(f'{n}_s2', m, 'E_HB') - er(f'{n}_s2') for n in oh]; e2o = [em(f'{n}_s2', m) - er(f'{n}_s2') for n in oh]
        eon = [em(f'{n}_opt', m) - (1 - f) * em(f'{n}_opt', m, 'E_HB') - er(f'{n}_opt') for n in oh]; eoo = [em(f'{n}_opt', m) - er(f'{n}_opt') for n in oh]
        helps = np.mean(np.abs(dn)) < np.mean(np.abs(do)) and np.mean(np.abs(e2n)) <= np.mean(np.abs(e2o)) + 1.0
        print(f'- {LAB[m]} f={f}: depth e mean {np.mean(do):+.2f} -> {np.mean(dn):+.2f}, mean|e| {np.mean(np.abs(do)):.2f} -> {np.mean(np.abs(dn)):.2f}; opt-geometry mean|e| {np.mean(np.abs(eoo)):.2f} -> {np.mean(np.abs(eon)):.2f}; 2.0 A mean|e| {np.mean(np.abs(e2o)):.2f} -> {np.mean(np.abs(e2n)):.2f} (n={len(oh)}) -> ' + ('HELPS' if helps else 'DOES NOT HELP'))
        print('    per system depth e: ' + ', '.join(f'{n} {a:+.2f}->{b:+.2f}' for n, a, b in zip(oh, do, dn)))
