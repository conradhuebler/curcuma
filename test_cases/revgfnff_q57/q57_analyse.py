#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q57; AI-generated, machine-run only, not reviewed). Criteria of PREREG.md.
import csv, json, sys, os, re, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); Q54 = os.path.join(os.path.dirname(HERE), 'revgfnff_q54'); sys.path.insert(0, Q54)
from q54_common import OLD, NEW, CLASS, Q49
KC = 627.5095
ref = json.load(open(f'{Q49}/q49_ref_T.json')); ref.update(json.load(open(f'{Q54}/q54_ref_T.json')))
runs = json.load(open(f'{Q54}/q54_models.json'))['runs']
TAGS = list(OLD) + list(NEW)
def eref(n): d = ref[n]; return (d['ab']['E'] - d['a']['E'] - d['b']['E']) * KC
def emod(n, m): r = runs[n][m]; return (r['ab']['E'] - r['a']['E'] - r['b']['E']) * KC
def hbint(n, m): r = runs[n][m]; return (r['ab']['E_HB'] - r['a']['E_HB'] - r['b']['E_HB']) * KC
def load(n, m):
    L = open(f'{HERE}/runs/{n}_{m}.csv').read().splitlines(); hdr = L[0].split(); rows = list(csv.DictReader(L[1:]))
    return float(hdr[1]), float(hdr[3]), [{k: float(v) for k, v in r.items()} for r in rows]
def main_triple(rows):
    c = [r for r in rows if r['Zi'] == 8 and r['Zk'] == 7]; return min(c, key=lambda r: r['E'])
def factors(r):
    f = {'f_bas': r['basB'], 'f_QB': r['QB'], 'f_acc': r['basB'] * r['QB'], 'f_aci': r['acA'], 'f_QA': r['QA'], 'f_QH': r['QH'], 'f_don': r['acA'] * r['QA'] * r['QH'],
         'f_rad': r['rdamp'], 'f_ang': r['doutl'] * r['onb'] * r['olp']}
    f['f_geo'] = f['f_rad'] * f['f_ang']; return f
def r2(x, y): c = np.corrcoef(x, y)[0, 1]; return c * c
def loo_q2(x, y):
    n = len(y); P = 0.0
    for i in range(n):
        o = np.arange(n) != i; b, a = np.polyfit(x[o], y[o], 1); P += (y[i] - (a + b * x[i])) ** 2
    return 1 - P / ((y - y.mean()) ** 2).sum()
def spearman(x, y):
    rx = np.argsort(np.argsort(x)); ry = np.argsort(np.argsort(y)); return np.corrcoef(rx, ry)[0, 1]
def run(m, out):
    P = lambda s='': (print(s), out.write(s + '\n'))
    e = np.array([emod(n, m) - eref(n) for n in TAGS]); N = len(e)
    # integrity checks
    mx_sum = 0; mx_prod = 0; hb_mine = []; trip = []; ntr = []
    for n in TAGS:
        etot, hbterm, rows = load(n, m)
        mx_sum = max(mx_sum, abs(sum(r['E'] for r in rows) - hbterm), abs(etot - runs[n][m]['ab']['E']), abs(hbterm - runs[n][m]['ab']['E_HB']))
        t = main_triple(rows); trip.append(t); ntr.append(sum(1 for r in rows if r['Zi'] == 8 and r['Zk'] == 7 and abs(r['E']) > 1e-6))
        base = -t['rdamp'] * t['QH'] * t['doutl'] * t['onb'] * t['olp'] * t['acA'] * t['basB'] * t['QA'] * t['QB'] * t['gs']
        mx_prod = max(mx_prod, abs(t['E'] / base - 1) if t['case'] in (2, 4) else 9)
    P(f'## {m}: n = {N}; max |sum triples - H-bond term|, |E_tot - json|, |H-bond - json| = {mx_sum:.2e} Eh; max |E / product of factors - 1| main triple = {mx_prod:.2e}')
    P(f'main triple cases: ' + ', '.join(f'{c}: {sum(1 for t in trip if t["case"] == c)}' for c in (2, 3, 4)) + f'; O...N triples with |E| > 1e-6 Eh per complex: median {np.median(ntr):.0f}, max {max(ntr)}')
    Em = np.array([t['E'] * KC for t in trip]); Eh = np.array([hbint(n, m) for n in TAGS])
    P(f'main-triple energy: mean {Em.mean():.2f}, sd {Em.std(ddof=1):.2f}; E_HB,int mean {Eh.mean():.2f}, sd {Eh.std(ddof=1):.2f}; e mean {e.mean():+.2f}, sd {e.std(ddof=1):.2f} (kcal/mol, n = {N})')
    F = [factors(t) for t in trip]; names = list(F[0]); X = {k: np.array([f[k] for f in F]) for k in names}
    res = {}; rs = np.random.RandomState(1); bidx = [rs.randint(0, N, N) for _ in range(2000)]
    excl = [k for k in names if X[k].std(ddof=1) < 1e-9]; cand = [k for k in names if k not in excl]
    P('excluded (sd < 1e-9): ' + (', '.join(f'{k}={X[k][0]:.4g}' for k in excl) or 'none'))
    P('\n| factor | mean | sd | cv | R^2 | Q^2 (LOO) | boot 2.5 % | boot 97.5 % | Spearman | slope b (kcal/mol per unit) | n |\n|---|---|---|---|---|---|---|---|---|---|---|')
    for k in cand:
        x = X[k]; R = r2(x, e); Q = loo_q2(x, e); bs = [r2(x[i], e[i]) for i in bidx if x[i].std() > 0 and e[i].std() > 0]
        lo, hi = np.percentile(bs, [2.5, 97.5]); b = np.polyfit(x, e, 1)[0]; sp = spearman(x, e)
        res[k] = dict(R2=R, Q2=Q, lo=lo, hi=hi, sp=sp)
        P(f'| {k} | {x.mean():.4g} | {x.std(ddof=1):.3g} | {x.std(ddof=1) / abs(x.mean()):.2f} | {R:.3f} | {Q:+.3f} | {lo:.3f} | {hi:.3f} | {sp:+.2f} | {b:+.3g} | {N} |')
    mx = max(res[k]['R2'] for k in cand); rp = np.random.RandomState(1); cnt = 0
    for _ in range(20000):
        ep = rp.permutation(e); cnt += max(r2(X[k], ep) for k in cand) >= mx
    pperm = (1 + cnt) / 20001
    best = max(cand, key=lambda k: res[k]['Q2'])
    P(f'\nK = {len(cand)} tested factors; max R^2 = {mx:.3f} ({max(cand, key=lambda k: res[k]["R2"])}); permutation p of the max over K = {pperm:.4f} (20000, seed 1)')
    ok = [k for k in cand if res[k]['R2'] >= 0.70 and res[k]['Q2'] >= 0.60 and res[k]['lo'] >= 0.50 and pperm <= 0.05]
    P(f'criteria 1-4 met by: {ok if ok else "no factor"}; best Q^2: {best} ({res[best]["Q2"]:+.3f})')
    P(f'reference: R^2 of e on E_HB,int = {r2(Eh, e):.3f} (Q^2 {loo_q2(Eh, e):+.3f}), on main-triple energy = {r2(Em, e):.3f} (Q^2 {loo_q2(Em, e):+.3f}), n = {N}')
    return e, X, Em, Eh, trip
out = open(f'{HERE}/q57_analyse.out', 'w')
res = {}
for m in ('gfnff', 'revgfnff'): res[m] = run(m, out); out.write('\n'); print()
# per-complex table (gfnff)
e, X, Em, Eh, trip = res['gfnff']
print('\n## per complex (gfnff): class, e, E_HB,int, E_main, case, basB, QB, QA, QH, rdamp(1/Bohr^3), f_ang, r(H...N) A')
out.write('\n## per complex (gfnff)\n')
for i, n in enumerate(TAGS):
    t = trip[i]; s = f'| {n} | {CLASS[n]} | {e[i]:+.2f} | {Eh[i]:.2f} | {Em[i]:.2f} | {int(t["case"])} | {t["basB"]:.3g} | {t["QB"]:.4f} | {t["QA"]:.4f} | {t["QH"]:.4f} | {t["rdamp"]:.3e} | {t["doutl"] * t["onb"] * t["olp"]:.4f} | {t["rHB"]:.3f} |'
    print(s); out.write(s + '\n')
# revgfnff - gfnff control: triple energies and decomposition components
ed = np.array([emod(n, 'revgfnff') - emod(n, 'gfnff') for n in TAGS]); hd = np.array([hbint(n, 'revgfnff') - hbint(n, 'gfnff') for n in TAGS])
s = f'\ncontrol revgfnff - gfnff (n = 22): max |dE_int| {np.abs(ed).max():.3f}, max |d E_HB,int| {np.abs(hd).max():.4f} kcal/mol; main-triple energy max |diff| {np.abs(res["revgfnff"][2] - res["gfnff"][2]).max():.4f} kcal/mol'
print(s); out.write(s + '\n')
