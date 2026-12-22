#!/usr/bin/env python3
# Claude Generated (Dec 2026, RWP-Q Q54; AI-generated, machine-run only, not reviewed). Metrics (1)-(4) of PREREG.md.
import json, numpy as np
from q54_common import *
KC = 627.5095
ref = json.load(open(f'{Q49}/q49_ref_T.json'))
try: ref.update(json.load(open(f'{HERE}/q54_ref_T.json')))
except Exception: pass
runs = json.load(open(f'{HERE}/q54_models.json'))['runs']
def eref(n):
    d = ref.get(n)
    if not d or any(d[x]['E'] is None for x in d): return None
    return (d['ab']['E'] - d['a']['E'] - d['b']['E']) * KC
def emod(n, m): r = runs[n][m]; return (r['ab']['E'] - r['a']['E'] - r['b']['E']) * KC
def hb(n, m): r = runs[n][m]; return (r['ab']['E_HB'] - r['a']['E_HB'] - r['b']['E_HB']) * KC
Nn = [n for n in list(OLD) + NAMES if eref(n) is not None and n in runs]
CL = ['nh3', 'prim', 'sec', 'tert', 'arom', 'conj', 'nitrile', 'imine']
def err(m): return {n: emod(n, m) - eref(n) for n in Nn}
def ms(v): v = np.array(v); return f'{v.mean():+.2f} +- {(v.std(ddof=1) if len(v) > 1 else float("nan")):.2f} (n={len(v)})'
def eta2(e, lab):
    e = np.array(e); lab = np.array(lab); m = e.mean(); st = ((e - m) ** 2).sum()
    sb = sum(((e[lab == c] - m) ** 2).sum() if False else (lab == c).sum() * (e[lab == c].mean() - m) ** 2 for c in set(lab)); return sb / st, sb, st
print(f'N complexes with reference and model: n = {len(Nn)}; classes: ' + ', '.join(f'{c} {sum(CLASS[n] == c for n in Nn)}' for c in CL))
print('\n## (1) e = E_int(model) - E_int(DLPNO) kcal/mol (x4.184 = kJ/mol)')
print('| complex | class | DLPNO | gfnff | b2 | gfn2 | e gfnff | e b2 | e gfn2 | E_HB,int gfnff |\n|---|---|---|---|---|---|---|---|---|---|')
for n in Nn: print(f'| {n} | {CLASS[n]} | {eref(n):.2f} | ' + ' | '.join(f'{emod(n, m):.2f}' for m in ('gfnff', 'revgfnff', 'gfn2')) + ' | ' + ' | '.join(f'{emod(n, m) - eref(n):+.2f}' for m in ('gfnff', 'revgfnff', 'gfn2')) + f' | {hb(n, "gfnff"):.2f} |')
for m in ('gfnff', 'revgfnff', 'gfn2'):
    e = err(m); print(f'\n- {m}: all N {ms(list(e.values()))}; ' + '; '.join(f'{c} {ms([e[n] for n in Nn if CLASS[n] == c])}' for c in CL))
Onn = [n for n in OREF if n in runs and eref(n) is not None]
print('- O reference (not in the statistics): ' + ', '.join(f'{n} {emod(n, "gfnff") - eref(n):+.2f}' for n in Onn))
print('\n## (2) eta^2, permutation test (20000, RandomState seed 1), LOO')
for m in ('gfnff', 'revgfnff', 'gfn2'):
    e = err(m); y = np.array([e[n] for n in Nn]); lab = np.array([CLASS[n] for n in Nn]); k = len(set(lab)); N = len(y)
    h, sb, st = eta2(y, lab); rs = np.random.RandomState(1); perm = np.array([eta2(y, rs.permutation(lab))[0] for _ in range(20000)])
    p = (1 + (perm >= h).sum()) / 20001; eps = (sb - (k - 1) * (st - sb) / (N - k)) / st
    pc = []; pg = []
    for i in range(N):
        o = [j for j in range(N) if j != i]; same = [j for j in o if lab[j] == lab[i]]
        pc.append(y[same].mean() if same else y[o].mean()); pg.append(y[o].mean())
    madc = np.mean(np.abs(y - pc)); madg = np.mean(np.abs(y - pg)); ok = h >= 0.5 and madc <= 0.7 * madg
    print(f'- {m}: eta2 {h:.3f} (n={N}, k={k}), null mean {perm.mean():.3f}, permutation p {p:.4f}, epsilon2 {eps:.3f}; LOO-MAD class {madc:.2f}, global {madg:.2f}, ratio {madc / madg:.2f}; rule (eta2>=0.5 and ratio<=0.7): {"MET" if ok else "NOT MET"}')
print('\n## (3)/(4) scale per class, split: alphabetical within class, positions 1,3,5 train, 2,4 test')
tr = []; te = []
for c in CL:
    mem = sorted(n for n in Nn if CLASS[n] == c)
    for i, n in enumerate(mem): (tr if i % 2 == 0 else te).append(n)
def fit(S, m):
    H = np.array([hb(n, m) for n in S]); e = np.array([err(m)[n] for n in S]); d = (e * H).sum() / (H * H).sum(); return float(np.clip(1 - d, 0, 2))
def newe(n, m, f): return err(m)[n] - (1 - f) * hb(n, m)
def evalsplit(TR, TE, m, label):
    fc = {c: fit([n for n in TR if CLASS[n] == c], m) for c in CL if any(CLASS[n] == c for n in TR)}; f1 = fit(TR, m)
    TT = [n for n in TE if CLASS[n] in fc]; old = np.mean([abs(err(m)[n]) for n in TT])
    a_c = np.mean([abs(newe(n, m, fc[CLASS[n]])) for n in TT]); a_1 = np.mean([abs(newe(n, m, f1)) for n in TT]); a_q = np.mean([abs(newe(n, m, 0.5)) for n in TT])
    print(f'- {m} {label}: train n={len(TR)}, test n={len(TT)}; f_c ' + ', '.join(f'{c} {v:.2f}' for c, v in fc.items()) + f'; single f {f1:.2f}')
    print(f'  test mean |e|: unscaled {old:.2f}; per class {a_c:.2f} ({100 * (a_c - old) / old:+.0f} %, rule <= -40 %: {"MET" if a_c <= 0.6 * old else "NOT MET"}); single factor {a_1:.2f}; f=0.5 {a_q:.2f}; class better than single by >= 0.2: {"yes" if a_1 - a_c >= 0.2 else "no"}')
    print('  test per complex e old -> class scale: ' + ', '.join(f'{n} {err(m)[n]:+.2f}->{newe(n, m, fc[CLASS[n]]):+.2f}' for n in TT))
print(f'train {tr}\ntest {te}')
for m in ('gfnff', 'revgfnff'): evalsplit(tr, te, m, 'main split'); evalsplit(te, tr, m, 'swapped (not a criterion)')
