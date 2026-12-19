#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q44; AI-generated, machine-run only, not reviewed).
"""Q44 analysis per PREREG.md: arms A / B, seeds 100-129. Writes q44_results.json and prints the tables."""
import glob, json, os, re, sys
import numpy as np
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__)); Q43 = os.path.join(HERE, '..', 'revgfnff_q43')
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q12'))
import q12_events as QE  # noqa: E402
ns = {}; exec(open(f'{Q43}/q43_f3_decomp.py').read().split('\nres = {}')[0], ns)
calls = ns['calls']
STRIP = re.compile(r'\x1b\[[0-9;]*m'); EH = 627.5094740631
RB = re.compile(r'REACT rebuild #\d+: \d+ bonds, dE_jump = (n/a|-?[\d.]+(?:e[-+]?\d+)?)')


def part(k):
    g = k.split('|q,')[0].split(',')[1:]; groups = {}
    for i, x in enumerate(g): groups.setdefault(int(x), []).append(i + 1)
    return {tuple(v) for v in groups.values()}


def discrete(log, syms):
    cs = calls(log); heavy = hsum = disc = raw = 0.0; nd = nh = nraw = 0
    for i in range(1, len(cs)):
        pl = cs[i]['plan']
        if pl is None or pl != pl: continue
        raw += abs(pl); nraw += 1
        p, c = cs[i - 1]['v'], cs[i]['v']
        if max(sum(p[k][0] for k in p if k not in c), sum(c[k][0] for k in c if k not in p)) < 0.1: continue
        disc += abs(pl); nd += 1
        Pp, Pc = part(max(p, key=lambda k: p[k][0])), part(max(c, key=lambda k: c[k][0]))
        hv = lambda P: {tuple(a for a in g if syms[a - 1] != 'H') for g in P} - {()}
        if hv(Pp) != hv(Pc): heavy += abs(pl); nh += 1
        else: hsum += abs(pl)
    return dict(discrete=disc, n_discrete=nd, heavy=heavy, n_heavy=nh, honly=hsum, raw=raw, n_plan=nraw)


def run(d):
    syms = [l.split()[0] for l in open(f'{d}/input.xyz').read().splitlines()[2:] if l.strip()]
    log = f'{d}/md.log'; txt = STRIP.sub('', open(log, errors='replace').read())
    rc = int(open(f'{d}/rc').read()) if os.path.exists(f'{d}/rc') else -1
    r = discrete(log, syms)
    jumps = [abs(float(x)) * EH for x in RB.findall(txt) if x != 'n/a']
    r.update(n_rebuild=len(RB.findall(txt)), rebuild_sum=sum(jumps), rc=rc, clo=int(QE.analyse(d)['c'][('begin', 'Cl-O')]))
    tmax = tend = -1.0; nan = False
    for f in glob.glob(f'{d}/**/*.md.csv', recursive=True)[:1]:
        for l in open(f, encoding='utf-8-sig').read().splitlines()[1:]:
            p = l.split(';')
            try: t, Tk, ep = float(p[1]), float(p[8]), float(p[2])
            except (ValueError, IndexError): continue
            if not (Tk == Tk and ep == ep): nan = True; continue
            tmax = max(tmax, Tk); tend = max(tend, t)
    r.update(tmax=tmax, t_end=tend, nan=nan, collapse=bool(nan or tmax > 20000 or tend < 1.99 or rc != 0))
    return r


def boot(dv, n=20000):
    rng = np.random.default_rng(1); idx = rng.integers(0, len(dv), (n, len(dv)))
    m = dv[idx].mean(1); return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


seeds = list(range(100, 130)); res = {a: {} for a in 'AB'}
for a in 'AB':
    for s in seeds:
        d = f'{HERE}/runs_{a}/s{s}'
        if os.path.exists(f'{d}/rc'): res[a][s] = run(d)
common = [s for s in seeds if s in res['A'] and s in res['B']]
print('pairs', len(common))
out = dict(runs={a: {str(s): v for s, v in res[a].items()}for a in 'AB'}, n_pairs=len(common), stats={})
for key in ('discrete', 'heavy', 'honly', 'raw', 'rebuild_sum', 'n_rebuild', 'n_discrete', 'n_heavy', 'clo'):
    A = np.array([res['A'][s][key] for s in common], float); B = np.array([res['B'][s][key] for s in common], float)
    d = B - A; lo, hi = boot(d)
    red = 1 - B.mean() / A.mean() if A.mean() else float('nan')
    out['stats'][key] = dict(meanA=A.mean(), meanB=B.mean(), medA=float(np.median(A)), medB=float(np.median(B)), diff=d.mean(), lo=lo, hi=hi,
                             reduction=red, zeroA=int((A == 0).sum()), zeroB=int((B == 0).sum()))
    print(f"{key:12s} n={len(common)} A mean {A.mean():8.2f} (med {np.median(A):.2f}) B mean {B.mean():8.2f} (med {np.median(B):.2f}) "
          f"B-A {d.mean():+.2f} CI [{lo:+.2f}, {hi:+.2f}] reduction {100*red:.1f} % runs with 0: A {(A==0).sum()} B {(B==0).sum()}")
out['collapse'] = {a: [s for s in common if res[a][s]['collapse']] for a in 'AB'}
print('collapses A', out['collapse']['A'], 'B', out['collapse']['B'])
st = out['stats']['discrete']
print('K1c effect:', 'reduction >= 50 %' if st['reduction'] >= 0.5 else 'reduction < 50 %', '; CI excludes 0:', not (st['lo'] <= 0 <= st['hi']))
print('side effect Cl-O: upper bound', round(out['stats']['clo']['hi'], 2), '(<= 1.0:', out['stats']['clo']['hi'] <= 1.0, ')')
json.dump(out, open(f'{HERE}/q44_results.json', 'w'), indent=1, default=float)
