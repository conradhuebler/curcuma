#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q33; AI-generated). Evaluation of the pre-registered variants V0/V1/V2 (PREREG.md).
import json, sys, statistics, itertools
import numpy as np
from q33_lib import *

FIT_Z = [6, 7, 8]


def load(name):
    d = json.load(open(f'{HERE}/data_{name}.json'))
    spin = d.get('spin', {})
    recs = {k: run_struct(d['xyz'][k], d['charge'][k], spin.get(k, 0), key=k) for k in d['xyz']}
    return d, recs


RULE = {'fix': False}


def contrib(rec, charge, form):
    """per element: energy coefficient (kcal/mol per unit amplitude, form-6 emulator, late decision L2); count of touched bonds
    beyond u = 0.20 (S > 0) and of touched H-O bonds (mixed core, constant shift); rho"""
    F, rho, _ = free_valence(rec['Z'], rec['bonds'], charge, RULE['fix'])
    c = {}; nst = 0; nho = 0
    for i, j, kb, ratio, pi_, pj in bond_terms(rec, rho):
        b = next(x for x in rec['bonds'] if x[0] == i and x[1] == j)
        zi, zj = rec['Z'][i], rec['Z'][j]
        kbh = abs(b[2]); D0 = kbh   # X-H: g = 1 in b2; non-H: result independent of D0 (tail-matched, linear in D)
        for a, ph in ((i, pi_), (j, pj)):
            if rho[a] == 0: continue
            amp = rho[a] * (ph if form == 'V1' else 0.1)
            if amp == 0: continue
            de, S, isho = bond_depth_dE(b, zi, zj, D0, D0 * (1.0 - amp))
            val = de * K * (1.0 if form == 'V1' else 10.0)
            z = rec['Z'][a]; c[z] = c.get(z, 0.0) + val
            if S: nst += 1
            if isho: nho += 1
    return c, nst, rho


def rx_table(d, recs, form):
    """per reaction: b2 value, ref, contribution vector per element, stretched count"""
    out = []
    cache = {k: contrib(recs[k], d['charge'][k], form) for k in recs}
    for r in d['rx']:
        name, coeff, ref = r[0], r[1], r[2]; sub = r[3] if len(r) > 3 else name.split()[0]
        e = sum(c * recs[k]['E'] for k, c in coeff.items()) * K
        cz = {}; nst = 0
        for k, c in coeff.items():
            for z, v in cache[k][0].items(): cz[z] = cz.get(z, 0.0) + c * v
            nst += cache[k][1] if any(cache[k][0].values()) else 0
        out.append(dict(name=name, sub=sub, b2=e, ref=ref, cz=cz, nst=nst))
    return out, cache


def predict(row, par, form):
    other = par.get('other', 1.0)
    return row['b2'] + sum(v * par.get(z, other if form == 'V2' else 1.0) for z, v in row['cz'].items())


def fit(rows, form, extra_rows=()):
    rows = list(rows) + list(extra_rows)
    lo, hi = (0.0, 5.0) if form == 'V1' else (0.0, 0.5)
    fixed_other = 1.0 if form == 'V1' else None
    # residual r = b2 - ref + sum_{z not fit} v*1 (V1) ; design A[:, z]
    best = None
    for active in itertools.product([None, lo, hi], repeat=len(FIT_Z)):
        free = [k for k, a in enumerate(active) if a is None]
        y = []; A = []
        for r in rows:
            base = r['b2'] - r['ref']
            par0 = {z: (active[k] if active[k] is not None else 0.0) for k, z in enumerate(FIT_Z)}
            for z, v in r['cz'].items():
                if z in FIT_Z: base += v * par0[z]
                else: base += v * (1.0 if form == 'V1' else 0.0)  # V2 'other' handled after (median), ignored in fit
            y.append(-base); A.append([r['cz'].get(FIT_Z[k], 0.0) for k in free])
        p = {}
        if free:
            A = np.array(A); y = np.array(y)
            sol, *_ = np.linalg.lstsq(A, y, rcond=None) if A.any() else (np.zeros(len(free)),)
            if any(s < lo - 1e-9 or s > hi + 1e-9 for s in sol): continue
            for k, s in zip(free, sol): p[FIT_Z[k]] = float(s)
        for k, a in enumerate(active):
            if a is not None: p[FIT_Z[k]] = a
        # columns that are all zero: keep at V0 value (1) for V1, median for V2 (no information)
        for z in FIT_Z:
            if not any(r['cz'].get(z, 0.0) for r in rows): p[z] = 1.0 if form == 'V1' else None
        vals = [v for v in p.values() if v is not None]
        if form == 'V2':
            med = statistics.median(vals) if vals else 0.0
            for z in FIT_Z:
                if p[z] is None: p[z] = med
            p['other'] = med
        sse = sum((predict(r, p, form) - r['ref']) ** 2 for r in rows)
        if best is None or sse < best[0] - 1e-12: best = (sse, p)
    return best[1]


def stats(rows, par, form):
    e = [abs(predict(r, par, form) - r['ref']) for r in rows]
    return statistics.median(e), sum(e) / len(e)


def main():
    dt, rt = load('train'); dg, rg = load('gmtkn')
    allres = {}
    for rule in ('prereg', 'L1'):
      RULE['fix'] = (rule == 'L1'); res = {}
      for form in ('V1', 'V2'):
          tr, ctr = rx_table(dt, rt, form)
          train = [r for r in tr if r['name'].startswith(('M2', 'M5'))]
          paths = [r for r in tr if r['name'].startswith('P ')]
          gm, cg = rx_table(dg, rg, form)
          sets = {s: [r for r in gm if r['sub'] == s] for s in ('BH76RC', 'RSE43', 'YBDE18', 'W4-11', 'BH76')}
          par = fit(train, form)
          # leave-one-out on training
          loo = []
          for k in range(len(train)):
              pk = fit(train[:k] + train[k + 1:], form)
              loo.append(abs(predict(train[k], pk, form) - train[k]['ref']))
          par0 = {z: 1.0 for z in FIT_Z} if form == 'V1' else None
          out = {'par': {str(k): v for k, v in par.items()}, 'train_rows': [], 'paths': [], 'sets': {}, 'loso': {}}
          for k, r in enumerate(train):
              out['train_rows'].append(dict(name=r['name'], ref=r['ref'], b2=r['b2'], fit=predict(r, par, form), loo_abs=loo[k],
                                            V0=predict(r, par0, form) if par0 else None, cz=r['cz']))
          for r in paths:
              out['paths'].append(dict(name=r['name'], ref=r['ref'], b2=r['b2'], fit=predict(r, par, form), V0=predict(r, par0, form) if par0 else None,
                                       nst=r['nst'], cz=r['cz']))
          for s, rows in sets.items():
              out['sets'][s] = dict(n=len(rows), b2=stats(rows, {z: 0.0 for z in FIT_Z} | {'other': 0.0}, form)[1] if form == 'V2' else None,
                                    fit=stats(rows, par, form), V0=stats(rows, par0, form) if par0 else None,
                                    n_touched=sum(1 for r in rows if any(abs(v) > 1e-9 for v in r['cz'].values())),
                                    n_stretched=sum(1 for r in rows if r['nst'] > 0))
              out['sets'][s]['b2_mad'] = sum(abs(r['b2'] - r['ref']) for r in rows) / len(rows)
              out['sets'][s]['b2_med'] = statistics.median(abs(r['b2'] - r['ref']) for r in rows)
          # secondary LOSO: training + 3 of 4 sets, predict the 4th
          four = ['BH76RC', 'RSE43', 'YBDE18', 'W4-11']
          for s in four:
              pl = fit(train, form, [r for t in four if t != s for r in sets[t]])
              out['loso'][s] = dict(par={str(k): v for k, v in pl.items()}, mad=stats(sets[s], pl, form)[1])
          res[form] = out
      allres[rule] = res
    json.dump(allres, open(HERE + '/q33_results.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
