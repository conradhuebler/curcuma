#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q Q28 2b; AI-generated, offline fit plus code check).
"""2b of test_cases/revgfnff_q28/PREREG.md: element h table of rev_vb_evb recalibrated on the NEW-b2 diabats (Q27 cache),
least squares on the intrinsic error I of the 14 asymmetric DLPNO TS, leave-one-out, overfitting rule, code check.
Usage: python3 q28_2b.py [--code]   (--code runs the code with the fitted table on 64 structures in runs_2b/)."""
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q27 = os.path.normpath(f'{HERE}/../revgfnff_q27')
sys.path.insert(0, Q27)
CODE = '--code' in sys.argv
import q27_m2 as Q  # noqa: E402
M = Q.M
K = Q.K

cache = json.load(open(f'{Q27}/q27_m2_cache.json'))
S27 = json.load(open(f'{Q27}/q27_m2_summary.json'))
T = Q.table(cache, 'NEW', 'r023')
ev = lambda n: cache[f'NEW|evb|{n}']
ATT = M.ATT                                   # group -> attaching element
ZOF = {'F': 9, 'Cl': 17, 'Br': 35, 'I': 53, 'O': 8, 'S': 16, 'C': 6}
BUILTIN = {ATT[g]: v for g, v in Q.P['h_kcal'].items()}           # element -> h (kcal/mol), = code table
S0 = {ATT[g]: v for g, v in Q.P['s0'].items()}
SYMREC = {ATT[g]: v for g, v in S27['NEW|evb_recal']['h'].items()}
TS = sorted(k for k, o in T.items() if o['a'] != o['b'] and 'dlpno' in o)
FIT = ['F', 'Cl', 'Br', 'C', 'O', 'S']
assert len(TS) == 14


def e_evb(n, o, h):
    e = ev(n)
    return M.evb(e['EA'], e['EB'], np.sqrt(h[ATT[o['a']]] * h[ATT[o['b']]]) / K * e['g'])


def I_ts(k, h):
    return M.I_of(T[k], e_evb('A1_ts_' + k, T[k], h))


def metrics(h):
    I = [I_ts(k, h) for k in TS]
    fw = [(e_evb('A1_ts_' + k, T[k], h) - T[k]['sep_f']) * K - T[k]['dlpno'][0] for k in TS]
    rv = [(e_evb('A1_ts_' + k, T[k], h) - T[k]['sep_r']) * K - T[k]['dlpno'][1] for k in TS]
    sym = {}
    for k, o in sorted(T.items()):
        if o['a'] == o['b']:
            lv = 'dlpno' if 'dlpno' in o else 'wb97x3c'
            sym[k] = (e_evb('A1_ts_' + k, o, h) - o['sep_f']) * K - o[lv][0]
    bind = [(e_evb(f'A1_cplx_{t}_{c["side"]}', o, h) - c['sep']) * K - c['bind_ref'] for t, o in sorted(T.items()) for c in o['cplx']
            if c['bind_ref'] is not None]
    return {'I': I, 'fw': fw, 'rv': rv, 'sym': sym, 'bind': bind}


def fit(train):
    def unpack(p):
        h = dict(BUILTIN); h.update({z: abs(v) for z, v in zip(FIT, p)}); return h

    def obj(p):
        h = unpack(p)
        return sum(I_ts(k, h) ** 2 for k in train)
    best = None
    for start in ([BUILTIN[z] for z in FIT], [SYMREC[z] for z in FIT], [40.0] * 6, [100.0] * 6):
        r = M.minimize(obj, start, options={'maxiter': 40000})
        r = M.minimize(obj, r.x, options={'maxiter': 40000})     # restart from the optimum (Nelder-Mead stall guard)
        if best is None or r.fun < best.fun:
            best = r
    return unpack(best.x), best.fun


def mad(x):
    return float(np.mean(np.abs(x)))


def line(lab, m, npar):
    print(f'  {lab:<44s} I MAD {mad(m["I"]):6.2f} mean {np.mean(m["I"]):+6.2f} | fwd {mad(m["fw"]):6.2f} | rev {mad(m["rv"]):6.2f} (n = 14) | '
          f'binding {mad(m["bind"]):6.2f} (n = {len(m["bind"])}) | {npar}')


def main():
    pairs = [(ATT[T[k]['a']], ATT[T[k]['b']]) for k in TS]
    print('14 asymmetric TS, element pairs: ' + ', '.join(f'{a}-{b}' for a, b in pairs))
    print('  occurrences per element: ' + ', '.join(f'{z} {sum(z in p for p in pairs)}' for z in FIT) + '; distinct pairs ' + str(len(set(map(frozenset, pairs)))))
    hfull, fun = fit(TS)
    m_in = metrics(hfull)
    loo_I, loo_h = [], []
    for k in TS:
        hk, _ = fit([x for x in TS if x != k])
        loo_I.append(I_ts(k, hk)); loo_h.append(hk)
        print(f'    LOO {k:8s}: I in-sample {I_ts(k, hfull):+7.2f}, left out {loo_I[-1]:+7.2f}; h ' + ' '.join(f'{z} {hk[z]:.1f}' for z in FIT), flush=True)
    m_b = metrics(BUILTIN); m_s = metrics(SYMREC)
    print('\nfull-fit h (kcal/mol): ' + ', '.join(f'{z} {hfull[z]:.2f} [LOO {min(h[z] for h in loo_h):.1f}-{max(h[z] for h in loo_h):.1f}]' for z in FIT)
          + f'; objective {fun:.3f}')
    print('built-in h:            ' + ', '.join(f'{z} {BUILTIN[z]:.2f}' for z in FIT))
    print('NEW sym-rule h (Q27):  ' + ', '.join(f'{z} {SYMREC[z]:.2f}' for z in FIT))
    print('\nNEW b2 diabats:')
    old = S27['OLD|evb']
    print(f'  {"OLD b2, built-in table (Q27 / 2a)":<44s} I MAD {mad(old["I"]):6.2f} mean {np.mean(old["I"]):+6.2f} | fwd {mad(old["fw"]):6.2f} | rev {mad(old["rv"]):6.2f} (n = 14) | '
          f'binding {mad(old["bind"]):6.2f} (n = {len(old["bind"])}) | 7 par from 7 sym TS')
    line('built-in table', m_b, '7 par from 7 sym TS (old diabats)')
    line('sym-rule recalibration (Q27)', m_s, '7 par from 7 sym TS, 0 asym points')
    line('C2 element fit, in-sample', m_in, '6 par from 14 asym TS')
    loo = mad(loo_I)
    print(f'  {"C2 element fit, leave-one-out":<44s} I MAD {loo:6.2f} mean {np.mean(loo_I):+6.2f} (n = 14)')
    print(f'  {"Marcus linear (reference numbers only)":<44s} I MAD   4.3 (n = 14), 0 par')
    ins = mad(m_in['I'])
    ratio = loo / ins
    over = loo > 1.5 * ins or loo >= 14.43
    spread = max((max(h[z] for h in loo_h) - min(h[z] for h in loo_h)) / hfull[z] for z in FIT)
    degen = any(hfull[z] < 1e-3 or hfull[z] > 1000 for z in FIT) or spread > 1.0
    print(f'\nLOO / in-sample = {ratio:.2f}; overfitting rule (LOO > 1.5 x in-sample or LOO >= 14.43): {"MET -> overfitting" if over else "not met"}')
    print(f'degeneracy rule (h -> 0 / > 1000 or LOO spread > 100 %): {"MET -> not decidable" if degen else "not met"} (max relative LOO spread {spread:.2f})')
    print(f'benefit rule (no overfitting and LOO < 11.38 - 0.5): {"met" if (not over and not degen and loo < mad(m_s["I"]) - 0.5) else "not met"}; '
          f'vs OLD 9.53: {loo - mad(old["I"]):+.2f}; vs Marcus 4.3: {loo - 4.3:+.2f}')
    print('symmetric TS barrier - reference (C2 table, out of sample): ' + ', '.join(f'{k} {v:+.2f}' for k, v in m_in['sym'].items()))
    print('symmetric TS barrier - reference (built-in table, NEW):    ' + ', '.join(f'{k} {v:+.2f}' for k, v in m_b['sym'].items()))
    out = {'h_full': hfull, 'loo_h': loo_h, 'loo_I': loo_I, 'in': m_in, 'builtin': m_b, 'symrec': m_s, 'ratio': ratio, 'overfit': over,
           'degenerate': degen, 'ts': TS}
    if CODE:
        out['code'] = code_check(hfull, m_in)
    json.dump(out, open(f'{HERE}/q28_2b_summary.json', 'w'), indent=1, default=float)


LINE = Q.LINE


def code_check(h, m_in):
    tab = ';'.join(f'{ZOF[z]}:{h[z] / K:.10f},{S0[z]:.6f}' for z in FIT)
    names = [f'A1_ts_{k}' for k in T] + [f'A1_cplx_{t}_{c["side"]}' for t, o in T.items() for c in o['cplx']]
    os.makedirs(f'{HERE}/runs_2b', exist_ok=True)

    def run(n):
        sym, xyz, ch = M.S[n]
        d = tempfile.mkdtemp(prefix='q28_2b_', dir=f'{HERE}/runs_2b')
        try:
            open(f'{d}/s.xyz', 'w').write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
            cmd = [Q.BIN, '-sp', 's.xyz', *Q.args_of('evb', n), '-gfnff.rev_vb_evb_table', tab, '-charge', str(ch),
                   '-gfnff.cache_topology', 'false', '-no_bmt', '-threads', '1', '-verbosity', '2']
            p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
            L = LINE.findall(re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr))
            return n, (float(L[-1][6]) if L else None)
        finally:
            shutil.rmtree(d, ignore_errors=True)
    with ThreadPoolExecutor(8) as ex:
        res = dict(ex.map(run, names))
    dev = []
    for n, e in res.items():
        tag = n.split('_', 2)[2]
        if n.startswith('A1_ts_'):
            o = T[tag]
        else:
            t, side = tag.rsplit('_', 1); o = T[t]
        dev.append((abs(e - e_evb(n, o, h)) if e is not None else float('inf'), n))
    dev.sort()
    print(f'\ncode check ({len(names)} structures, table "{tab}"): failed {sum(1 for d, _ in dev if d == float("inf"))}, '
          f'max |E_code - E_offline| {dev[-1][0]:.2e} Eh ({dev[-1][1]}); criterion <= 1e-6 Eh: {"met" if dev[-1][0] <= 1e-6 else "NOT met"}')
    Ic = [M.I_of(T[k], res['A1_ts_' + k]) for k in TS]
    print(f'  code I MAD with the C2 table {mad(Ic):.4f} (n = 14), offline {mad(m_in["I"]):.4f}')
    return {'table': tab, 'max_dev': dev[-1][0], 'n': len(names), 'I_code': Ic}


if __name__ == '__main__':
    main()
