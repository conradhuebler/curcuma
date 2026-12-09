#!/usr/bin/env python3
# Claude Generated (Dec 5, 2026, RWP-Q Q2b; AI-generated, offline EVB test on the diabats of q2b_diabats.py).
"""Offline two-state EVB on the charge-state diabats A (charge on Nu) and B (charge on X).

E_EVB = (EA + EB)/2 - sqrt(((EA - EB)/2)^2 + H12^2),  EA, EB with the Q2a T3 CSR offsets on the diagonal.
H12 = A_pair exp(-beta (s_Nu + s_X - 2)),  s_Y = r(C, Y-attach) / (Rcov_C + Rcov_Y).
Intrinsic error I(E_TS) = (err_fwd + err_rev)/2 against DLPNO (wB97X-3c for I-containing TS, reported separately).
"""
import json, os, sys
import numpy as np


class _Res:
    def __init__(self, x, fun):
        self.x, self.fun = x, fun


def minimize(f, x0, method=None, options=None):
    """plain Nelder-Mead (no scipy on this machine)"""
    x0 = np.array(x0, float); n = len(x0)
    sim = [x0] + [x0 + np.eye(n)[i] * (0.5 if i == 0 else max(5.0, 0.3 * abs(x0[i]))) for i in range(n)]
    fs = [f(x) for x in sim]
    for _ in range((options or {}).get('maxiter', 20000)):
        o = np.argsort(fs); sim = [sim[i] for i in o]; fs = [fs[i] for i in o]
        if abs(fs[-1] - fs[0]) < 1e-10 and np.max(np.abs(np.array(sim) - sim[0])) < 1e-7:
            break
        c = np.mean(sim[:-1], axis=0); xr = c + (c - sim[-1]); fr = f(xr)
        if fr < fs[0]:
            xe = c + 2 * (c - sim[-1]); fe = f(xe)
            sim[-1], fs[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < fs[-2]:
            sim[-1], fs[-1] = xr, fr
        else:
            xc = c + 0.5 * (sim[-1] - c); fc = f(xc)
            if fc < fs[-1]:
                sim[-1], fs[-1] = xc, fc
            else:
                sim = [sim[0]] + [sim[0] + 0.5 * (x - sim[0]) for x in sim[1:]]; fs = [fs[0]] + [f(x) for x in sim[1:]]
    i = int(np.argmin(fs)); return _Res(sim[i], fs[i])

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(f'{HERE}/../..')
sys.path.insert(0, f'{REPO}/scripts')
import q0_holdout as Q  # noqa: E402

K = 627.509474
Q0 = os.path.normpath(f'{REPO}/../_q0_orca')
R = json.load(open(f'{HERE}/rows.json'))
S = Q.collect_structures(Q0)
ATT = {'F': 'F', 'Cl': 'Cl', 'Br': 'Br', 'I': 'I', 'OH': 'O', 'SH': 'S', 'CN': 'C'}   # attaching element of the group
BH76 = {'F_F', 'Cl_Cl', 'F_Cl', 'OH_F'}
HAL6 = {'F_F', 'F_Cl', 'F_Br', 'Cl_Cl', 'Cl_Br', 'Br_Br'}


FALLBACK = {}   # structure -> set of diabats that used the CH3-merged group


def E(v, n, csr=True):
    if v in ('dA', 'dB'):
        r = R.get(f'{v}|{n}')
        if r is None or r['E'] is None or r.get('groups_ok') is False:
            FALLBACK.setdefault(n, set()).add(v)
            v = 'f' + v[1]
    r = R.get(f'{v}|{n}')
    if r is None or r['E'] is None or r.get('groups_ok') is False:
        return None
    return r['E'] if csr else r['E'] - r['O']


def geom(n, a, b):
    sym, xyz, _ = S[n]
    me, ca, cb = Q.ts_groups(sym, xyz, a, b)
    c = me[0]

    def s(grp, g):
        el = ATT[g]
        i = min((i for i in grp if sym[i] == el), key=lambda i: np.linalg.norm(xyz[i] - xyz[c]))
        r = np.linalg.norm(xyz[i] - xyz[c])
        return r / (Q.RCOV['C'] + Q.RCOV[el]), r
    sa, ra = s(ca, a); sb, rb = s(cb, b)
    return sa, sb, ra, rb


def ref(lvl, n):
    return Q.energy(Q0, ('X_dlpno_' if lvl == 'dlpno' else 'X_wb97x3c_' if lvl == 'wb97x3c' else '') + n)


def build(csr=True):
    T = {}
    for n in sorted(S):
        if not n.startswith('A1_ts_'):
            continue
        tag = n[6:]; a, b = tag.split('_')
        EA, EB, Eb2 = E('dA', n, csr), E('dB', n, csr), E('b2', n, csr)
        sp = [E('b2', f'A1_ion_{a}', csr), E('b2', f'A1_mol_CH3{b}', csr), E('b2', f'A1_ion_{b}', csr), E('b2', f'A1_mol_CH3{a}', csr)]
        if None in (EA, EB, Eb2) or None in sp:
            continue
        o = {'a': a, 'b': b, 'EA': EA, 'EB': EB, 'Eb2': Eb2, 'sep_f': sp[0] + sp[1], 'sep_r': sp[2] + sp[3]}
        o['sa'], o['sb'], o['ra'], o['rb'] = geom(n, a, b)
        o['exact'] = n not in FALLBACK
        for lvl in ('dlpno', 'wb97x3c'):
            et = ref(lvl, n); rs = [ref(lvl, f'A1_ion_{a}'), ref(lvl, f'A1_mol_CH3{b}'), ref(lvl, f'A1_ion_{b}'), ref(lvl, f'A1_mol_CH3{a}')]
            if et is not None and None not in rs:
                o[lvl] = ((et - rs[0] - rs[1]) * K, (et - rs[2] - rs[3]) * K)
        # complexes
        o['cplx'] = []
        for side in ('F', 'B'):
            cn = f'A1_cplx_{tag}_{side}'
            cA, cB, cb2 = E('dA', cn, csr), E('dB', cn, csr), E('b2', cn, csr)
            if None in (cA, cB, cb2):
                continue
            sa, sb, ra, rb = geom(cn, a, b)
            sep = o['sep_f'] if ra > rb else o['sep_r']     # Nu far -> reactant complex (a- ... CH3b)
            rsep = (ref('dlpno', f'A1_ion_{a}'), ref('dlpno', f'A1_mol_CH3{b}')) if ra > rb else (ref('dlpno', f'A1_ion_{b}'), ref('dlpno', f'A1_mol_CH3{a}'))
            rc = ref('dlpno', cn)
            o['cplx'].append({'side': side, 'EA': cA, 'EB': cB, 'Eb2': cb2, 'sa': sa, 'sb': sb, 'sep': sep,
                              'bind_ref': (rc - sum(rsep)) * K if rc is not None and None not in rsep else None})
        T[tag] = o
    return T


def evb(EA, EB, h):
    return 0.5 * (EA + EB) - np.sqrt((0.5 * (EA - EB)) ** 2 + h ** 2)


def I_of(o, Ets, lvl='dlpno'):
    rf, rr = o[lvl]
    return 0.5 * (((Ets - o['sep_f']) * K - rf) + ((Ets - o['sep_r']) * K - rr))


def h12(o, p, form, el_index=None):
    beta = p[0]
    x = o['sa'] + o['sb'] - 2.0
    if form == 'global':
        A = p[1]
    else:   # per element: A = sqrt(a_Nu a_X)
        A = np.sqrt(abs(p[1 + el_index[ATT[o['a']]]]) * abs(p[1 + el_index[ATT[o['b']]]]))
    return A / K * np.exp(-beta * x)    # p amplitudes in kcal/mol


def fit(T, keys, form, el_index=None, lvl='dlpno'):
    keys = [k for k in keys if lvl in T[k]]
    nel = len(el_index) if el_index else 1

    def obj(p):
        return sum(I_of(T[k], evb(T[k]['EA'], T[k]['EB'], h12(T[k], p, form, el_index)), lvl) ** 2 for k in keys)
    best = None
    for b0 in (0.5, 2.0, 5.0):
        for a0 in (10.0, 40.0):
            r = minimize(obj, [b0] + [a0] * nel, method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-6, 'fatol': 1e-8})
            if best is None or r.fun < best.fun:
                best = r
    return best.x, len(keys)


def stats(x):
    x = np.array([v for v in x if v is not None])
    return f'MAD {np.mean(np.abs(x)):6.1f} mean {np.mean(x):+6.1f} max {np.max(np.abs(x)):6.1f} (n={len(x)})' if len(x) else 'n=0'


def main():
    out = {}
    for csr in (True, False):
        T = build(csr)
        tag = 'CSR_T3' if csr else 'noCSR'
        print(f'\n===== diagonal {tag}: {len(T)} TS with diabats =====')
        # required coupling: E* such that I = 0
        rows = []
        for k, o in sorted(T.items()):
            lvl = 'dlpno' if 'dlpno' in o else 'wb97x3c'
            if lvl not in o:
                continue
            rf, rr = o[lvl]
            Estar = 0.5 * ((o['sep_f'] + rf / K) + (o['sep_r'] + rr / K))   # TS energy with I = 0
            M = 0.5 * (o['EA'] + o['EB']); D = 0.5 * (o['EA'] - o['EB'])
            g = (M - Estar) ** 2 - D ** 2
            hreq = np.sqrt(g) * K if (M - Estar) > abs(D) else float('nan')
            o['hreq'] = hreq; o['Estar'] = Estar
            rows.append((k, lvl, I_of(o, o['Eb2'], lvl), I_of(o, o['EA'], lvl), I_of(o, o['EB'], lvl),
                         I_of(o, min(o['EA'], o['EB']), lvl), (o['EA'] - o['EB']) * K, hreq, o['ra'], o['rb'], o['sa'], o['sb']))
        print(f'{"TS":7s} {"ref":5s} {"I_b2":>7s} {"I_A":>7s} {"I_B":>7s} {"I_min":>7s} {"EA-EB":>7s} {"H12req":>7s}  rCNu  rCX   sNu  sX')
        for r in rows:
            print(f'{r[0]:7s}{"" if T[r[0]]["exact"] else "*"} {r[1][:5]:5s} {r[2]:7.1f} {r[3]:7.1f} {r[4]:7.1f} {r[5]:7.1f} {r[6]:7.1f} {r[7]:7.1f}  {r[8]:.2f} {r[9]:.2f} {r[10]:.2f} {r[11]:.2f}')
        dl = [k for k in T if 'dlpno' in T[k]]
        ex = [k for k in dl if T[k]['exact']]
        print(f'exact diabats (3 fragments, both groups their own fragment): {len(ex)} of {len(dl)} DLPNO TS; * = CH3-merged fallback')
        print('  exact subset: I b2', stats([I_of(T[k], T[k]['Eb2']) for k in ex]), '| I minD', stats([I_of(T[k], min(T[k]['EA'], T[k]['EB'])) for k in ex]))
        print('  fallback subset: I b2', stats([I_of(T[k], T[k]['Eb2']) for k in dl if k not in ex]), '| I minD', stats([I_of(T[k], min(T[k]['EA'], T[k]['EB'])) for k in dl if k not in ex]))
        print('I vs DLPNO, b2 run with this diagonal :', stats([I_of(T[k], T[k]['Eb2']) for k in dl]))
        print('I vs DLPNO, min diabat (H12 = 0)      :', stats([I_of(T[k], min(T[k]['EA'], T[k]['EB'])) for k in dl]))
        hr = [T[k]['hreq'] for k in dl]
        print(f'H12 required (DLPNO, n={len(dl)}): reachable {sum(np.isfinite(hr))}, median {np.nanmedian(hr):.1f}, '
              f'min {np.nanmin(hr):.1f}, max {np.nanmax(hr):.1f} kcal/mol')
        res = {}
        els = sorted({ATT[T[k][g]] for k in T for g in ('a', 'b')}); eidx = {e: i for i, e in enumerate(els)}
        for tr_name, train in (('BH76_4', BH76), ('HAL_6', HAL6)):
            p, ntr = fit(T, [k for k in T if k in train], 'global')
            test = [k for k in dl if k not in train]
            Itr = [I_of(T[k], evb(T[k]['EA'], T[k]['EB'], h12(T[k], p, 'global'))) for k in train if k in dl]
            Ite = [I_of(T[k], evb(T[k]['EA'], T[k]['EB'], h12(T[k], p, 'global'))) for k in test]
            Ib2 = [I_of(T[k], T[k]['Eb2']) for k in test]
            Imin = [I_of(T[k], min(T[k]['EA'], T[k]['EB'])) for k in test]
            Iw = [I_of(T[k], evb(T[k]['EA'], T[k]['EB'], h12(T[k], p, 'global')), 'wb97x3c') for k in T if 'dlpno' not in T[k] and 'wb97x3c' in T[k]]
            Iwb2 = [I_of(T[k], T[k]['Eb2'], 'wb97x3c') for k in T if 'dlpno' not in T[k] and 'wb97x3c' in T[k]]
            hts = [h12(T[k], p, 'global') * K for k in T]
            hcp = [h12(c, p, 'global') * K for k in T for c in T[k]['cplx']]
            print(f'\n[{tr_name}, global A, beta] beta {p[0]:.3f}  A {p[1]:.2f} kcal/mol  (train n={ntr})')
            print('  train I EVB :', stats(Itr))
            print('  test  I b2  :', stats(Ib2)); print('  test  I minD:', stats(Imin)); print('  test  I EVB :', stats(Ite))
            print('  I-TS vs wB97X-3c, b2 :', stats(Iwb2), '\n  I-TS vs wB97X-3c, EVB:', stats(Iw))
            print(f'  H12 at TS: median {np.median(hts):.1f} min {np.min(hts):.1f} max {np.max(hts):.1f}; at complexes: median {np.median(hcp):.2f} max {np.max(hcp):.2f} kcal/mol (n={len(hcp)})')
            # complexes: EVB vs min diabat vs b2 (energy change and binding error)
            dcp = []; bind_evb = []; bind_b2 = []; bind_min = []
            for k in T:
                for c in T[k]['cplx']:
                    ee = evb(c['EA'], c['EB'], h12(c, p, 'global'))
                    dcp.append((ee - min(c['EA'], c['EB'])) * K)
                    if c['bind_ref'] is not None:
                        bind_evb.append((ee - c['sep']) * K - c['bind_ref']); bind_b2.append((c['Eb2'] - c['sep']) * K - c['bind_ref'])
                        bind_min.append((min(c['EA'], c['EB']) - c['sep']) * K - c['bind_ref'])
            print(f'  complexes: EVB - min diabat median {np.median(dcp):+.2f} max |.| {np.max(np.abs(dcp)):.2f} kcal/mol (n={len(dcp)})')
            print('  complex binding err b2 :', stats(bind_b2)); print('  complex binding err minD:', stats(bind_min)); print('  complex binding err EVB:', stats(bind_evb))
            res[tr_name] = {'p': p.tolist(), 'test_b2': Ib2, 'test_evb': Ite, 'test_keys': test}
        # leave-one-TS-out, global and per element
        for form in ('global', 'element'):
            loo = []
            for k in dl:
                tr = [j for j in dl if j != k]
                p, _ = fit(T, tr, form, eidx)
                if form == 'element' and any(ATT[T[k][g]] not in {ATT[T[j][x]] for j in tr for x in ('a', 'b')} for g in ('a', 'b')):
                    continue
                loo.append(I_of(T[k], evb(T[k]['EA'], T[k]['EB'], h12(T[k], p, form, eidx))))
            print(f'leave-one-TS-out ({form}): I EVB', stats(loo))
        # leave-one-element-out (global form): remove every TS containing element e from training
        loeo = []
        for e in els:
            tr = [j for j in dl if e not in (ATT[T[j]['a']], ATT[T[j]['b']])]
            te = [j for j in dl if j not in tr]
            if len(tr) < 3 or not te:
                continue
            p, _ = fit(T, tr, 'global')
            Ie = [I_of(T[k], evb(T[k]['EA'], T[k]['EB'], h12(T[k], p, 'global'))) for k in te]
            loeo += Ie
            print(f'  LOEO {e:2s}: train n={len(tr)} test n={len(te)} beta {p[0]:.2f} A {p[1]:.1f}  I EVB {stats(Ie)}  I b2 {stats([I_of(T[k], T[k]["Eb2"]) for k in te])}')
        print('  LOEO pooled (TS can appear for two elements):', stats(loeo))
        out[tag] = {'T': {k: {kk: vv for kk, vv in o.items() if kk != 'cplx'} for k, o in T.items()}, 'fits': res}
    json.dump(out, open(f'{HERE}/q2b_evb.json', 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
