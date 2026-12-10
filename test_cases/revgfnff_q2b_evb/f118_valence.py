#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q F1.18). Offline test of the operator idea 'valence equalisation' (bond-valence model after
# Brown, linear with Lagrange/penalty): does the change of the carrier-bond orders of the site atom between A- and HA explain part of the
# n_heavy dependence of the anion PA error?
# Status: AI-generated (🤖), machine-run (⚙️), not reviewed. No curcuma run, no ORCA run, no build. Inputs (existing data only):
#   f14_species_table.json (err_b2 = curcuma b2 - DLPNO, kcal/mol, anion PA = E(HA) - E(A-); site index of the ion),
#   f110_esp_followup.json (aprime_rows: dT = T(HA) - T(A-) per term, b2, md5 a8c2bedf; n_heavy per species),
#   f15_descriptors.json (curcuma bond list of the ion, used only to check the distance bond graph),
#   ../../../_q0_orca/jobs/<job>/out.log (r2SCAN-3c Opt+Freq job: LAST 'Mayer bond orders larger than 0.1' block, ion AND neutral)
#   and .../result.json (r2SCAN-3c minimum geometry).
# Why r2SCAN-3c Mayer and not f16 (PBE0/def2-TZVPD): f16 holds Mayer for the ions only (no neutral), so A- minus HA is not available
#   there; the r2SCAN-3c jobs print Mayer for both partners at one level (def2-mTZVPP, no diffuse functions).
# Decisions fixed BEFORE the first run (D1-D7):
#   D1 bond graph: d_ij < 1.25 (r_i + r_j), covalent radii below; checked against the curcuma bonds of the ion (f15), mismatches printed.
#   D2 site in HA: the atom of the site element whose heavy-neighbour element multiset equals that of the ion site and whose H count is
#      one more; ties (symmetry-equivalent atoms) -> the candidate with the smallest |x| difference is NOT used; the first candidate is used.
#   D3 x_dft = sum_{j in N(site, A-)} B_ij(A-) - [ sum_{j in N(site, HA)} B_ij(HA) - mean_{H in N(site, HA)} B_iH(HA) ]
#      (Mayer, graph neighbours only; a pair missing from the > 0.1 list counts as 0) = gain of the remaining carrier bonds of the site.
#   D4 x_brown: same functional on b from a soft valence equalisation on the bond graph, no fitted parameter:
#        minimise  sum_edges (b_e - 1)^2 / (2 s) + sum_i (sum_{e in i} b_e - V_i)^2 / (2 k),  s = k = 1,
#        V = formal valence H 1, C 4, N 3, O 2, S 2, P 3, F/Cl/Br/I 1, the same V in A- and HA (the lost X-H valence is redistributed);
#        solution (I/s + B^T B / k) b = 1/s + B^T V / k, B = unsigned N x E incidence matrix.
#   D5 model per counted test: err_b2 = c_Z + beta x (one global slope), LOO within element (31 of 35 anions; halides are singletons),
#      M0 = 28.5 kcal/mol (f115 S0). Pass: LOO-MAD <= 0.85 M0 AND p < 0.05/2 (20000 permutations of x within element, statistic LOO-MAD)
#      AND beta < 0. Counted tests: 2 (x_dft, x_brown).
#   D6 sign: beta < 0 is the plausible sign: x > 0 = DFT carrier bonds of the anion gain bond order; the GFN-FF bond term has no such
#      response -> model anion under-stabilised -> model PA = E(HA) - E(A-) too low -> err more negative.
#   D7 not counted, printed: within-element Pearson r of x with n_heavy, with dT_Bond (b2 logs) and with err_b2; pooled within-element
#      slope dx/dn_heavy; series NH2- -> CH3NH- -> (CH3)2N- and OH- -> CH3O- -> CH3COO- per bond.
# usage: python3 f118_valence.py [--perm 20000] > f118_valence.out   (writes f118_valence.json)
import os, re, json, argparse
import numpy as np
from collections import Counter
from f115_substituent import perm_within, loo_global, center

HERE = os.path.dirname(os.path.abspath(__file__)); Q0 = os.path.abspath(f'{HERE}/../../../_q0_orca/jobs')
RCOV = {'H': .32, 'C': .75, 'N': .71, 'O': .63, 'F': .64, 'P': 1.11, 'S': 1.03, 'Cl': .99, 'Br': 1.14, 'I': 1.33}
VAL = {'H': 1, 'C': 4, 'N': 3, 'O': 2, 'S': 2, 'P': 3, 'F': 1, 'Cl': 1, 'Br': 1, 'I': 1}
M0 = 28.5; ALPHA = 0.05 / 2
SERIES = [['NH2-', 'CH3NH-', '(CH3)2N-'], ['OH-', 'CH3O-', 'CH3COO-']]


def mayer(job):
    s = open(f'{Q0}/{job}/out.log').read().split('Mayer bond orders larger than 0.1')[-1]
    s = s.split('\n\n')[0]
    B = {}
    for a, b, v in re.findall(r'B\(\s*(\d+)-\w+\s*,\s*(\d+)-\w+\s*\)\s*:\s*(-?[\d.]+)', s):
        B[(int(a), int(b))] = B[(int(b), int(a))] = float(v)
    return B


def geom(job):
    g = json.load(open(f'{Q0}/{job}/result.json'))['geometry']
    return [a[0] for a in g], np.array([a[1:4] for a in g], float)


def graph(el, R):
    n = len(el); E = []
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(R[i] - R[j]) < 1.25 * (RCOV[el[i]] + RCOV[el[j]]): E.append((i, j))
    return E


def nbrs(E, i): return [b if a == i else a for a, b in E if i in (a, b)]


def brown(el, E):
    n, m = len(el), len(E)
    if m == 0: return {}
    B = np.zeros((n, m))
    for e, (a, b) in enumerate(E): B[a, e] = B[b, e] = 1.0
    V = np.array([VAL[x] for x in el], float)
    b = np.linalg.solve(np.eye(m) + B.T @ B, np.ones(m) + B.T @ V)
    out = {}
    for e, (i, j) in enumerate(E): out[(i, j)] = out[(j, i)] = float(b[e])
    return out


def site_neutral(el_i, E_i, s, el_n, E_n):
    hv = Counter(el_i[k] for k in nbrs(E_i, s) if el_i[k] != 'H'); nh = sum(1 for k in nbrs(E_i, s) if el_i[k] == 'H')
    c = [k for k in range(len(el_n)) if el_n[k] == el_i[s] and Counter(el_n[j] for j in nbrs(E_n, k) if el_n[j] != 'H') == hv
         and sum(1 for j in nbrs(E_n, k) if el_n[j] == 'H') == nh + 1]
    assert c, 'no site candidate'
    return c[0], len(c)


def x_of(bo_i, E_i, s, el_n, bo_n, E_n, sn):
    a = sum(bo_i.get((s, j), 0.0) for j in nbrs(E_i, s))
    nn = nbrs(E_n, sn); hs = [bo_n.get((sn, j), 0.0) for j in nn if el_n[j] == 'H']
    return a - (sum(bo_n.get((sn, j), 0.0) for j in nn) - float(np.mean(hs)))


def within_r(g, a, b):
    a, b = center(g, a), center(g, b); return float(a @ b / np.sqrt((a @ a) * (b @ b)))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--perm', type=int, default=20000); a = ap.parse_args()
    f14 = [s for s in json.load(open(f'{HERE}/f14_species_table.json'))['species'] if s['role'] == 'anion']
    f110 = json.load(open(f'{HERE}/f110_esp_followup.json'))
    nhv = {s['label']: s['n_heavy'] for s in f110['species']}; dT = {r['label']: r['dT'] for r in f110['aprime_rows']}
    f15 = json.load(open(f'{HERE}/f15_descriptors.json'))
    T = []; notes = []
    for s in f14:
        lab = s['label']; si = s['site_index']
        el_i, R_i = geom(s['ion_job']); el_n, R_n = geom(s['neutral_job'])
        E_i, E_n = graph(el_i, R_i), graph(el_n, R_n)
        cb = sorted(tuple(sorted(b[:2])) for b in f15[lab]['bonds']) if lab in f15 else None
        if cb is not None and cb != sorted(E_i): notes.append(f'{lab}: distance graph != curcuma bonds ({len(E_i)} vs {len(cb)})')
        if len(el_i) == 1:
            T.append({'label': lab, 'el': s['element'], 'n_heavy': 0, 'x_dft': 0.0, 'x_brown': 0.0, 'err': s['err_b2'],
                      'dBond': dT[lab]['Bond'], 'ncand': 1}); continue
        sn, nc = site_neutral(el_i, E_i, si, el_n, E_n)
        Mi, Mn = mayer(s['ion_job']), mayer(s['neutral_job']); Bi, Bn = brown(el_i, E_i), brown(el_n, E_n)
        nh = sum(1 for k in nbrs(E_i, si) if el_i[k] != 'H'); assert nh == nhv[lab], (lab, nh, nhv[lab])
        bonds = []
        for j in nbrs(E_i, si):
            bonds.append({'pair': f'{el_i[si]}-{el_i[j]}', 'mayer_ion': Mi.get((si, j), 0.0), 'brown_ion': Bi[(si, j)]})
        hn = [Mn.get((sn, j), 0.0) for j in nbrs(E_n, sn) if el_n[j] == 'H']
        bonds_n = [{'pair': f'{el_n[sn]}-{el_n[j]}', 'mayer_neu': Mn.get((sn, j), 0.0), 'brown_neu': Bn[(sn, j)]} for j in nbrs(E_n, sn)]
        T.append({'label': lab, 'el': s['element'], 'n_heavy': nh, 'ncand': nc, 'site_neutral': sn,
                  'x_dft': x_of(Mi, E_i, si, el_n, Mn, E_n, sn), 'x_brown': x_of(Bi, E_i, si, el_n, Bn, E_n, sn),
                  'err': s['err_b2'], 'dBond': dT[lab]['Bond'], 'bonds_ion': bonds, 'bonds_neutral': bonds_n, 'BH_removed_mean': float(np.mean(hn))})
    print('F1.18 offline valence-equalisation test (anions, b2, err = curcuma - DLPNO, kcal/mol). Decisions D1-D7 in the header (fixed before the run).')
    for n_ in notes: print('  graph note:', n_)
    print('  ties in the neutral site (symmetry-equivalent candidates, first used):', [(t['label'], t['ncand']) for t in T if t['ncand'] > 1])
    print('\n| species | el | n_heavy | x_dft (r2SCAN-3c Mayer) | x_brown | dT_Bond | err_b2 |')
    for t in T: print(f"| {t['label']} | {t['el']} | {t['n_heavy']} | {t['x_dft']:+.3f} | {t['x_brown']:+.3f} | {t['dBond']:+.1f} | {t['err']:+.1f} |")
    els = sorted({t['el'] for t in T}); g = np.array([els.index(t['el']) for t in T]); y = np.array([t['err'] for t in T])
    nh = np.array([t['n_heavy'] for t in T], float); dB = np.array([t['dBond'] for t in T])
    main_ = np.array([np.sum(g == G) >= 2 for G in g])
    r0 = loo_global(g, y[None], np.zeros((1, len(y), 0)))[0]; m0 = float(np.nanmean(np.abs(r0)))
    print(f'\nM0 reproduced: LOO-MAD {m0:.2f} kcal/mol, n LOO = {int(np.sum(~np.isnan(r0)))} (task: 28.5, 31)')
    rng = np.random.default_rng(20261213); res = {'M0': m0, 'tests': {}, 'species': T, 'notes': notes}
    gm, (ym, nhm, dBm) = g[main_], (y[main_], nh[main_], dB[main_])
    print('\n| x | r(x, n_heavy) | slope dx/dn_heavy | r(x, dT_Bond) | r(x, err) | beta kcal/mol per unit | LOO-MAD | /M0 | p (perm, within el.) | pass |')
    for name in ('x_dft', 'x_brown'):
        x = np.array([t[name] for t in T]); xm = x[main_]
        X = perm_within(g, x, a.perm, rng)
        r = loo_global(g, np.broadcast_to(y, (a.perm, len(y))).copy(), X[:, :, None])
        mad = np.nanmean(np.abs(r), 1); p = float((1 + np.sum(mad[1:] <= mad[0])) / a.perm)
        xc, yc = center(gm, xm), center(gm, ym); beta = float(xc @ yc / (xc @ xc))
        nc = center(gm, nhm); slope = float(nc @ xc / (nc @ nc))
        ok = bool(mad[0] <= 0.85 * M0 and p < ALPHA and beta < 0)
        row = {'r_nheavy': within_r(gm, xm, nhm), 'slope_per_nheavy': slope, 'r_dBond': within_r(gm, xm, dBm), 'r_err': within_r(gm, xm, ym),
               'beta': beta, 'loo_mad': float(mad[0]), 'ratio': float(mad[0] / M0), 'p': p, 'pass': ok}
        res['tests'][name] = row
        print(f"| {name} | {row['r_nheavy']:+.2f} | {slope:+.3f} | {row['r_dBond']:+.2f} | {row['r_err']:+.2f} | {beta:+.1f} | {mad[0]:.1f} | {mad[0]/M0:.3f} | {p:.4f} | {'yes' if ok else 'no'} |")
    print(f'n = {int(main_.sum())} anions in C, N, O, P, S (within-element statistics); comparison n_heavy S1 (F1.15): LOO-MAD 25.7, ratio 0.902, p 0.0088')
    print(f'not counted: r(n_heavy, dT_Bond) within element = {within_r(gm, nhm, dBm):+.2f}, r(dT_Bond, err) = {within_r(gm, dBm, ym):+.2f}')
    print('\nseries (per carrier bond, ion | neutral; Mayer r2SCAN-3c and Brown; mean B of the site-H bonds of HA = removed bond):')
    for ser in SERIES:
        for lab in ser:
            t = next(u for u in T if u['label'] == lab)
            bi = ', '.join(f"{b['pair']} {b['mayer_ion']:.3f}/{b['brown_ion']:.3f}" for b in t['bonds_ion'])
            bn = ', '.join(f"{b['pair']} {b['mayer_neu']:.3f}/{b['brown_neu']:.3f}" for b in t['bonds_neutral'])
            print(f"  {lab}: ion [{bi}] | HA [{bn}] | B_XH(HA) {t['BH_removed_mean']:.3f} | x_dft {t['x_dft']:+.3f} x_brown {t['x_brown']:+.3f}")
    json.dump(res, open(f'{HERE}/f118_valence.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
