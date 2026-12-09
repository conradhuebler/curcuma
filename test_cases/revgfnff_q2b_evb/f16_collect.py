#!/usr/bin/env python3
# Claude Generated (Dec 9, 2026, RWP-Q F1.6). Data collection only (no model fit, no evaluation): reference atomic charges of the 64
# ions of f14_species_table.json from ORCA 6.1.0 single points on the r2SCAN-3c minima (jobs of _q0_orca, gen/make_inputs_p10.py).
# Levels: C10 = PBE0/def2-TZVPD TightSCF (hirshfeld, chelpg, mbis, loewdin, mulliken, iao, mayer), D10 = wB97X-V/def2-TZVPD (same),
#         R2 = Hirshfeld of the r2SCAN-3c Opt+Freq job itself (no new calculation; absent for the four halide atoms).
# Per species and scheme: all atom charges, charge at the site atom of the table, sum over the family (all atoms of the site element),
# sum over the curcuma group (site atom plus every atom with |q2| > 0.2 in curcuma's Phase-2 charge, as in the table). Curcuma q1/q2 copied.
# Missing values stay null (never replaced). Output: f16_ref_charges.json; with --describe the descriptive tables (per element and
# role: range of reference site charge next to range of curcuma q1/q2, Pearson and Spearman inside the element) are printed.
# Status: AI-generated, machine-run, not reviewed. usage: python3 f16_collect.py [--q0 DIR] [--describe]
import os, sys, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCHEMES = ('hirshfeld', 'chelpg', 'mbis', 'loewdin', 'mulliken', 'iao')


def spearman(a, b):
    ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b))
    # average ranks for ties
    def rk(x):
        x = np.asarray(x, float); o = np.argsort(x, kind='stable'); r = np.empty(len(x)); r[o] = np.arange(len(x))
        for v in np.unique(x):
            m = x == v; r[m] = r[m].mean()
        return r
    return float(np.corrcoef(rk(a), rk(b))[0, 1])


def pearson(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--q0', default=os.path.join(HERE, '../../../_q0_orca'))
    ap.add_argument('--describe', action='store_true'); a = ap.parse_args(); q0 = os.path.abspath(a.q0)
    tab = json.load(open(os.path.join(HERE, 'f14_species_table.json')))['species']; out = []
    for r in tab:
        site = r['site_index']; n = r['n_atoms']
        grp = sorted({site} | {x['index'] for x in r['atoms_abs_q2_gt_0p2']})
        e = {'label': r['label'], 'element': r['element'], 'role': r['role'], 'charge': r['charge'], 'ion_job': r['ion_job'],
             'site_index': site, 'n_atoms': n, 'group_indices': grp,
             'curcuma': {'q1_site': r['q1_site'], 'q2_site': r['q2_site'], 'sum_q2_family': r['sum_q2_family'],
                         'group': [{'index': x['index'], 'element': x['element'], 'q1': x['q1'], 'q2': x['q2']} for x in r['atoms_abs_q2_gt_0p2']]},
             'levels': {}}
        for lev, pre in (('PBE0/def2-TZVPD', 'C10_'), ('wB97X-V/def2-TZVPD', 'D10_')):
            p = f"{q0}/jobs/{pre}{r['ion_job']}/charges_p10.json"
            c = json.load(open(p)) if os.path.exists(p) else None
            ok = bool(c and c['normal_termination'] and c['scf_not_converged'] == 0)
            L = {'ok': ok, 'energy_eh': c['energy_eh'] if c else None, 'schemes': {}}
            if ok:
                el = c['elements']; assert len(el) == n, (r['label'], len(el), n)
                fam = [i for i in range(n) if el[i] == r['site_element']]
                for s in SCHEMES:
                    q = c[s]
                    if s == 'iao' and q is None and n == 1: q = [float(r['charge'])]  # single atom: IAO charge = ion charge by construction (no orca_loc run)
                    if q is None: L['schemes'][s] = None; continue
                    L['schemes'][s] = {'q': q, 'site': q[site], 'family_sum': sum(q[i] for i in fam), 'group_sum': sum(q[i] for i in grp), 'sum': sum(q)}
                if c['mayer']:
                    m = c['mayer']; L['mayer'] = {'qa': m['qa'], 'valence': m['valence'], 'bonded_valence': m['bonded_valence'],
                                                   'site_valence': m['valence'][site], 'site_bonded_valence': m['bonded_valence'][site], 'bond_orders_gt_0p1': m['bonds']}
            e['levels'][lev] = L
        p = f"{q0}/jobs/{r['ion_job']}/result.json"; rj = json.load(open(p)); h = rj.get('hirshfeld')
        e['levels']['r2SCAN-3c (Opt+Freq job)'] = {'ok': bool(h), 'schemes': {'hirshfeld': ({'q': h, 'site': h[site], 'family_sum': sum(h[i] for i, g in enumerate(rj['geometry']) if g[0] == r['site_element']),
                                                                                          'group_sum': sum(h[i] for i in grp), 'sum': sum(h)} if h else None)}}
        out.append(e)
    json.dump({'meta': {'source': 'ORCA 6.1.0 on r2SCAN-3c minima, gas phase, one conformer; schemes are not observables',
                        'levels': 'C10 PBE0/def2-TZVPD TightSCF; D10 wB97X-V/def2-TZVPD TightSCF; R2 r2SCAN-3c Hirshfeld of the Opt job',
                        'chelpg': 'grid 0.3 A, rmax 3.0 A, total charge constrained', 'mbis': '! MBIS', 'iao': 'orca_loc IAO-IBO, omin 0 (core included)',
                        'group': 'site atom plus atoms with |q2| > 0.2 (curcuma Phase 2) as in f14_species_table.json', 'family': 'all atoms of the site element'},
               'species': out}, open(os.path.join(HERE, 'f16_ref_charges.json'), 'w'), indent=1)
    print('wrote f16_ref_charges.json', len(out), 'species')
    if a.describe:
        for lev in ('PBE0/def2-TZVPD', 'wB97X-V/def2-TZVPD'):
            describe(out, lev)


def describe(out, lev):
    rows = {}
    for e in out: rows.setdefault((e['element'], e['role']), []).append(e)
    print(f'Reference charge at the site atom per element and role ({lev}); curcuma q1 (Phase 1) and q2 (Phase 2) at the site atom; r = correlation curcuma-q vs reference-q within the group (n species)')
    for sch in SCHEMES + (('hirshfeld_r2scan3c',) if lev.startswith('PBE0') else ()):
        print(f'\n== scheme {sch}')
        print(f'{"el":3s}{"role":7s}{"n":>3s} | {"ref min":>8s}{"max":>8s}{"sd":>7s} | {"q2 min":>8s}{"max":>8s}{"sd":>7s} | {"q1 min":>8s}{"max":>8s}{"sd":>7s} | {"P(q2)":>6s}{"S(q2)":>6s}{"P(q1)":>6s}{"S(q1)":>6s}')
        for (el, role), es in sorted(rows.items()):
            if sch == 'hirshfeld_r2scan3c':
                ref = [e['levels']['r2SCAN-3c (Opt+Freq job)']['schemes']['hirshfeld'] for e in es]
            else:
                ref = [e['levels'][lev]['schemes'].get(sch) if e['levels'][lev]['ok'] else None for e in es]
            keep = [(r_['site'], e['curcuma']['q2_site'], e['curcuma']['q1_site']) for r_, e in zip(ref, es) if r_]
            if not keep: print(f'{el:3s}{role:7s}  0 | no data'); continue
            R, Q2, Q1 = (np.array(x) for x in zip(*keep)); n = len(R)
            def corr(f, x):
                return f'{f(x, R):6.2f}' if n >= 3 and np.std(x) > 0 and np.std(R) > 0 else '   n/a'
            print(f'{el:3s}{role:7s}{n:3d} | {R.min():8.3f}{R.max():8.3f}{R.std(ddof=1) if n > 1 else 0:7.3f} | {Q2.min():8.3f}{Q2.max():8.3f}{Q2.std(ddof=1) if n > 1 else 0:7.3f} | '
                  f'{Q1.min():8.3f}{Q1.max():8.3f}{Q1.std(ddof=1) if n > 1 else 0:7.3f} | {corr(pearson, Q2)}{corr(spearman, Q2)}{corr(pearson, Q1)}{corr(spearman, Q1)}')


main()
