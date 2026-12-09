#!/usr/bin/env python3
# Claude Generated (Dec 10, 2026, RWP-Q F1.8). Data collection and description only (no model fit): independent reference-charge schemes for the
# 64 ions of f14_species_table.json, computed by _q0_orca/f18_run.py (PBE0/def2-TZVPD densities of the F1.6 level-1 jobs C10_*):
#   mk       Merz-Kollman ESP fit, shells 1.4/1.6/1.8/2.0 x vdW (MK radii), 1 point/A^2, total charge constrained
#   mk6      same, 6 points/A^2
#   resp     RESP-like: mk6 points + hyperbolic restraint on non-H atoms (a = 0.001, b = 0.1 e, one stage, no equivalence)
#   becke    Becke fuzzy-cell charges (Bragg radii, 3 smoothing steps) on a product grid of the density rebuilt from the gbw (orca_2json)
#   chelpg_own  own CHELPG fit with own lattice, potential from orca_vpot = control against ORCA's CHELPG (not a new scheme)
# Output: f18_ref_charges2.json (structure of f16_ref_charges.json: per species, level, scheme: q, site, family_sum, group_sum, sum).
# --describe prints per element and role: range of the new site charges, Pearson/Spearman with CHELPG, Hirshfeld, MBIS, IAO (F1.6 values of the
# ORCA output) and curcuma q2, and the F1.7 anion check r(err_b2_csr, q_scheme - q2). Missing values stay null (never replaced).
# Status: AI-generated, machine-run, not reviewed. usage: python3 f18_collect.py [--q0 DIR] [--describe]
import os, sys, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NEW = ('mk', 'mk6', 'resp', 'becke')
LEV = 'PBE0/def2-TZVPD'


def rk(x):
    x = np.asarray(x, float); o = np.argsort(x, kind='stable'); r = np.empty(len(x)); r[o] = np.arange(len(x))
    for v in np.unique(x):
        m = x == v; r[m] = r[m].mean()
    return r


def pear(a, b): return float(np.corrcoef(a, b)[0, 1])
def spear(a, b): return float(np.corrcoef(rk(a), rk(b))[0, 1])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--q0', default=os.path.join(HERE, '../../../_q0_orca')); ap.add_argument('--describe', action='store_true')
    a = ap.parse_args(); q0 = os.path.abspath(a.q0)
    tab = {r['label']: r for r in json.load(open(os.path.join(HERE, 'f14_species_table.json')))['species']}
    f16 = {r['label']: r for r in json.load(open(os.path.join(HERE, 'f16_ref_charges.json')))['species']}
    out = []
    for lab, r in tab.items():
        site = r['site_index']; n = r['n_atoms']; grp = f16[lab]['group_indices']
        p = f"{q0}/f18/C10_{r['ion_job']}/charges_f18.json"
        c = json.load(open(p)) if os.path.exists(p) else None
        e = {'label': lab, 'element': r['element'], 'role': r['role'], 'charge': r['charge'], 'ion_job': r['ion_job'], 'site_index': site, 'n_atoms': n,
             'group_indices': grp, 'curcuma': f16[lab]['curcuma'], 'levels': {}}
        L = {'ok': bool(c), 'schemes': {}, 'checks': c['checks'] if c else None}
        if c:
            el = c['elements']; assert len(el) == n, lab
            fam = [i for i in range(n) if el[i] == r['site_element']]
            for s in ('chelpg_own',) + NEW:
                q = c['schemes'].get(s)
                if q is None: L['schemes'][s] = None; continue
                L['schemes'][s] = {'q': q, 'site': q[site], 'family_sum': sum(q[i] for i in fam), 'group_sum': sum(q[i] for i in grp), 'sum': sum(q)}
        e['levels'][LEV] = L; out.append(e)
    json.dump({'meta': {'source': 'ORCA 6.1.0 densities (PBE0/def2-TZVPD, r2SCAN-3c minima, F1.6 level 1); ESP by orca_vpot, fits and Becke in numpy (_q0_orca/f18_lib.py)',
                        'schemes': {'mk': 'Merz-Kollman, shells 1.4/1.6/1.8/2.0 x vdW (H 1.20 C 1.50 N 1.50 O 1.40 F 1.35 P 1.80 S 1.75 Cl 1.75 Br 1.85 I 1.98 A), 1 pt/A^2, total charge only',
                                    'mk6': 'as mk, 6 pt/A^2', 'resp': 'mk6 points, hyperbolic restraint a=0.001 b=0.1 on non-H atoms, one stage, no equivalence',
                                    'becke': 'Becke 1988 cells, Bragg radii (H 0.35), 100 radial x 24x48 angular points per atom',
                                    'chelpg_own': 'control: own CHELPG lattice 0.3 A rmax 3.0 and ORCA radii, potential from orca_vpot'},
                        'single_atoms': 'the four halide atoms: every scheme = ion charge by construction (one centre)',
                        'group': 'site atom plus atoms with |q2| > 0.2, as f14/f16', 'family': 'all atoms of the site element'}, 'species': out},
              open(os.path.join(HERE, 'f18_ref_charges2.json'), 'w'), indent=1)
    print('wrote f18_ref_charges2.json', len(out), 'species', sum(1 for e in out if e['levels'][LEV]['ok']), 'with data')
    if a.describe: describe(out, f16, tab)


def describe(out, f16, tab):
    rows = {}
    for e in out: rows.setdefault((e['element'], e['role']), []).append(e)
    refs = [('CHELPG', 'chelpg'), ('Hirshfeld', 'hirshfeld'), ('MBIS', 'mbis'), ('IAO', 'iao')]
    for sch in NEW:
        print(f'\n== scheme {sch}: site charge range per element and role; correlation (Pearson/Spearman) of the site charge with ORCA schemes and curcuma q2')
        print(f'{"el":3s}{"role":7s}{"n":>3s} | {"min":>7s}{"max":>7s}{"sd":>6s} | ' + ''.join(f'{n:>11s}' for n, _ in refs) + f'{"q2":>11s}')
        for (el, role), es in sorted(rows.items()):
            d = [(x['levels'][LEV]['schemes'][sch]['site'], [f16[x['label']]['levels'][LEV]['schemes'][k]['site'] for _, k in refs], x['curcuma']['q2_site'])
                 for x in es if x['levels'][LEV]['ok'] and x['n_atoms'] > 1]
            if len(d) < 3: print(f'{el:3s}{role:7s}{len(d):3d} | n < 3, omitted'); continue
            v = np.array([t[0] for t in d]); R = np.array([t[1] for t in d]); q2 = np.array([t[2] for t in d])
            cs = ''.join(f'{pear(v, R[:, i]):6.2f}/{spear(v, R[:, i]):4.2f}' for i in range(len(refs))) + f'{pear(v, q2):6.2f}/{spear(v, q2):4.2f}'
            print(f'{el:3s}{role:7s}{len(d):3d} | {v.min():7.2f}{v.max():7.2f}{v.std(ddof=1):6.2f} | {cs}')
    print('\n== F1.7 check: r(err_b2_csr, dq) within element, anions, dq = q_scheme(site) - q2(site); err = curcuma minus DLPNO, b2 + CSR')
    cols = [('CHELPG(ORCA)', 'f16', 'chelpg'), ('Hirshfeld', 'f16', 'hirshfeld'), ('MBIS', 'f16', 'mbis'), ('IAO', 'f16', 'iao'), ('Loewdin', 'f16', 'loewdin')] + [(s, 'f18', s) for s in NEW]
    print(f'{"el":3s}{"n":>3s} | ' + ''.join(f'{c[0]:>14s}' for c in cols))
    for el in ('C', 'N', 'O', 'P', 'S'):
        es = [x for x in out if x['element'] == el and x['role'] == 'anion' and x['n_atoms'] > 1 and x['levels'][LEV]['ok']]
        err = np.array([tab[x['label']]['err_b2_csr'] for x in es]); res = []
        for _, src, k in cols:
            dq = np.array([(x['levels'][LEV]['schemes'][k]['site'] if src == 'f18' else f16[x['label']]['levels'][LEV]['schemes'][k]['site']) - x['curcuma']['q2_site'] for x in es])
            res.append(pear(dq, err))
        print(f'{el:3s}{len(es):3d} | ' + ''.join(f'{r:14.2f}' for r in res))


main()
