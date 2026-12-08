#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q8; AI-generated, machine-tested only).
"""Q8 analysis of the runs of q8_md.py (docs/REV_GFNFF_Q8_REACT_NVE_LOSS_2026-12-08.md).

Per run: drift = slope of a linear fit of Etot (csv, incl. wall) over time in kcal/mol/ps (as Q7 q7_analyze.analyse_nve),
Etot end - start, number of 'REACT bond formed/broken' lines, sum of the logged rebuild dE_jump (kcal/mol), Etot change
inside +-1 fs of 'bond broken' lines vs elsewhere, Cl-O formations. Per arm: median drift (n = 6), median without
runs that contain Cl-O formation. Criterion (fixed before the runs): median drift <= 1/3 of the reference median
(Q7 react arm, test_cases/revgfnff_q7/runs/nve/*_react, same metric).
E0 reproducibility: Etot column of every csv row compared with the Q7 run (max |diff| in Eh, rows equal).
E0ev: REACT_EV / REACT_EVT lines grouped per kind; the term columns of REACT_EVT are bond angle dihedral inversion
bonded_rep nonbonded_rep coulomb dispersion hbond over_coord batm; residual = dE - their sum (the components the line
omits: xbond, atm, stors, hbcoop, hbq, ionq2, sqe_hardness, disp_tail).
usage: python3 q8_analyze.py [--runs DIR] [--out JSON]
"""
import argparse, glob, json, os, re, statistics, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q7 = os.path.join(HERE, '..', 'revgfnff_q7')
sys.path.insert(0, os.path.join(HERE, '..', '..', 'scripts'))
from react_quality import parse_log  # noqa: E402

EH = 627.5094740631
KJ = 4.184
ANSI = re.compile(r'\x1b\[[0-9;]*m')
EVENT = re.compile(r'REACT bond (formed|broken): (\S+) \(t = ([-+\d.]+) fs\)')
TERMS = ['bond', 'angle', 'dihedral', 'inversion', 'bonded_rep', 'nonbonded_rep', 'coulomb', 'dispersion', 'hbond',
         'over_coord', 'batm']


def csv_rows(d):
    f = glob.glob(f'{d}/**/*.md.csv', recursive=True)[0]
    rows = [r for r in (l.split(';') for l in open(f, encoding='utf-8-sig').read().splitlines()[1:]) if len(r) >= 16]
    return np.array([float(r[1]) for r in rows]) * 1000.0, np.array([float(r[6]) for r in rows])


def run_metrics(d):
    t, e = csv_rows(d)
    ek = e * EH
    slope = float(np.polyfit(t / 1000.0, ek, 1)[0])
    log = ANSI.sub('', open(f'{d}/md.log', errors='replace').read())
    ev = [(m.group(1), m.group(2), float(m.group(3))) for m in EVENT.finditer(log)]
    br = np.array([x[2] for x in ev if x[0] == 'broken'])
    de = np.diff(ek); tm = 0.5 * (t[1:] + t[:-1])
    inside = np.zeros(len(de), bool)
    for tb in br:
        inside |= np.abs(tm - tb) <= 1.0
    j = parse_log(log)
    clo = sum(1 for x in ev if x[0] == 'formed' and re.match(r'(Cl\d+-O\d+|O\d+-Cl\d+)$', x[1]))
    return {'dir': d, 't_end_fs': float(t[-1]), 'drift': slope, 'dEtot': float(ek[-1] - ek[0]),
            'n_formed': sum(1 for x in ev if x[0] == 'formed'), 'n_broken': int(len(br)), 'n_ClO': clo,
            'n_rebuild': j['n_rebuild'], 'sum_jump_kcal': j['sum_jump'] / KJ,
            'dE_inside': float(de[inside].sum()), 'dE_outside': float(de[~inside].sum())}


def eventlog(d):
    """REACT_EV kinds with their REACT_EVT term split (first copy per pair between two 'REACT bond' lines)."""
    by = {}
    pend, seen = None, set()
    for l in ANSI.sub('', open(f'{d}/md.log', errors='replace').read()).splitlines():
        l = re.sub(r'^\[[A-Z]+\]\s*', '', l)
        if l.startswith('REACT_EV '):
            p = l.split(); pend = (p[1], p[2], p[3])
        elif l.startswith('REACT_EVT ') and pend is not None:
            v = [float(x) for x in l.split()[1:]]
            if pend in seen:
                continue
            seen.add(pend)
            g = by.setdefault(pend[0], {'n': 0, 'dE': 0.0, **{k: 0.0 for k in TERMS}, 'resid': 0.0})
            g['n'] += 1; g['dE'] += v[0]
            for k, x in zip(TERMS, v[1:]):
                g[k] += x
            g['resid'] += v[0] - sum(v[1:])
        elif EVENT.search(l):
            seen = set()
    return by


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', default=f'{HERE}/runs'); ap.add_argument('--out', default=f'{HERE}/q8_results.json')
    a = ap.parse_args()
    out = {'ref': {}, 'arms': {}, 'e0_repro': {}, 'eventlog': {}}
    for d in sorted(glob.glob(f'{Q7}/runs/nve/*_react')):
        key = os.path.basename(d).replace('_react', '')
        out['ref'][key] = run_metrics(d)
    for ad in sorted(glob.glob(f'{a.runs}/*')):
        arm = os.path.basename(ad)
        out['arms'][arm] = {}
        for d in sorted(glob.glob(f'{ad}/*')):
            if not os.path.exists(f'{d}/result.json'):
                continue
            r = json.load(open(f'{d}/result.json'))
            m = run_metrics(d); m['rc'] = r['rc']; m['wall_s'] = r['wall_s']
            out['arms'][arm][os.path.basename(d)] = m
            if arm in ('E0', 'E0ev'):
                t0, e0 = csv_rows(f'{Q7}/runs/nve/{os.path.basename(d)}_react'); t1, e1 = csv_rows(d)
                n = min(len(e0), len(e1))
                out['e0_repro'][f'{arm}/{os.path.basename(d)}'] = {'rows': [len(e0), len(e1)], 'equal_rows': int((e0[:n] == e1[:n]).sum()),
                                                                     'max_abs_diff_eh': float(np.max(np.abs(e0[:n] - e1[:n])))}
            if arm == 'E0ev':
                out['eventlog'][os.path.basename(d)] = eventlog(d)
    def summ(runs):
        dr = [r['drift'] for r in runs.values()]
        nc = [r['drift'] for r in runs.values() if r['n_ClO'] == 0]
        return {'n': len(dr), 'median_drift': statistics.median(dr) if dr else None,
                'n_noClO': len(nc), 'median_drift_noClO': statistics.median(nc) if nc else None,
                'median_broken': statistics.median([r['n_broken'] for r in runs.values()]) if dr else None,
                'sum_broken': sum(r['n_broken'] for r in runs.values())}
    out['summary'] = {'ref': summ(out['ref']), **{k: summ(v) for k, v in out['arms'].items()}}
    json.dump(out, open(a.out, 'w'), indent=1)
    ref = out['summary']['ref']['median_drift']
    print(f'reference median drift {ref:+.2f} kcal/mol/ps; criterion: median >= {ref / 3:+.2f}')
    fmt = lambda x: 'n/a' if x is None else f'{x:+.2f}'
    for k, s in out['summary'].items():
        if not s['n']:
            continue
        print(f"{k:5s} n {s['n']} median {fmt(s['median_drift'])} (w/o Cl-O n {s['n_noClO']}: {fmt(s['median_drift_noClO'])}) "
              f"broken median {s['median_broken']} sum {s['sum_broken']}")
    print('wrote', a.out)


if __name__ == '__main__':
    main()
