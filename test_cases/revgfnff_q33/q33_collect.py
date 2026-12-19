#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q33; AI-generated). Collect b2 single points (verbosity 3 + dump) for all Q33 data.
# Output: data_<set>.json (small: energies, topology records stay in runs_cache/). 4 workers max.
import json, sys, os, math, glob
from concurrent.futures import ThreadPoolExecutor
from q33_lib import *
sys.path.insert(0, ROOT + '/scripts'); import gmtkn55_reactions as G
W = 4
K5 = ROOT + '/test_cases/revgfnff_caffeine_react/5k'


def xyz(lines): return f'{len(lines)}\n\n' + '\n'.join(lines) + '\n'


def frag_jobs():
    F = K5 + '/frag'
    def rd(p):
        l = open(p).read().splitlines(); n = int(l[0]); return [' '.join(x.split()[:4]) for x in l[2:2 + n]]
    ch4 = rd(F + '/rev_mg3_CH4/f.xyz')
    geo = {'CH4': ch4, 'CH3tet': ch4[:4], 'H': ['H 0 0 0'], 'CH3': rd(F + '/rev_mg3_CH3/f.xyz'), 'C2H6': rd(F + '/rev_mg3_C2H6/f.xyz'),
           'CH2s': rd(F + '/rev_mg3_CH2s/f.xyz'), 'H2': rd(F + '/rev_mg3_H2/f.xyz')}
    return {f'M2/{k}': (xyz(g), 0) for k, g in geo.items()}


M2_RX = [('CH4->CH3+H', {'CH3': 1, 'H': 1, 'CH4': -1}, 108.3), ('CH4->CH3tet+H', {'CH3tet': 1, 'H': 1, 'CH4': -1}, 115.8),
         ('C2H6->2CH3', {'CH3': 2, 'C2H6': -1}, 89.0), ('H2->2H', {'H': 2, 'H2': -1}, 109.7), ('CH4->CH2s+H2', {'CH2s': 1, 'H2': 1, 'CH4': -1}, 136.8)]
M5_SY = ['h2_H-H', 'ch4_C-H', 'c2h6_C-C', 'h2o_O-H', 'nh3_N-H', 'hf_H-F', 'hcl_H-Cl', 'ch3oh_HO-H', 'hcn_HC-H', 'ch3nh2_C-N', 'ch3oh_C-O',
         'ch3f_C-F', 'ch3cl_C-Cl', 'h2o2_O-O', 'n2h4_N-N', 'f2_F-F', 'cl2_Cl-Cl']


def m5_jobs():
    REF = ROOT + '/test_cases/revgfnff/ref/A'; jobs = {}; rx = []
    rc = {'H': 0.35, 'C': 0.77, 'N': 0.72, 'O': 0.70, 'F': 0.68, 'Cl': 1.02}
    for s in M5_SY:
        name = s + '_uks'
        try:
            fr = read_xyz_frames(f'{REF}/{name}/points.xyz'); en = json.load(open(f'{REF}/{name}/energies.json'))['points']
            e = [p['energy_eh'] for p in en]
            if None in e or len(e) != len(fr): raise ValueError('missing point')
        except Exception as ex:
            print('M5 skip', s, ex); continue
        i0 = e.index(min(e)); refD = (e[0] - e[i0]) * K
        at = [l.split() for l in fr[0].splitlines()[2:] if l.strip()]
        xyzs = [(a[0], float(a[1]), float(a[2]), float(a[3])) for a in at]; n = len(xyzs); comp = list(range(n))
        def find(i):
            while comp[i] != i: i = comp[i]
            return i
        for i in range(n):
            for j in range(i):
                if math.dist(xyzs[i][1:], xyzs[j][1:]) < 1.3 * (rc[xyzs[i][0]] + rc[xyzs[j][0]]): comp[find(i)] = find(j)
        groups = {}
        for i in range(n): groups.setdefault(find(i), []).append(i)
        if len(groups) != 2: print('M5 skip', s, 'groups', len(groups)); continue
        lines = fr[0].splitlines()[2:]
        jobs[f'M5/{s}/mol'] = (fr[i0], 0)
        coeff = {f'M5/{s}/mol': -1}
        for k, g in enumerate(groups.values()):
            jobs[f'M5/{s}/f{k}'] = (xyz([lines[i] for i in g]), 0); coeff[f'M5/{s}/f{k}'] = 1
        rx.append((f'M5 {s}', coeff, refD))
    return jobs, rx


PATHS = {'ch4': 0, 'cpH': 0, 'A1': 0, 'A2': 0, 'A3b': 0, 'B': 1, 'B2': 1, 'C': 0}


def path_jobs():
    jobs = {}; rx = []
    for s, c in PATHS.items():
        fr = read_xyz_frames(f'{K5}/runs/{s}/rev_react/f.xyz'); orca = json.load(open(f'{K5}/{s}.json'))['orca']
        assert len(fr) == len(orca), s
        jobs[f'P/{s}/first'] = (fr[0], c); jobs[f'P/{s}/last'] = (fr[-1], c)
        rx.append((f'P {s}', {f'P/{s}/last': 1, f'P/{s}/first': -1}, (orca[-1] - orca[0]) * K))
    return jobs, rx


def gmtkn_jobs(subs):
    rxs, _ = G.load_reactions(subs, strict=False); jobs = {}; rx = []
    for r in rxs:
        coeff = {}
        for s, c in zip(r.species, r.coeffs):
            k = f'{r.subset}/{s}'; d = G.TESTSET / G.structure_dir(r.subset) / s
            fr = read_xyz_frames(str(d / 'struc.xyz'))[0]; chg, uhf = G.structure_meta(r.subset, s)
            jobs[k] = (fr, chg, uhf); coeff[k] = coeff.get(k, 0) + c
        rx.append((f'{r.subset} {r.label}', coeff, r.ref, r.subset))
    return jobs, rx


def run_all(jobs, extra=()):
    def one(kv):
        k, v = kv; chg = v[1]; spin = v[2] if len(v) > 2 else 0
        return k, run_struct(v[0], chg, spin, extra=extra, key=k)
    with ThreadPoolExecutor(max_workers=W) as ex:
        return dict(ex.map(one, jobs.items()))


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'train':
        j1 = frag_jobs(); j5, rx5 = m5_jobs(); jp, rxp = path_jobs()
        jobs = {**{k: (v[0], v[1]) for k, v in j1.items()}, **j5, **jp}
        rx = [(f'M2 {n}', {f'M2/{k}': c for k, c in co.items()}, ref) for n, co, ref in M2_RX] + rx5 + rxp
        recs = run_all(jobs)
        json.dump({'jobs': {k: [v[1]] for k, v in jobs.items()}, 'charge': {k: v[1] for k, v in jobs.items()}, 'rx': rx,
                   'xyz': {k: v[0] for k, v in jobs.items()}}, open(HERE + '/data_train.json', 'w'))
        print('train', len(jobs), 'structures,', sum(1 for r in recs.values() if r['E'] is None), 'failed')
    elif what == 'gmtkn':
        subs = sys.argv[2].split(','); jobs, rx = gmtkn_jobs(subs); recs = run_all(jobs)
        json.dump({'charge': {k: v[1] for k, v in jobs.items()}, 'spin': {k: v[2] for k, v in jobs.items()}, 'rx': rx,
                   'xyz': {k: v[0] for k, v in jobs.items()}}, open(HERE + f'/data_{sys.argv[3]}.json', 'w'))
        print(sys.argv[3], len(jobs), 'structures,', sum(1 for r in recs.values() if r['E'] is None), 'failed')
