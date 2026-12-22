#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 K3, the two sets the scorecard does not hold: S30L-CI (30 association energies E(AB) - E(A) - E(B) against
test_cases/s30lci_test_set/reference_s30lci; Turbomole coord files, all neutral) and GMTKN55 WATER27 (reactions and
reference of scripts/gmtkn55_reactions.py). Arms: gfnff and revgfnff, each without and with -gfnff.frag_charge_counterion.
usage: python3 q55_k3_extra.py --bin BIN --root /path/to/revgfnff/curcuma [--jobs 8]     -> runs/k3_extra.json"""
import argparse, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

ap = argparse.ArgumentParser(); ap.add_argument('--bin', required=True); ap.add_argument('--root', required=True); ap.add_argument('--jobs', type=int, default=8)
a = ap.parse_args()
sys.path.insert(0, os.path.join(a.root, 'scripts'))
import gmtkn55_reactions as GR  # noqa: E402
SW = ['-gfnff.frag_charge_counterion', 'true']
ARMS = {'gfnff': ['-method', 'gfnff'], 'gfnff_ci': ['-method', 'gfnff'] + SW, 'rev': ['-method', 'revgfnff'], 'rev_ci': ['-method', 'revgfnff'] + SW}
D = f'{L.RUNS}/k3_extra'; os.makedirs(D, exist_ok=True)
BOHR = 0.529177210903


def coord2xyz(src, dst):
    at, X = [], []; inc = False
    for l in open(src):
        s = l.strip()
        if s.startswith('$'): inc = s.startswith('$coord'); continue
        p = s.split()
        if inc and len(p) >= 4: at.append(p[3].capitalize()); X.append([float(x) * BOHR for x in p[:3]])
    L.wxyz(dst, at, np.array(X)); return at


S30 = f'{a.root}/test_cases/s30lci_test_set'
ref30 = [float(x) for x in open(f'{S30}/reference_s30lci').read().split()]
structs = {}; ions = {}
for i in range(1, 31):
    for part in ('A', 'B', 'AB'):
        f = f'{D}/s30lci_{i}_{part}.xyz'; at = coord2xyz(f'{S30}/{i}/{part}/coord', f)
        structs[f'S30LCI/{i}/{part}'] = (f, 0, 0)
        ions[f'S30LCI/{i}/{part}'] = sorted(set(at) & {'F', 'Cl', 'Br', 'I', 'Li', 'Na', 'K', 'Rb', 'Cs'})
rx27 = GR.load_reactions(['WATER27'])[0]
for r in rx27:
    for s in r.species:
        q, u = GR.structure_meta('WATER27', s)
        structs[f'WATER27/{s}'] = (str(GR.TESTSET / 'WATER27' / s / 'struc.xyz'), q, u)
jobs = [(k, arm) for k in structs for arm in ARMS]
with ThreadPoolExecutor(a.jobs) as ex:
    res = list(ex.map(lambda j: L.sp(os.path.abspath(a.bin), structs[j[0]][0], structs[j[0]][1], ARMS[j[1]], u=structs[j[0]][2]), jobs))
E = {arm: {} for arm in ARMS}; md5 = {arm: {} for arm in ARMS}
for (k, arm), r in zip(jobs, res): E[arm][k] = r.get('E'); md5[arm][k] = r.get('md5')
out = dict(binary=a.bin, md5=L.md5(a.bin), sets={})
for arm in ARMS:
    e30 = []
    for i in range(1, 31):
        v = [E[arm][f'S30LCI/{i}/{p}'] for p in ('AB', 'A', 'B')]
        e30.append(None if None in v else (v[0] - v[1] - v[2]) * L.EH2KCAL - ref30[i - 1])
    e27 = []
    for r in rx27:
        v = GR.evaluate(r, {k: E[arm][k] for k in E[arm] if k.startswith('WATER27/')})
        e27.append(None if v is None else v - r.ref)
    for name, e in (('S30L-CI', e30), ('S30L-CI 23-30 (counter-ion systems)', e30[22:]), ('WATER27', e27)):
        ok = [x for x in e if x is not None]
        out['sets'].setdefault(name, {})[arm] = dict(n=len(ok), missing=len(e) - len(ok), MAD=float(np.mean(np.abs(ok))), MD=float(np.mean(ok)), err=e)
for base, on in (('gfnff', 'gfnff_ci'), ('rev', 'rev_ci')):
    mv = [k for k in structs if md5[base][k] != md5[on][k]]
    out[f'moved_{on}'] = [(k, (E[on][k] - E[base][k]) * L.EH2KCAL if None not in (E[on][k], E[base][k]) else None) for k in mv]
    print(on, 'moved structures', len(mv), 'of', len(structs), [(k, round(d, 3) if d is not None else None) for k, d in out[f'moved_{on}']][:40])
out['s30lci_ion_elements'] = {k: v for k, v in ions.items() if v}
for name, d in out['sets'].items():
    print(f'{name:38s}', '  '.join(f"{arm} MAD {v['MAD']:.3f} (n {v['n']})" for arm, v in d.items()))
json.dump(out, open(f'{L.RUNS}/k3_extra.json', 'w'), indent=1)
