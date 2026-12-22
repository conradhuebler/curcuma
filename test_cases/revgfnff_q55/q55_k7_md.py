#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 K7: react NVE of H3O+ + Cl- + 30 H2O (Q = 0, 95 atoms). Start = test_cases/revgfnff_q7/structs/h3o_w30.xyz of the
revgfnff main checkout plus one Cl placed 2.3 A outside the hydrogen farthest from the centroid (not optimised). Flags =
BASE of q7_md.py (revgfnff b2, topology_mode react, react_frag_charge_ensemble, react_frag_proton_assign, spheric wall),
300 K start velocities, no thermostat, 250 fs at dt 0.125 fs, csv row every 0.25 fs, seeds 42-45; arms off / on
(-gfnff.frag_charge_counterion true). Metrics: drift = slope of a linear fit of Etot (kcal/mol/ps), largest step of Etot
between two csv rows, Etot(end) - Etot(start), react events.
usage: python3 q55_k7_md.py --bin BIN --root /path/to/revgfnff/curcuma [--jobs 8]      -> runs/k7.json"""
import argparse, glob, json, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

ap = argparse.ArgumentParser(); ap.add_argument('--bin', required=True); ap.add_argument('--root', required=True); ap.add_argument('--jobs', type=int, default=8)
ap.add_argument('--build-only', action='store_true')
a = ap.parse_args()
sys.path.insert(0, f'{a.root}/test_cases/revgfnff_q7')
from q7_md import BASE, wall_radius  # noqa: E402
D = f'{L.RUNS}/k7'; os.makedirs(D, exist_ok=True)
start = f'{D}/start.xyz'
if not os.path.exists(start):
    at, X = L.rxyz(f'{a.root}/test_cases/revgfnff_q7/structs/h3o_w30.xyz')
    c = X.mean(axis=0); h = max((i for i in range(len(at)) if at[i] == 'H'), key=lambda i: np.linalg.norm(X[i] - c))
    v = (X[h] - c) / np.linalg.norm(X[h] - c)
    L.wxyz(start, at + ['Cl'], np.vstack([X, X[h] + 2.3 * v]), 'h3o_w30 + Cl (Q55 K7 start, charge 0)')
at, X = L.rxyz(start)
dmin = min(np.linalg.norm(X[-1] - X[i]) for i in range(len(at) - 1))
print(f'start: {len(at)} atoms, nearest atom to Cl {dmin:.2f} A, md5 {L.md5(start)[:8]}')
if a.build_only: sys.exit(0)
atoms = [(s, *x) for s, x in zip(at, X)]
ARMS = {'off': [], 'on': ['-gfnff.frag_charge_counterion', 'true']}
SEEDS = [42, 43, 44, 45]
ANSI = re.compile(r'\x1b\[[0-9;]*m')


def job(t):
    arm, seed = t
    wd = f'{D}/{arm}_s{seed}'; os.makedirs(wd, exist_ok=True)
    if not os.path.exists(f'{wd}/result.json'):
        L.wxyz(f'{wd}/input.xyz', at, X, 'k7')
        argv = ['-md', 'input.xyz', *BASE, *ARMS[arm], '-gfnff.topology_mode', 'react', '-temperature', '300', '-maxtime', '250',
                '-md.time_step', '0.125', '-md.thermostat', 'none', '-md.dump_frequency', '8', '-md.print_frequency', '0.25',
                '-md.wall_radius', str(wall_radius(atoms)), '-charge', '0', '-seed', str(seed), '-md.no_restart']
        open(f'{wd}/cmd.txt', 'w').write(' '.join(argv) + '\n'); t0 = time.time()
        with open(f'{wd}/md.log', 'w') as lf:
            rc = subprocess.run([os.path.abspath(a.bin), *argv], cwd=wd, stdout=lf, stderr=subprocess.STDOUT).returncode
        json.dump({'rc': rc, 'wall_s': round(time.time() - t0, 1)}, open(f'{wd}/result.json', 'w'))
    r = json.load(open(f'{wd}/result.json'))
    f = glob.glob(f'{wd}/**/*.md.csv', recursive=True)
    if not f: return t, dict(rc=r['rc'], wall_s=r['wall_s'], t_end=None)
    rows = [x for x in (l.split(';') for l in open(f[0], encoding='utf-8-sig').read().splitlines()[1:]) if len(x) >= 16]
    tt = np.array([float(x[1]) for x in rows]) * 1000.0; e = np.array([float(x[6]) for x in rows]) * L.EH2KCAL
    log = ANSI.sub('', open(f'{wd}/md.log', errors='replace').read())
    return t, dict(rc=r['rc'], wall_s=r['wall_s'], t_end=float(tt[-1]), drift=float(np.polyfit(tt / 1000.0, e, 1)[0]),
                   max_step=float(np.abs(np.diff(e)).max()), dEtot=float(e[-1] - e[0]), rms=float(np.std(e - np.polyval(np.polyfit(tt, e, 1), tt))),
                   n_formed=len(re.findall(r'REACT bond formed', log)), n_broken=len(re.findall(r'REACT bond broken', log)),
                   n_plan=len(re.findall(r'FRAGENS plan change', log)), n_HCl=len(re.findall(r'REACT bond formed: (Cl\d+-H\d+|H\d+-Cl\d+)', log)))


with ThreadPoolExecutor(a.jobs) as ex: res = dict(ex.map(job, [(arm, s) for arm in ARMS for s in SEEDS]))
out = {'runs': {f'{k[0]}_s{k[1]}': v for k, v in res.items()}}
for arm in ARMS:
    r = [res[(arm, s)] for s in SEEDS if res[(arm, s)].get('t_end')]
    out[arm] = dict(n=len(r), median_abs_drift=float(np.median([abs(x['drift']) for x in r])) if r else None,
                    max_step=max(x['max_step'] for x in r) if r else None)
    for s in SEEDS: print(arm, s, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in res[(arm, s)].items()})
    print(arm, out[arm])
json.dump(dict(binary=a.bin, md5=L.md5(a.bin), **out), open(f'{L.RUNS}/k7.json', 'w'), indent=1)
