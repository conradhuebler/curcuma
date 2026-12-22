#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 descriptive arm D (PREREG section 5; no build, no criterion): explicit -gfnff.charge_groups files for the 4 clusters:
every free Cl a group of -1, one +1 group per onium N (N with 4 partners) holding every atom within R bonds of it, the rest
of the chain one group of 0, every water its own neutral group ("rest": "per_fragment"). Bonds = adjacency of q55_lib.
usage: python3 q55_armD.py --bin BIN [--radius 3]       -> runs/armD_r<R>.json"""
import argparse, json, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

ap = argparse.ArgumentParser(); ap.add_argument('--bin', default=L.REF); ap.add_argument('--radius', type=int, default=3); a = ap.parse_args()
man = json.load(open(f'{L.RUNS}/structures.json'))
KEYS = ['hoC_cluster_L8', 'hoC_cluster_L12', 'B_ab5_md303_sp_last_cluster', 'B_ab5_md338_sp_last_cluster']
D = f'{L.RUNS}/armD'; os.makedirs(D, exist_ok=True)
gf = {}
for k in KEYS:
    at, X = L.rxyz(man[k]['file']); adj = L.adjacency(at, X); fr = L.fragments(at, X)
    chain = max(fr, key=len); groups = []; used = set()
    for n in [i for i in chain if at[i] == 'N' and len(adj[i]) == 4]:
        dist = {n: 0}; q = [n]
        while q:
            x = q.pop(0)
            if dist[x] >= a.radius: continue
            for y in adj[x]:
                if y not in dist: dist[y] = dist[x] + 1; q.append(y)
        assert not (set(dist) & used), 'overlapping onium groups'
        used |= set(dist); groups.append(dict(atoms=sorted(dist), charge=1.0))
    non = len(groups)
    groups.append(dict(atoms=sorted(set(chain) - used), charge=0.0))
    cl = [f[0] for f in fr if len(f) == 1 and at[f[0]] == 'Cl']
    groups += [dict(atoms=[i], charge=-1.0) for i in cl]
    assert abs(non - len(cl) - man[k]['Q']) < 1e-9, (k, non, len(cl), man[k]['Q'])
    gf[k] = f'{D}/{k}.r{a.radius}.groups.json'
    json.dump(dict(rest='per_fragment', groups=groups), open(gf[k], 'w'))
jobs = [(k, m) for k in KEYS for m in ('gfnff', 'revgfnff')]
with ThreadPoolExecutor(6) as ex:
    res = list(ex.map(lambda j: L.sp(os.path.abspath(a.bin), man[j[0]]['file'], man[j[0]]['Q'], ['-method', j[1], '-gfnff.charge_groups', gf[j[0]]],
                                     keep_log=f'{D}/{j[0]}_{j[1]}.log'), jobs))
out = {}
for (k, m), r in zip(jobs, res):
    at, X = L.rxyz(man[k]['file'])
    if not r.get('q'): print(k, m, 'FAILED', r.get('err')); continue
    q = np.array(r['q']); sp_ = [float(q[s].sum()) for s, p in L.side_chains(at, X) if p]
    cl = [float(q[i]) for i in L.free_cl(at, X)]
    applied = 'GFNFF charge_groups:' in open(f'{D}/{k}_{m}.log').read()
    out[f'{k}|{m}'] = dict(E=r['E'], cl=cl, side_prot=sp_, groups_applied=applied)
    print(f'{k:30s} {m:9s} groups applied {applied}  Cl {np.round(cl, 3)}  side chains n {len(sp_)} mean {np.mean(sp_):+.3f} min {min(sp_):+.3f}')
json.dump(dict(binary=a.bin, md5=L.md5(a.bin), radius=a.radius, res=out), open(f'{L.RUNS}/armD_r{a.radius}.json', 'w'), indent=1)
