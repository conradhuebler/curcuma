#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 charge table: -sp per structure of runs/structures.json and arm; reports the energy, the charge of every monatomic
ion (Cl, Na), the mean charge of the protonated side chains and the largest fragment charge sums.
usage: python3 q55_charges.py --bin BIN --tag TAG [--arms a,b] [--keys k1,k2] [--jobs 4]   -> runs/charges_<TAG>.json"""
import argparse, json, os
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

ARMS = {
    'gfnff': ['-method', 'gfnff'],
    'gfnff_ref': ['-method', 'gfnff', '-gfnff.frag_charge_model', 'reference'],
    'rev': ['-method', 'revgfnff'],
    'gfnff_ci': ['-method', 'gfnff', '-gfnff.frag_charge_counterion', 'true'],
    'rev_ci': ['-method', 'revgfnff', '-gfnff.frag_charge_counterion', 'true'],
    'gfn2': ['-method', 'gfn2'],
}
ap = argparse.ArgumentParser()
ap.add_argument('--bin', default=L.REF); ap.add_argument('--tag', required=True); ap.add_argument('--arms', default='gfnff,gfnff_ref,rev')
ap.add_argument('--keys', default=''); ap.add_argument('--jobs', type=int, default=4); ap.add_argument('--log', action='store_true')
a = ap.parse_args()
man = json.load(open(f'{L.RUNS}/structures.json'))
keys = a.keys.split(',') if a.keys else list(man)
jobs = [(k, arm) for k in keys for arm in a.arms.split(',')]


def one(j):
    k, arm = j
    log = f'{L.RUNS}/log_{a.tag}_{k}_{arm}.txt' if a.log else None
    return L.sp(os.path.abspath(a.bin), man[k]['file'], man[k]['Q'], ARMS[arm], keep_log=log)


with ThreadPoolExecutor(a.jobs) as ex: res = list(ex.map(one, jobs))
out = {}
for (k, arm), r in zip(jobs, res):
    at, X = L.rxyz(man[k]['file'])
    o = dict(E=r.get('E'), rc=r.get('rc'))
    if r.get('q'):
        q = np.array(r['q'])
        o['ions'] = {f'{at[i]}{i + 1}': round(float(q[i]), 4) for f in L.fragments(at, X) if len(f) == 1 for i in f}
        sc = L.side_chains(at, X)
        o['side_prot'] = [round(float(q[s].sum()), 4) for s, p in sc if p]
        o['side_neut'] = [round(float(q[s].sum()), 4) for s, p in sc if not p]
        fr = sorted(((float(q[f].sum()), L.formula(at, f)) for f in L.fragments(at, X)), key=lambda t: -abs(t[0]))
        o['frag_top'] = [(round(s, 3), f) for s, f in fr[:4]]
        o['qsum'] = round(float(q.sum()), 6)
    out[f'{k}|{arm}'] = o
    sp_ = o.get('side_prot') or []
    print(f"{k:30s} {arm:10s} E {o['E']!s:>18} ions {o.get('ions')} side_prot n {len(sp_)} mean {np.mean(sp_) if sp_ else float('nan'):.3f} "
          f"min {min(sp_) if sp_ else float('nan'):.3f} top {o.get('frag_top')}")
json.dump(dict(binary=a.bin, md5=L.md5(a.bin), res=out), open(f'{L.RUNS}/charges_{a.tag}.json', 'w'), indent=1)
