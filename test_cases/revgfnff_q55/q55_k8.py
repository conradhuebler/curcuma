#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 K8: thin EEQ (ppcg, forced by eeq_ppcg_min_atoms 1) against the dense solve (cholesky) on the 4 clusters with
-gfnff.frag_charge_counterion true, arms gfnff and revgfnff.   usage: python3 q55_k8.py --bin BIN   -> runs/k8.json"""
import argparse, json
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

ap = argparse.ArgumentParser(); ap.add_argument('--bin', required=True); a = ap.parse_args()
man = json.load(open(f'{L.RUNS}/structures.json'))
KEYS = ['hoC_cluster_L8', 'hoC_cluster_L12', 'B_ab5_md303_sp_last_cluster', 'B_ab5_md338_sp_last_cluster']
SOLVE = {'dense': ['-gfnff.solve_method', 'cholesky'], 'thin': ['-gfnff.solve_method', 'ppcg', '-gfnff.eeq_ppcg_min_atoms', '1']}
jobs = [(k, m, s) for k in KEYS for m in ('gfnff', 'revgfnff') for s in SOLVE]
with ThreadPoolExecutor(6) as ex:
    res = list(ex.map(lambda j: L.sp(a.bin, man[j[0]]['file'], man[j[0]]['Q'], ['-method', j[1], '-gfnff.frag_charge_counterion', 'true'] + SOLVE[j[2]],
                                     keep_log=f'{L.RUNS}/k8_log_{j[0]}_{j[1]}_{j[2]}.txt'), jobs))
R = {j: r for j, r in zip(jobs, res)}; out = {}
for k in KEYS:
    for m in ('gfnff', 'revgfnff'):
        d, t = R[(k, m, 'dense')], R[(k, m, 'thin')]
        log = open(f'{L.RUNS}/k8_log_{k}_{m}_thin.txt').read()
        path = sorted({l.split('):')[1].strip()[:40] for l in log.splitlines() if 'EEQ solver (final charges)' in l})
        o = dict(dE=t['E'] - d['E'], dq=float(np.abs(np.array(t['q']) - np.array(d['q'])).max()), dg=float(np.abs(np.array(t['g']) - np.array(d['g'])).max()), thin_path=path)
        out[f'{k}|{m}'] = o
        print(f"{k:30s} {m:9s} dE {o['dE']:+.2e} Eh  max dq {o['dq']:.1e}  max dg {o['dg']:.1e} Eh/A  solver lines (thin run): {path}")
json.dump(dict(binary=a.bin, md5=L.md5(a.bin), res=out), open(f'{L.RUNS}/k8.json', 'w'), indent=1)
