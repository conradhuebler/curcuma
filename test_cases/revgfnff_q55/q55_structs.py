#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55: copies the measurement structures into runs/structures (not for commit) and writes runs/structures.json
(key -> file, charge, md5, source). Sources are read only: the Q2 clusters and ion pairs of the new-force-field worktree,
the two B clusters of its task Q (geometry stored in sp_jobs.json), and small constructed ion systems (analysis only)."""
import json, os, shutil
import numpy as np
import q55_lib as L

NF = '/home/conrad/src/curcuma_branches/newff/curcuma/test_cases/new_ff'
ST = f'{L.RUNS}/structures'; os.makedirs(ST, exist_ok=True)
man = {}


def put(key, at, X, Q, src):
    f = f'{ST}/{key}.xyz'; L.wxyz(f, at, X, f'{key} charge {Q}')
    man[key] = dict(file=f, Q=Q, n=len(at), md5=L.md5(f), source=src)


q2 = {o['key']: o for o in json.load(open(f'{NF}/ff_design_stage1b_q2/structures/manifest.json'))['structures']}
for k in ('hoC_cluster_L8', 'hoC_cluster_L12', 'aux_clu_L8_chain', 'aux_clu_L12_chain', 'ideal_NH4p_Clm', 'ideal_MeNH3p_Clm', 'ideal_Me3NHp_Clm',
          'ideal_Et3NHp_Clm', 'pair_Me2EtNHp_Clm', 'pair_mono_prot_s1_Clm', 'pair_mono_prot_s2_Clm'):
    f = f'{NF}/ff_design_stage1b_q2/structures/{k}.xyz'
    assert L.md5(f) == q2[k]['md5'], k
    shutil.copy(f, f'{ST}/{k}.xyz'); man[k] = dict(file=f'{ST}/{k}.xyz', Q=q2[k]['Q'], n=q2[k]['n'], md5=q2[k]['md5'], source=f)
for o in json.load(open(f'{NF}/ff_design_stage1b_q/sp_jobs.json')):
    if o['key'].endswith('.cluster') and o['role'] == 'pdm_B':
        put('B_' + o['key'].split('/')[1].replace('.', '_'), o['at'], np.array(o['X']), o['Q'], f'{NF}/ff_design_stage1b_q/sp_jobs.json:' + o['key'])

# constructed small systems (analysis of the rule, not benchmark data); water: r(OH) 0.9572 A, 104.52 deg
def water(o, d1, d2=None):
    o = np.array(o, float); d1 = np.array(d1, float); d1 /= np.linalg.norm(d1)
    if d2 is None:
        t = np.cross(d1, [0.3, 0.5, 0.8]); t /= np.linalg.norm(t)
    else:
        t = np.array(d2, float) - np.dot(d2, d1) * d1; t /= np.linalg.norm(t)
    a = np.radians(104.52)
    return ['O', 'H', 'H'], np.array([o, o + 0.9572 * d1, o + 0.9572 * (np.cos(a) * d1 + np.sin(a) * t)])


for r in (2.36, 4.0, 8.0):
    put(f'NaCl_r{r:.2f}'.replace('.', 'p'), ['Na', 'Cl'], np.array([[0, 0, 0], [r, 0, 0.]]), 0, 'constructed')
a, X = water([2.19 + 0.9572, 0, 0], [-1, 0, 0])     # O-H...Cl-, H...Cl 2.19 A
put('Clm_H2O', ['Cl'] + a, np.vstack([[0, 0, 0], X]), -1, 'constructed')
rng = np.random.default_rng(5501)
dirs = []
while len(dirs) < 6:
    v = rng.normal(size=3); v /= np.linalg.norm(v)
    if all(np.dot(v, w) < 0.3 for w in dirs): dirs.append(v)
at = ['Cl']; XX = [np.zeros(3)]
for v in dirs:
    a, X = water(v * (2.25 + 0.9572), -v); at += a; XX += list(X)
put('Clm_H2O6', at, np.array(XX), -1, 'constructed (seed 5501)')
at = ['Na']; XX = [np.zeros(3)]
for v in dirs:
    a, X = water(v * 2.40, v + 0.6 * np.cross(v, [0.1, 0.7, 0.2])); XX += list(X); at += a
put('Nap_H2O6', at, np.array(XX), 1, 'constructed (seed 5501)')
json.dump(man, open(f'{L.RUNS}/structures.json', 'w'), indent=1)
for k, v in man.items(): print(k, v['n'], v['Q'], v['md5'][:8])
