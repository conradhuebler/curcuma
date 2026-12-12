#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q15 part 1; AI-generated, machine-run only, not reviewed).
"""Q15 part 1 model side: every arm on the rigid-stretch frames of q15_orca.py (frames/<species>.xyz, 15 frames f = 0.90..1.60).
Static arms: one fresh -sp per frame (-batch). React arms (Q7 base + B0 [+ V1a/V1k] [+ S]): topology carried forward from f = 0.90
(-batch_reuse_topology true, react_check_every 1) = counted mode 'fwd'; mode 'fresh' reported.
usage: python3 q15_models.py BIN [--arms a,b] [--jobs 8]    -> q15_models.json, runs_models/"""
import argparse, json, os, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REACT = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true',
         '-gfnff.react_frag_proton_assign', 'true', '-gfnff.disp_c6_fused', 'false', '-gfnff.cache_topology', 'false']
B0 = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
      '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
V1A = ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']
V1K = V1A + ['-gfnff.rev_anion_hyb_bond_keep', 'true']
SW = ['-gfnff.react_frag_heavy_split_blend', 'true']
STATIC = {'gfn2': ['-method', 'gfn2'], 'gfnff': ['-method', 'gfnff'], 'b2': ['-method', 'revgfnff'],
          'b2_V1a': ['-method', 'revgfnff', *V1A], 'b2_V1k': ['-method', 'revgfnff', *V1K]}
REACTARMS = {'B0': B0, 'B0_V1a': B0 + V1A, 'B0_V1a_S': B0 + V1A + SW, 'B0_V1k': B0 + V1K, 'B0_V1k_S': B0 + V1K + SW}


def run(binary, arm, mode, sp, charge):
    d = tempfile.mkdtemp(prefix=f'{sp}_{arm}_{mode}_', dir=f'{HERE}/runs_models')
    os.symlink(f'{HERE}/frames/{sp}.xyz', f'{d}/p.xyz')
    flags = STATIC[arm] if arm in STATIC else REACT + REACTARMS[arm]
    cmd = [binary, '-sp', 'p.xyz', *flags, '-charge', str(charge), '-batch', 'true', '-batch_out', 'p.jsonl', '-no_bmt',
           '-threads', '1', '-verbosity', '0']
    if mode == 'fwd': cmd += ['-batch_reuse_topology', 'true', '-gfnff.react_check_every', '1']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=3600)
    open(f'{d}/run.log', 'w').write(' '.join(cmd) + '\n' + p.stdout + p.stderr)
    E = [None] * 15
    if os.path.exists(f'{d}/p.jsonl'):
        for line in open(f'{d}/p.jsonl'):
            r = json.loads(line)
            if r.get('frame') is not None and r['frame'] < 15: E[r['frame']] = r.get('energy_eh')
    return {'rc': p.returncode, 'E': E, 'dir': os.path.relpath(d, HERE)}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arms', default=','.join(list(STATIC) + list(REACTARMS)))
    ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--out', default='q15_models.json'); a = ap.parse_args()
    b = os.path.abspath(a.curcuma); os.makedirs(f'{HERE}/runs_models', exist_ok=True)
    meta = json.load(open(f'{HERE}/frames/meta.json'))['species']
    tasks = [(arm, m, sp) for sp in meta for arm in a.arms.split(',') for m in (['fresh'] if arm in STATIC else ['fwd', 'fresh'])]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda t: run(b, t[0], t[1], t[2], meta[t[2]]['charge']), tasks))
    old = json.load(open(f'{HERE}/{a.out}')) if os.path.exists(f'{HERE}/{a.out}') else {}
    old['binary'] = b
    for (arm, m, sp), r in zip(tasks, res):
        old.setdefault(sp, {})[f'{arm}|{m}'] = r
        if r['rc'] != 0 or any(e is None for e in r['E']): print('FAILED', sp, arm, m, r['rc'], r['dir'])
    json.dump(old, open(f'{HERE}/{a.out}', 'w'), indent=1)
    print(f'{len(tasks)} runs, {sum(1 for r in res if r["rc"] == 0 and None not in r["E"])} complete')


if __name__ == '__main__':
    main()
