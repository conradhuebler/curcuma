#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q16; AI-generated, machine-run only, not reviewed).
"""Q16 curves: the Q15 rigid-stretch frames (../revgfnff_q15/frames) with the Q16 arms; protocol of q15_models.py unchanged
(static arms one fresh -sp per frame in -batch mode; react arms topology carried from f = 0.90, -batch_reuse_topology true,
react_check_every 1 = mode 'fwd'). Arm names: X = rev_well_tail_match true; V1a = rev_anion_hyb_protonated + elements N,P;
Y<fN>_<fP> = rev_anion_bond_factor N:fN,P:fP; S = react_frag_heavy_split_blend.
usage: python3 q16_curves.py BIN --arms a,b [--jobs 8] [--out q16_curves.json]   (runs in runs_curves/, not for commit)"""
import argparse, json, os, re, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FR = os.path.join(HERE, '..', 'revgfnff_q15', 'frames')
REACT = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true',
         '-gfnff.react_frag_proton_assign', 'true', '-gfnff.disp_c6_fused', 'false', '-gfnff.cache_topology', 'false']
B0 = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
      '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
V1A = ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']
X = ['-gfnff.rev_well_tail_match', 'true']
S = ['-gfnff.react_frag_heavy_split_blend', 'true']


def flags(arm):
    """arm = 'b2' or 'B0' followed by '+'-separated parts: X, V1a, S, Y1.15_1.00"""
    parts = arm.split('+'); base = parts[0]
    f = ['-method', 'revgfnff'] if base == 'b2' else (['-method', 'gfnff'] if base == 'gfnff' else REACT + B0)
    for p in parts[1:]:
        if p == 'X': f += X
        elif p == 'V1a': f += V1A
        elif p == 'S': f += S
        elif p.startswith('Y'):
            fn, fp = p[1:].split('_'); f += ['-gfnff.rev_anion_bond_factor', f'N:{fn},P:{fp}']
        else: raise ValueError(p)
    return f, base == 'B0'


def run(binary, arm, sp, charge):
    fl, react = flags(arm)
    d = tempfile.mkdtemp(prefix=f'{sp}_{re.sub("[^A-Za-z0-9_.]", "_", arm)}_', dir=f'{HERE}/runs_curves')
    os.symlink(f'{FR}/{sp}.xyz', f'{d}/p.xyz')
    cmd = [binary, '-sp', 'p.xyz', *fl, '-charge', str(charge), '-batch', 'true', '-batch_out', 'p.jsonl', '-no_bmt', '-threads', '1', '-verbosity', '0']
    if react: cmd += ['-batch_reuse_topology', 'true', '-gfnff.react_check_every', '1']
    else: cmd += ['-gfnff.cache_topology', 'false']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=3600)
    open(f'{d}/run.log', 'w').write(' '.join(cmd) + '\n' + p.stdout + p.stderr)
    E = [None] * 15
    if os.path.exists(f'{d}/p.jsonl'):
        for line in open(f'{d}/p.jsonl'):
            r = json.loads(line)
            if r.get('frame') is not None and r['frame'] < 15: E[r['frame']] = r.get('energy_eh')
    return {'rc': p.returncode, 'E': E, 'dir': os.path.relpath(d, HERE)}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arms', required=True)
    ap.add_argument('--species', default=''); ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--out', default='q16_curves.json'); a = ap.parse_args()
    b = os.path.abspath(a.curcuma); os.makedirs(f'{HERE}/runs_curves', exist_ok=True)
    meta = json.load(open(f'{FR}/meta.json'))['species']
    sps = a.species.split(',') if a.species else list(meta)
    tasks = [(arm, sp) for sp in sps for arm in a.arms.split(',')]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda t: run(b, t[0], t[1], meta[t[1]]['charge']), tasks))
    old = json.load(open(f'{HERE}/{a.out}')) if os.path.exists(f'{HERE}/{a.out}') else {}
    old.setdefault('binary', {})[b] = True
    for (arm, sp), r in zip(tasks, res):
        old.setdefault(sp, {})[arm] = r
        if r['rc'] != 0 or any(e is None for e in r['E']): print('FAILED', sp, arm, r['rc'], r['dir'])
    json.dump(old, open(f'{HERE}/{a.out}', 'w'), indent=0)
    print(f'{len(tasks)} runs')


if __name__ == '__main__':
    main()
