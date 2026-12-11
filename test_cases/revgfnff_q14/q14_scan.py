#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q14; AI-generated, machine-run only, not reviewed).
"""Q14 step 1: rigid N-C stretch of CH3NH- in 25 waters (library methylamide-water25, atoms N1, C2 + H4-H6 moved along N->C),
r(N-C) = 1.40 .. 2.40 A in 0.01 A, curcuma -sp -batch with the topology carried frame to frame (fwd: stretching, bwd:
compressing; -batch_reuse_topology true, react_check_every 1) and fresh, react flags of F1.25/Q13 + arm flags.
Prints per arm/mode the largest neighbour step of E (kcal/mol) and where, E(r) - E(r0) at selected r, and writes q14_scan.json.
usage: python3 q14_scan.py BIN [--arms B0,V1a,B0S,V1aS] [--modes fresh,fwd,bwd] [--jobs 6] [--tag NAME]"""
import argparse, json, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
K = 627.5094740631
REACT = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true',
         '-gfnff.react_frag_proton_assign', 'true', '-gfnff.disp_c6_fused', 'false', '-gfnff.cache_topology', 'false']
B0 = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
      '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
V1A = ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']
SW = ['-gfnff.react_frag_heavy_split_blend', 'true']
ARMS = {'B0': B0, 'V1a': B0 + V1A, 'B0S': B0 + SW, 'V1aS': B0 + V1A + SW}
STRUCT = f'{REPO}/test_cases/structures/clusters/methylamide-water25.xyz'
MOVE = [1, 3, 4, 5]   # 0-based: C2, H4, H5, H6 (the methyl group)


def frames(rs):
    L = open(STRUCT).read().splitlines(); n = int(L[0].split()[0])
    sym = [l.split()[0] for l in L[2:2 + n]]; X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
    u = X[1] - X[0]; r0 = np.linalg.norm(u); u /= r0
    out = []
    for r in rs:
        Y = X.copy(); Y[MOVE] += (r - r0) * u; out.append(Y)
    return sym, out, r0


def run(binary, arm, mode, sym, fr, wd):
    d = tempfile.mkdtemp(prefix=f'{arm}_{mode}_', dir=wd)
    order = list(range(len(fr))) if mode != 'bwd' else list(range(len(fr) - 1, -1, -1))
    with open(f'{d}/p.xyz', 'w') as f:
        for k in order:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {a:.10f} {b:.10f} {c:.10f}\n' for s, (a, b, c) in zip(sym, fr[k])))
    cmd = [binary, '-sp', 'p.xyz', *REACT, *ARMS[arm], '-charge', '-1', '-batch', 'true', '-batch_out', 'p.jsonl', '-no_bmt',
           '-threads', '1', '-verbosity', '0']
    if mode != 'fresh': cmd += ['-batch_reuse_topology', 'true', '-gfnff.react_check_every', '1']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=7200)
    open(f'{d}/run.log', 'w').write(' '.join(cmd) + '\n' + p.stdout + p.stderr)
    E = [None] * len(fr)
    if os.path.exists(f'{d}/p.jsonl'):
        for line in open(f'{d}/p.jsonl'):
            r = json.loads(line)
            if r.get('frame') is not None and r['frame'] < len(order): E[order[r['frame']]] = r.get('energy_eh')
    return {'rc': p.returncode, 'E': E, 'dir': d}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arms', default='B0,V1a')
    ap.add_argument('--modes', default='fresh,fwd,bwd'); ap.add_argument('--jobs', type=int, default=6)
    ap.add_argument('--tag', default='scan'); a = ap.parse_args(); b = os.path.abspath(a.curcuma)
    wd = f'{HERE}/runs_{a.tag}'; os.makedirs(wd, exist_ok=True)
    rs = np.round(np.arange(1.40, 2.4001, 0.01), 4); sym, fr, r0 = frames(rs)
    tasks = [(arm, m) for arm in a.arms.split(',') for m in a.modes.split(',')]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = dict(zip(tasks, ex.map(lambda t: run(b, t[0], t[1], sym, fr, wd), tasks)))
    print(f'binary {b}; r0(N-C) = {r0:.4f} A; {len(rs)} frames 1.40..2.40 A; steps in kcal/mol')
    out = {'r': rs.tolist()}
    i0 = int(np.argmin(np.abs(rs - 1.47)))
    sel = [1.47, 1.60, 1.70, 1.75, 1.80, 1.85, 1.90, 2.00, 2.20, 2.40]
    print(f'{"arm":5s} {"mode":5s} rc {"maxstep":>8s} {"at r":>6s}  ' + ' '.join(f'{x:7.2f}' for x in sel) + '   (E - E(1.47), kcal/mol)')
    for (arm, m), r in res.items():
        if any(e is None for e in r['E']): print(arm, m, 'FAILED rc', r['rc'], r['dir']); continue
        E = np.array(r['E']) * K; st = np.abs(np.diff(E)); j = int(st.argmax())
        rel = [E[int(np.argmin(np.abs(rs - x)))] - E[i0] for x in sel]
        print(f'{arm:5s} {m:5s} {r["rc"]:2d} {st.max():8.2f} {rs[j]:.2f}-{rs[j + 1]:.2f} ' + ' '.join(f'{x:7.2f}' for x in rel))
        out[f'{arm}_{m}'] = {'E': (E / K).tolist(), 'max_step': float(st.max()), 'at': float(rs[j])}
    json.dump(out, open(f'{HERE}/q14_{a.tag}.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
