#!/usr/bin/env python3
# Claude Generated (Dec 2026, RWP-Q Q14; AI-generated): which part of the fresh-sp surface fails the FD gate at r(N-C) 2.0 A
# (arms: master-only react, react + ensemble, + proton, + B0, + switch); 6 coordinates of N1, C2, h = 1e-4 A.
import os, sys, subprocess, tempfile, json, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from q14_fd import write
from q14_scan import frames, B0, SW
B = os.path.abspath(sys.argv[1]); r = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0
R0 = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.disp_c6_fused', 'false', '-gfnff.cache_topology', 'false']
E1 = ['-gfnff.react_frag_charge_ensemble', 'true']; P1 = ['-gfnff.react_frag_proton_assign', 'true']
ARMS = {'react': R0, 'static_rev': ['-method', 'revgfnff', '-gfnff.cache_topology', 'false'], 'react+E': R0 + E1, 'react+E+P': R0 + E1 + P1,
        'react+E+P+B0': R0 + E1 + P1 + B0, 'react+E+P+B0+SW': R0 + E1 + P1 + B0 + SW, 'react+B0': R0 + B0}
sym, fr, _ = frames([r]); X = fr[0]; h = 1e-4
os.makedirs(f'{HERE}/runs_fd', exist_ok=True)
for name, args in ARMS.items():
    d = tempfile.mkdtemp(prefix='probe_', dir=f'{HERE}/runs_fd'); write(f'{d}/c.xyz', sym, [X])
    base = [*args, '-charge', '-1', '-no_bmt', '-threads', '1', '-verbosity', '0']
    subprocess.run([B, '-sp', 'c.xyz', *base, '-dump_gradient', 'g.txt'], cwd=d, capture_output=True)
    txt = open(f'{d}/g.txt').read()
    G = np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1, 3)
    Xs = []
    for a in (0, 1):
        for c in range(3):
            for s in (1, -1):
                Y = X.copy(); Y[a, c] += s * h; Xs.append(Y)
    write(f'{d}/fd.xyz', sym, Xs)
    subprocess.run([B, '-sp', 'fd.xyz', *base, '-batch', 'true', '-batch_out', 'fd.jsonl'], cwd=d, capture_output=True)
    E = {json.loads(l)['frame']: json.loads(l)['energy_eh'] for l in open(f'{d}/fd.jsonl')}
    dev = [abs((E[2 * k] - E[2 * k + 1]) / (2 * h) - G[k // 3, k % 3]) for k in range(6)]
    print(f'{name:18s} r {r:.2f} max|ana-FD| {max(dev):.2e}  per coord ' + ' '.join(f'{x:.1e}' for x in dev))
