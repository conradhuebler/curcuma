#!/usr/bin/env python3
# Claude Generated (Dec 2026, H1; AI-generated): energy change head -> fix per arm and r(N-C) (full precision from -dump_gradient)
import os, re, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fd_h1 import ARMS, write, frames
OLD, NEW = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
rs = [1.9, 2.0, 2.1, 2.2]; sym, fr, _ = frames(rs)


def e(b, args, X):
    d = tempfile.mkdtemp(prefix='de_', dir=f'{HERE}/runs'); write(f'{d}/c.xyz', sym, [X])
    subprocess.run([b, '-sp', 'c.xyz', *args, '-charge', '-1', '-no_bmt', '-threads', '1', '-verbosity', '0', '-dump_gradient', 'g.txt'],
                   cwd=d, capture_output=True)
    return float(re.search(r'#\s*energy\s+(-?\d+\.\d+)', open(f'{d}/g.txt').read()).group(1))


print('arm r E_old E_new dE(Eh)')
for arm, args in ARMS.items():
    for r, X in zip(rs, fr):
        a, b = e(OLD, args, X), e(NEW, args, X)
        print(f'{arm:16s} {r:.2f} {a:.10f} {b:.10f} {b - a:+.3e}', flush=True)
