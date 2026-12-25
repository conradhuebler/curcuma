#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, H1; AI-generated, machine-run only, not reviewed).
"""H1 FD gate of the fully assembled react surface (CH3NH- + 25 H2O, Q14 frames), batch FD like q14_fd.py.
usage: fd_h1.py BIN [--arms a,b] [--r 1.9,2.0] [--h 1e-4] [--ncoord 30|6] [--extra '-flag v ...']
Prints max|ana-FD| per arm/r/h and the signed per-coordinate error for the first 6 coordinates (N1, C2)."""
import argparse, json, os, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(f'{HERE}/../..')
sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q14')
from q14_fd import write  # noqa: E402
from q14_scan import frames, B0, SW  # noqa: E402
R0 = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.disp_c6_fused', 'false', '-gfnff.cache_topology', 'false']
E1 = ['-gfnff.react_frag_charge_ensemble', 'true']; P1 = ['-gfnff.react_frag_proton_assign', 'true']
ARMS = {'react': R0, 'static_rev': ['-method', 'revgfnff', '-gfnff.cache_topology', 'false'], 'react+E': R0 + E1,
        'react+E+P': R0 + E1 + P1, 'react+E+P+B0': R0 + E1 + P1 + B0, 'react+E+P+B0+SW': R0 + E1 + P1 + B0 + SW,
        'react+B0': R0 + B0}


def gate(b, args, sym, X, coords, h):
    os.makedirs(f'{HERE}/runs', exist_ok=True)
    d = tempfile.mkdtemp(prefix='fd_', dir=f'{HERE}/runs'); write(f'{d}/c.xyz', sym, [X])
    base = [*args, '-charge', '-1', '-no_bmt', '-threads', '1', '-verbosity', '0']
    subprocess.run([b, '-sp', 'c.xyz', *base, '-dump_gradient', 'g.txt'], cwd=d, capture_output=True)
    txt = open(f'{d}/g.txt').read()
    G = np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1, 3)
    Xs = []
    for a, c in coords:
        for s in (1, -1):
            Y = X.copy(); Y[a, c] += s * h; Xs.append(Y)
    write(f'{d}/fd.xyz', sym, Xs)
    subprocess.run([b, '-sp', 'fd.xyz', *base, '-batch', 'true', '-batch_out', 'fd.jsonl'], cwd=d, capture_output=True)
    E = {json.loads(l)['frame']: json.loads(l)['energy_eh'] for l in open(f'{d}/fd.jsonl')}
    return np.array([G[a, c] - (E[2 * k] - E[2 * k + 1]) / (2 * h) for k, (a, c) in enumerate(coords)])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arms', default=','.join(ARMS))
    ap.add_argument('--r', default='2.0'); ap.add_argument('--h', default='1e-4'); ap.add_argument('--ncoord', type=int, default=30)
    ap.add_argument('--extra', default='')
    a = ap.parse_args(); b = os.path.abspath(a.curcuma)
    rs = [float(x) for x in a.r.split(',')]; sym, fr, _ = frames(rs); n = len(sym)
    rng = np.random.default_rng(7)
    coords = [(i, c) for i in range(6) for c in range(3)] + [(int(i), int(c)) for i, c in zip(rng.integers(6, n, 12), rng.integers(0, 3, 12))]
    if a.ncoord == 6: coords = coords[:6]
    extra = a.extra.split() if a.extra else []
    print(f'binary {b}; {len(coords)} coordinates; Eh/A; extra {extra}')
    worst = 0.0
    for arm in a.arms.split(','):
        for r, X in zip(rs, fr):
            for h in [float(x) for x in a.h.split(',')]:
                e = gate(b, ARMS[arm] + extra, sym, X, coords, h); worst = max(worst, np.abs(e).max())
                print(f'{arm:16s} r {r:.2f} h {h:.0e} max|ana-FD| {np.abs(e).max():.2e}  N1,C2 signed ' + ' '.join(f'{x:+.2e}' for x in e[:6]), flush=True)
    print(f'overall max {worst:.2e}')


if __name__ == '__main__':
    main()
