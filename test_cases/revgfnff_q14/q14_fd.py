#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q14 criterion K4; AI-generated, machine-run only, not reviewed).
"""K4: finite-difference gate of the fully assembled surface with react_frag_heavy_split_blend on.
Frames: CH3NH- + 25 H2O (q14_scan geometry) at r(N-C) = given list (window 1.845 .. 2.306 A at s_max 1.25), fresh -sp.
Analytic: -sp -dump_gradient (Eh/A). FD: central differences, h = 1e-4 A, of fresh -sp energies (one -batch run of all
displaced frames, no topology reuse) for every coordinate of N1, C2, H3-H6 and 12 random coordinates (seed 7).
Also prints lambda of the heavy contact (verbosity 2 line 'contact ...: lambda'). usage: q14_fd.py BIN [--arms B0S,V1aS] [--r 1.90,2.00,2.10,2.20]"""
import argparse, json, os, re, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from q14_scan import REACT, ARMS, frames  # noqa: E402
STRIP = re.compile(r'\x1b\[[0-9;]*m')


def write(fn, sym, Xs):
    with open(fn, 'w') as f:
        for X in Xs: f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {a:.12f} {b:.12f} {c:.12f}\n' for s, (a, b, c) in zip(sym, X)))


def gate(binary, arm, sym, X, h=1e-4, nrand=12):
    d = tempfile.mkdtemp(prefix=f'fd_{arm}_', dir=f'{HERE}/runs_fd'); write(f'{d}/c.xyz', sym, [X])
    base = [*REACT, *ARMS[arm], '-charge', '-1', '-no_bmt', '-threads', '1']
    p = subprocess.run([binary, '-sp', 'c.xyz', *base, '-verbosity', '2', '-dump_gradient', 'g.txt'], cwd=d, capture_output=True, text=True)
    out = STRIP.sub('', p.stdout); open(f'{d}/c.log', 'w').write(out)
    lam = re.findall(r'contact (\d+)-(\d+): lambda = ([0-9.]+) \((\d+) atom pair', out)
    txt = open(f'{d}/g.txt').read()
    G = np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1, 3)
    rng = np.random.default_rng(7); n = len(sym)
    coords = [(a, c) for a in range(6) for c in range(3)] + [(int(a), int(c)) for a, c in zip(rng.integers(6, n, nrand), rng.integers(0, 3, nrand))]
    Xs = []
    for a, c in coords:
        for s in (1, -1):
            Y = X.copy(); Y[a, c] += s * h; Xs.append(Y)
    write(f'{d}/fd.xyz', sym, Xs)
    subprocess.run([binary, '-sp', 'fd.xyz', *base, '-verbosity', '0', '-batch', 'true', '-batch_out', 'fd.jsonl'], cwd=d, capture_output=True, text=True)
    E = {}
    for line in open(f'{d}/fd.jsonl'):
        r = json.loads(line); E[r['frame']] = r['energy_eh']
    dev = []
    for k, (a, c) in enumerate(coords):
        fd = (E[2 * k] - E[2 * k + 1]) / (2 * h); dev.append(abs(fd - G[a, c]))
    return max(dev), float(np.abs(G).max()), lam, d


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arms', default='B0S,V1aS')
    ap.add_argument('--r', default='1.90,2.00,2.10,2.20'); a = ap.parse_args(); b = os.path.abspath(a.curcuma)
    os.makedirs(f'{HERE}/runs_fd', exist_ok=True)
    rs = [float(x) for x in a.r.split(',')]; sym, fr, r0 = frames(rs)
    print(f'binary {b}; FD h = 1e-4 A, 30 coordinates per frame (18 of N1,C2,H3-H6 + 12 random), Eh/A')
    for arm in a.arms.split(','):
        for r, X in zip(rs, fr):
            dev, gmax, lam, d = gate(b, arm, sym, X)
            heavy = [x for x in lam]
            print(f'{arm:5s} r(N-C) {r:.2f}  max|ana-FD| {dev:.2e}  max|g| {gmax:.3f}  window contacts (f-g lambda npairs): '
                  + ' '.join(f'{x[0]}-{x[1]}:{float(x[2]):.4f}/{x[3]}' for x in heavy))


if __name__ == '__main__':
    main()
