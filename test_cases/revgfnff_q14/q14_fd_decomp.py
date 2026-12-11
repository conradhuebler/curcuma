#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q14 criterion K4; AI-generated, machine-run only, not reviewed).
"""K4 with decomposition. The fresh -sp surface of CH3NH- + 25 H2O already fails the FD gate at a stretched N-C bond without
the switch (also static revgfnff, see q14_fd_probe.py), so the switch is checked by linearity: with the switch on,
E = (1 - lam) E_A + lam E_B (two corners; A = merged = the switch with s_max 1e3, lam ~ 0; B = split = switch off), so
the signed FD error of the switch arm must equal (1 - lam) err_A + lam err_B if the analytic dlam/dx term is exact.
Per frame: lam (verbosity 2), max |err_on|, max |err_A|, max |err_B|, max |err_on - ((1-lam) err_A + lam err_B)| over 30
coordinates (18 of N1, C2, H3-H6 + 12 random, seed 7), h = 1e-4 A, Eh/A.  usage: q14_fd_decomp.py BIN [--arm B0|V1a] [--r ...]"""
import argparse, json, os, re, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from q14_scan import REACT, B0, V1A, SW, frames  # noqa: E402
from q14_fd import write  # noqa: E402
STRIP = re.compile(r'\x1b\[[0-9;]*m')


def errors(binary, args, sym, X, coords, h, tag):
    d = tempfile.mkdtemp(prefix=f'dec_{tag}_', dir=f'{HERE}/runs_fd'); write(f'{d}/c.xyz', sym, [X])
    base = [*REACT, *args, '-charge', '-1', '-no_bmt', '-threads', '1']
    p = subprocess.run([binary, '-sp', 'c.xyz', *base, '-verbosity', '2', '-dump_gradient', 'g.txt'], cwd=d, capture_output=True, text=True)
    lam = [float(x) for x in re.findall(r'contact \d+-\d+: lambda = ([0-9.]+) \(1 atom pair', STRIP.sub('', p.stdout))]
    txt = open(f'{d}/g.txt').read()
    G = np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1, 3)
    Xs = []
    for a, c in coords:
        for s in (1, -1):
            Y = X.copy(); Y[a, c] += s * h; Xs.append(Y)
    write(f'{d}/fd.xyz', sym, Xs)
    subprocess.run([binary, '-sp', 'fd.xyz', *base, '-verbosity', '0', '-batch', 'true', '-batch_out', 'fd.jsonl'], cwd=d, capture_output=True)
    E = {json.loads(l)['frame']: json.loads(l)['energy_eh'] for l in open(f'{d}/fd.jsonl')}
    return np.array([G[a, c] - (E[2 * k] - E[2 * k + 1]) / (2 * h) for k, (a, c) in enumerate(coords)]), lam


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arm', default='B0')
    ap.add_argument('--r', default='1.90,2.00,2.10,2.20'); a = ap.parse_args(); b = os.path.abspath(a.curcuma)
    os.makedirs(f'{HERE}/runs_fd', exist_ok=True)
    flags = B0 if a.arm == 'B0' else B0 + V1A
    rs = [float(x) for x in a.r.split(',')]; sym, fr, _ = frames(rs); n = len(sym)
    rng = np.random.default_rng(7)
    coords = [(i, c) for i in range(6) for c in range(3)] + [(int(i), int(c)) for i, c in zip(rng.integers(6, n, 12), rng.integers(0, 3, 12))]
    print(f'binary {b}; arm {a.arm}; h = 1e-4 A; 30 coordinates; Eh/A; A = switch with s_max 1e3, B = switch off')
    for r, X in zip(rs, fr):
        e_on, lam = errors(b, flags + SW, sym, X, coords, 1e-4, 'on')
        e_a, lam_a = errors(b, flags + SW + ['-gfnff.react_frag_heavy_split_s_max', '1000'], sym, X, coords, 1e-4, 'A')
        e_b, _ = errors(b, flags, sym, X, coords, 1e-4, 'B')
        if len(lam) != 1:
            print(f'r {r:.2f}: {len(lam)} heavy window contacts (expected 1), lam {lam}'); continue
        L = lam[0]; pred = (1 - L) * e_a + L * e_b
        print(f'r {r:.2f} lam {L:.4f} (A: {lam_a})  max|err_on| {np.abs(e_on).max():.2e}  max|err_A| {np.abs(e_a).max():.2e}  '
              f'max|err_B| {np.abs(e_b).max():.2e}  max|err_on - pred| {np.abs(e_on - pred).max():.2e}')


if __name__ == '__main__':
    main()
