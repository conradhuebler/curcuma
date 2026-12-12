#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q16 criteria K4/W4, copy of q15_fd.py; AI-generated, machine-run only, not reviewed).
"""K4/W4 (Q16): FD gate of the assembled surface. Analytic -sp -dump_gradient (Eh/A) against central differences (h = 1e-4 A, every
coordinate) of -sp energies (one -batch run of the displaced frames, fresh topology each). Cases as pre-registered: static b2 + X at
CH3NH2 f = 1.00 and 1.20, CH3NH- f = 1.25; B0 + X at CH3NH2 f = 1.20 (fresh single points: below s = 1 carried = fresh topology);
static b2 + X + V1a + Y (N:1.15,P:1.15, a non-trivial value) at f = 1.00 of CH3NH-, (CH3)2N-, N2H3- and CH3NH- f = 1.20. Gate 1e-6 Eh/A.
usage: python3 q16_fd.py BIN > q16_fd.out"""
import json, os, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from q16_curves import REACT, B0, V1A, X  # noqa: E402
Y = ['-gfnff.rev_anion_bond_factor', 'N:1.15,P:1.15']
META = json.load(open(os.path.join(HERE, '..', 'revgfnff_q15', 'frames', 'meta.json')))['species']
F = [round(0.90 + 0.05 * k, 2) for k in range(15)]


def frame(sp, f):
    L = open(f'{HERE}/../revgfnff_q15/frames/{sp}.xyz').read().splitlines(); n = int(L[0]); k = F.index(f) * (n + 2)
    rows = [l.split() for l in L[k + 2:k + 2 + n]]
    return [r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows])


def write(fn, sym, Xs):
    with open(fn, 'w') as fh:
        for X in Xs: fh.write(f'{len(sym)}\n\n' + ''.join(f'{s} {a:.12f} {b:.12f} {c:.12f}\n' for s, (a, b, c) in zip(sym, X)))


def gate(binary, flags, sym, X, tag, charge, h=1e-4):
    d = tempfile.mkdtemp(prefix=f'fd_{tag}_', dir=f'{HERE}/runs_fd'); write(f'{d}/c.xyz', sym, [X])
    base = [*flags, '-charge', str(charge), '-no_bmt', '-threads', '1', '-gfnff.cache_topology', 'false']
    subprocess.run([binary, '-sp', 'c.xyz', *base, '-verbosity', '0', '-dump_gradient', 'g.txt'], cwd=d, capture_output=True, text=True)
    txt = open(f'{d}/g.txt').read()
    G = np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1, 3)
    Xs = []
    for a in range(len(sym)):
        for c in range(3):
            for s in (1, -1):
                Y = X.copy(); Y[a, c] += s * h; Xs.append(Y)
    write(f'{d}/fd.xyz', sym, Xs)
    subprocess.run([binary, '-sp', 'fd.xyz', *base, '-verbosity', '0', '-batch', 'true', '-batch_out', 'fd.jsonl'], cwd=d, capture_output=True, text=True)
    E = {json.loads(l)['frame']: json.loads(l)['energy_eh'] for l in open(f'{d}/fd.jsonl')}
    dev = [abs((E[2 * k] - E[2 * k + 1]) / (2 * h) - G[k // 3, k % 3]) for k in range(3 * len(sym))]
    return max(dev), float(np.abs(G).max())


def main():
    b = os.path.abspath(sys.argv[1]); os.makedirs(f'{HERE}/runs_fd', exist_ok=True)
    st = ['-method', 'revgfnff', *X]
    cases = [('b2+X', st, 'ch3nh2', 1.00), ('b2+X', st, 'ch3nh2', 1.20), ('b2+X', st, 'ch3nh_m', 1.25), ('B0+X', REACT + B0 + X, 'ch3nh2', 1.20),
             ('b2+X+V1a+Y', st + V1A + Y, 'ch3nh_m', 1.00), ('b2+X+V1a+Y', st + V1A + Y, 'me2n_m', 1.00), ('b2+X+V1a+Y', st + V1A + Y, 'n2h3_m', 1.00),
             ('b2+X+V1a+Y', st + V1A + Y, 'ch3nh_m', 1.20)]
    print(f'binary {b}; h = 1e-4 A, all coordinates; gate 1e-6 Eh/A')
    ok = True
    for name, fl, sp, f in cases:
        sym, Xg = frame(sp, f); dev, gm = gate(b, fl, sym, Xg, f'{sp}_{f}', META[sp]['charge'])
        ok &= dev <= 1e-6
        print(f'{name:12s} {sp:8s} f {f:.2f}  max|ana-FD| {dev:.2e} Eh/A  max|g| {gm:.4f}  {"pass" if dev <= 1e-6 else "FAIL"}')
    print('K4/W4', 'met' if ok else 'not met')


if __name__ == '__main__':
    main()
