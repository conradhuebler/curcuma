#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q49; AI-generated, machine-run only, not reviewed).
"""Start geometries of the Q49 complexes (monomer from Open Babel + water on the acceptor lone pair). Writes start/<name>.xyz (acceptor atoms first, water last 3 atoms).
  python3 q49_build.py [--tilt]    --tilt = alternative start (water H tilted 25 degrees out of the lone-pair axis), written to start_alt/"""
import os, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SYS = {  # name: (smiles, acceptor heavy atom selector: ('N'|'O', index among that element in obabel order))
    'nh3': ('N', 'N', 0), 'ch3nh2': ('CN', 'N', 0), 'me2nh': ('CNC', 'N', 0), 'me3n': ('CN(C)C', 'N', 0), 'pyridine': ('c1ccncc1', 'N', 0),
    'aniline': ('Nc1ccccc1', 'N', 0), 'h2o': ('O', 'O', 0), 'ch3oh': ('CO', 'O', 0), 'me2o': ('COC', 'O', 0), 'formamide': ('NC=O', 'O', 0)}
COV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.63}


def monomer(smi):
    p = subprocess.run(['obabel', f'-:{smi}', '-oxyz', '--gen3d', '-h'], capture_output=True, text=True).stdout.splitlines()
    n = int(p[0]); sym = [l.split()[0] for l in p[2:2 + n]]; X = np.array([[float(v) for v in l.split()[1:4]] for l in p[2:2 + n]]); return sym, X


def nbrs(sym, X, a):
    return [b for b in range(len(sym)) if b != a and np.linalg.norm(X[a] - X[b]) < 1.25 * (COV[sym[a]] + COV[sym[b]])]


def build(name, tilt=0.0):
    smi, el, k = SYS[name]; sym, X = monomer(smi)
    a = [i for i, s in enumerate(sym) if s == el][k]; nb = nbrs(sym, X, a)
    u = [(X[b] - X[a]) / np.linalg.norm(X[b] - X[a]) for b in nb]
    if name == 'formamide':
        c = [b for b in nb if sym[b] == 'C'][0]; n = [i for i, s in enumerate(sym) if s == 'N'][0]
        co = (X[a] - X[c]) / np.linalg.norm(X[a] - X[c]); v = X[n] - X[c]; perp = v - v.dot(co) * co; perp /= np.linalg.norm(perp)
        d = 0.5 * co - np.sqrt(3) / 2 * perp
    else:
        d = -np.sum(u, axis=0)
        if name == 'h2o' or len(nb) == 2 and el == 'O' or True: pass
    d /= np.linalg.norm(d)
    # an arbitrary perpendicular for tilt and the water plane
    t = np.cross(d, [0.3, 0.5, 0.8]); t /= np.linalg.norm(t)
    if tilt:
        c_, s_ = np.cos(np.radians(tilt)), np.sin(np.radians(tilt)); d = c_ * d + s_ * t; d /= np.linalg.norm(d)
        t = np.cross(d, [0.3, 0.5, 0.8]); t /= np.linalg.norm(t)
    Hw = X[a] + 1.95 * d; Ow = Hw + 0.97 * d
    ang = np.radians(104.5); H2 = Ow + 0.97 * (-np.cos(ang) * d + np.sin(ang) * t)
    S = sym + ['H', 'O', 'H']; Y = np.vstack([X, Hw, Ow, H2]); return S, Y, a


def main():
    alt = '--tilt' in sys.argv; out = f'{HERE}/start_alt' if alt else f'{HERE}/start'; os.makedirs(out, exist_ok=True)
    for nm in SYS:
        S, Y, a = build(nm, 25.0 if alt else 0.0); n = len(S)
        dmin = min(np.linalg.norm(Y[i] - Y[j]) for i in range(n - 3) for j in range(n - 3, n) if not (i == a and j == n - 3))
        with open(f'{out}/{nm}.xyz', 'w') as f:
            f.write(f'{n}\nacceptor atom {a + 1} ({S[a]}), water = last 3 atoms (H O H), start H...A 1.95\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(S, Y)))
        print(f'{nm:10s} atoms {n:2d} acceptor {S[a]}{a + 1} min inter-fragment distance (other than H...A) {dmin:.2f} A')


if __name__ == '__main__':
    main()
