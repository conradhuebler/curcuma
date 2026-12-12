#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q19; AI-generated, machine-run only, not reviewed).
"""Q19 input structures, built deterministically from library structures (test_cases/structures) into runs_inputs/
(generated run inputs, not library entries, not for commit):
  mamine_w25  CH3NH2 + 25 H2O (q 0): methylamide-water25 with one H added at N (sp3 completion, the one of the two
              tetrahedral positions with the larger clearance to the waters, N-H 1.01 A)
  meoh_w25    CH3OH + 25 H2O (q 0): methylamide-water25 with N -> O placed on the C->N line at C-O 1.43 A and the N-H
              hydrogen kept on its direction at O-H 0.96 A; the three C-H unchanged
  urea3_w8    urea3-water8.gfn2-relaxed unchanged (q 0, GFN2-relaxed, library)
  gas_mamine, gas_meoh, gas_urea3: the solutes of the three boxes without water (same coordinates)
  gas_ethane  library small/ethane.xyz unchanged
usage: python3 q19_systems.py   (prints min distance of every added/moved atom to the rest)"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
LIB = f'{REPO}/test_cases/structures'
OUT = f'{HERE}/runs_inputs'


def read(p):
    L = open(p).read().splitlines(); n = int(L[0].split()[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def write(name, sym, X, title):
    os.makedirs(OUT, exist_ok=True)
    with open(f'{OUT}/{name}.xyz', 'w') as f:
        f.write(f'{len(sym)}\n{title}\n' + ''.join(f'{s} {x:.6f} {y:.6f} {z:.6f}\n' for s, (x, y, z) in zip(sym, X)))


def unit(v):
    return v / np.linalg.norm(v)


def main():
    sym, X = read(f'{LIB}/clusters/methylamide-water25.xyz')
    assert sym[:6] == ['N', 'C', 'H', 'H', 'H', 'H']
    N, C, HN = X[0], X[1], X[2]
    u1, u2 = unit(C - N), unit(HN - N)
    b = -unit(u1 + u2); n = unit(np.cross(u1, u2)); th = np.radians(54.75)
    cands = [N + 1.01 * unit(b * np.cos(th) + s * n * np.sin(th)) for s in (+1, -1)]
    clear = [np.linalg.norm(X[6:] - c, axis=1).min() for c in cands]
    Hn = cands[int(np.argmax(clear))]
    sym_a = sym[:6] + ['H'] + sym[6:]; X_a = np.vstack([X[:6], Hn, X[6:]])
    write('mamine_w25', sym_a, X_a, 'CH3NH2 + 25 H2O, q 0: methylamide-water25 + H at N (q19_systems.py)')
    write('gas_mamine', sym_a[:7], X_a[:7], 'CH3NH2 from mamine_w25 (q19_systems.py)')
    print(f'mamine: added H clearance {max(clear):.3f} A (other candidate {min(clear):.3f})')
    O = C + 1.43 * unit(N - C); Ho = O + 0.96 * unit(HN - N)
    X_m = X.copy(); X_m[0] = O; X_m[2] = Ho; sym_m = ['O'] + sym[1:]
    write('meoh_w25', sym_m, X_m, 'CH3OH + 25 H2O, q 0: methylamide-water25 with N -> O (q19_systems.py)')
    write('gas_meoh', sym_m[:6], X_m[:6], 'CH3OH from meoh_w25 (q19_systems.py)')
    print(f'meoh: O clearance {np.linalg.norm(X[6:] - O, axis=1).min():.3f}, H(O) clearance {np.linalg.norm(X[6:] - Ho, axis=1).min():.3f} A')
    sym, X = read(f'{LIB}/clusters/urea3-water8.gfn2-relaxed.xyz')
    write('urea3_w8', sym, X, 'urea3-water8.gfn2-relaxed (library, unchanged)')
    # urea atoms = everything not in a water: an O with two H within 1.2 A and no C within 1.6 A is a water
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    water = set()
    for i, s in enumerate(sym):
        if s == 'O' and not any(sym[j] == 'C' and D[i, j] < 1.6 for j in range(len(sym))):
            hs = [j for j in range(len(sym)) if sym[j] == 'H' and D[i, j] < 1.2]
            if len(hs) == 2: water |= {i, *hs}
    keep = [i for i in range(len(sym)) if i not in water]
    assert len(keep) == 24, len(keep)
    write('gas_urea3', [sym[i] for i in keep], X[keep], 'urea trimer from urea3-water8.gfn2-relaxed without the 8 waters (q19_systems.py)')
    sym, X = read(f'{LIB}/small/ethane.xyz')
    write('gas_ethane', sym, X, 'ethane (library small/ethane.xyz, unchanged)')


if __name__ == '__main__':
    main()
