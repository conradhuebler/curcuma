#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 17, 2026, RWP8 Q11; AI-generated, machine-tested only).
"""Q11: anion...H contact distances in DFT/reference MINIMA, in units of the react scan threshold
thr = (rcov_X + rcov_H) fat_X fat_H (gfnff_method.cpp detectReactiveBondChanges, element_tables.h, gfnff.h fat[]).

Rule (fixed before any MD run of Q11): an H-bond contact is a pair X...H with X in {F, Cl, Br, I} (halide set) or
O/N/S (information only), H bonded to a donor D != X (its nearest heavy atom) and r_XH >= 1.25 r_DH (asymmetric, i.e.
not a shared proton such as FHF-). Pre-registered opt-in value:
    react_hbond_window_scale = 0.9 * min_halide(r_XH / thr) / 1.611
(1.611 = the order-switch entry factor rev_bo2_form 0.1 at bo2_center 1.4, width -6), i.e. the scaled entry radius
lies 10 % inside the shortest halide H-bond of the references, the scaled revert radius (1.739/1.611 of it) still
inside that H-bond.

Sources: GMTKN55 AHB21 complexes (test_cases/GMTKN55-testset/AHB21/<n>/struc.xyz, level of the set, not checked here),
r2SCAN-3c minima ../_q0_orca/jobs/A2_min_{clh2o,fh2o,ohh2o}/inp.xyz (ORCA Opt output geometry).
usage: python3 q11_ref_contacts.py
"""
import glob, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(f'{HERE}/../..')
Q0 = os.path.normpath(f'{REPO}/../_q0_orca/jobs')
RCOV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.64, 'F': 0.60, 'S': 1.04, 'Cl': 1.00, 'Br': 1.17, 'I': 1.36}
FAT = {'H': 1.02, 'C': 1.00, 'N': 1.00, 'O': 1.02, 'F': 1.05, 'S': 1.00, 'Cl': 1.00, 'Br': 1.00, 'I': 0.98}
HAL = {'F', 'Cl', 'Br', 'I'}
ENTRY = 1.611


def thr(a, b):
    return (RCOV[a] + RCOV[b]) * FAT[a] * FAT[b]


def read_xyz(fn):
    L = open(fn).read().split('\n')
    n = int(L[0].split()[0])
    sym, x = [], []
    for l in L[2:2 + n]:
        p = l.split()
        sym.append(p[0].capitalize()); x.append([float(v) for v in p[1:4]])
    return sym, np.array(x)


def contacts(sym, x):
    out = []
    for h, sh in enumerate(sym):
        if sh != 'H':
            continue
        heavy = [(np.linalg.norm(x[h] - x[k]), k) for k, s in enumerate(sym) if s != 'H']
        heavy.sort()
        if len(heavy) < 2:
            continue
        rdh, d = heavy[0]
        for r, k in heavy[1:]:
            if sym[k] in HAL | {'O', 'N', 'S'} and r >= 1.25 * rdh and r <= 3.5:
                out.append((sym[k], sym[d], r, r / thr(sym[k], 'H')))
    return out


def main():
    rows = []
    for d in sorted(glob.glob(f'{REPO}/test_cases/GMTKN55-testset/AHB21/*')):
        b = os.path.basename(d)
        if b[-1] in 'AB' or not os.path.exists(f'{d}/struc.xyz'):
            continue
        for c in contacts(*read_xyz(f'{d}/struc.xyz')):
            rows.append((f'AHB21/{b}',) + c)
    for n in ('clh2o', 'fh2o', 'ohh2o'):
        f = f'{Q0}/A2_min_{n}/inp.xyz'
        if os.path.exists(f):
            for c in contacts(*read_xyz(f)):
                rows.append((f'A2_min_{n}',) + c)
    print(f'{"source":16s} X  D   r_XH/A  r/thr  (entry 1.611x = r/thr; revert 1.739x)')
    # only the shortest contact per (source, X element): the H-bond, not a second H of the same donor
    best = {}
    for s, X, D, r, q in rows:
        k = (s, X)
        if k not in best or r < best[k][2]:
            best[k] = (X, D, r, q)
    for (s, _), (X, D, r, q) in sorted(best.items()):
        print(f'{s:16s} {X:2s} {D:2s} {r:7.3f} {q:6.3f}  {"inside entry" if q < ENTRY else ""}')
    hal = [v[3] for v in best.values() if v[0] in HAL]
    print(f'halide contacts n = {len(hal)}: r/thr min {min(hal):.3f} median {np.median(hal):.3f} max {max(hal):.3f}; '
          f'inside the 1.611x entry: {sum(q < ENTRY for q in hal)}; inside the 1.739x revert: {sum(q < 1.739 for q in hal)}')
    for X in sorted(HAL):
        v = [b[2] for b in best.values() if b[0] == X]
        if v:
            print(f'  {X}: n = {len(v)}, r_XH {min(v):.3f}-{max(v):.3f} A, thr {thr(X, "H"):.4f} A, entry {ENTRY * thr(X, "H"):.3f} A, '
                  f'revert {1.739 * thr(X, "H"):.3f} A')
    scale = 0.9 * min(hal) / ENTRY
    print(f'pre-registered react_hbond_window_scale = 0.9 * {min(hal):.4f} / 1.611 = {scale:.4f} (rounded to 0.01: {round(scale, 2):.2f})')
    for X in sorted(HAL):
        t = thr(X, 'H') * round(scale, 2)
        print(f'  {X}-H scaled: entry {ENTRY * t:.3f} A, revert {1.739 * t:.3f} A, window end s=1 {1.189 * t:.3f} A')


if __name__ == '__main__':
    main()
