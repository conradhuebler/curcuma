#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 18, 2026, RWP8 Q12; AI-generated, machine-tested only).
"""Q12: reference distances per element pair for the react contact window (docs/REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md).

thr = (rcov_X + rcov_Y) fat_X fat_Y (gfnff_method.cpp, ATOMIC_RAD_ANGSTROM in element_tables.h, fat[] in gfnff.h).
Window of an order-switch formation (bo2: centre 1.4 thr, k -6): entry o > 0.1 at 1.611 thr, s = 1 at o = 0.9 = 1.189 thr,
revert c < 0.02 at 1.739 thr. A pair factor f multiplies thr (all three radii scale with f).

Data (no MD enters):
  covalent X-Y  shortest bonded pair (r < 1.25 thr) over every GMTKN55 struc.xyz and every r2SCAN-3c Q0 inp.xyz
                (ORCA Opt geometry, ../_q0_orca/jobs/*/inp.xyz); r(H-X) also from A1h_mol_HX (r2SCAN-3c)
  contact X...Y shortest non-bonded pair in reference MINIMA: GMTKN55 AHB21 (complexes), Q0 A2_min_* and A1_cplx_*
                (r2SCAN-3c); for X...H only H whose nearest heavy atom D != X with r >= 1.25 r_DH (no shared proton)
Rule (fixed here, before any Q12 MD run):
  f_cov = 1.05 r_cov(X-Y) / (1.189 thr)          window end s = 1 at least 5 % outside the shortest covalent bond
  H pairs (X-H):     f = max(f_cov, min(1, 0.95 d_HB / (1.611 thr)))   entry 5 % inside the shortest H-bond minimum
  heavy pairs (X-O): f = f_cov (no bonded X-O chemistry from X- + H2O; narrowest window the covalent floor allows),
                     checked: entry < shortest reference X...O contact
usage: python3 q12_ref_pairs.py
"""
import glob, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(f'{HERE}/../..')
Q0 = os.path.normpath(f'{REPO}/../_q0_orca/jobs')
RCOV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.64, 'F': 0.60, 'S': 1.04, 'Cl': 1.00, 'Br': 1.17, 'I': 1.36, 'P': 1.09}
FAT = {'H': 1.02, 'C': 1.00, 'N': 1.00, 'O': 1.02, 'F': 1.05, 'S': 1.00, 'Cl': 1.00, 'Br': 1.00, 'I': 0.98, 'P': 0.97}
HAL = ['F', 'Cl', 'Br', 'I']
PAIRS = [('F', 'H'), ('Cl', 'H'), ('Br', 'H'), ('I', 'H'), ('Cl', 'O'), ('Br', 'O'), ('I', 'O'), ('F', 'O'), ('Cl', 'N')]
ENTRY, END, REV = 1.611, 1.189, 1.739


def thr(a, b):
    return (RCOV[a] + RCOV[b]) * FAT[a] * FAT[b]


def read_xyz(fn):
    try:
        L = open(fn).read().split('\n')
        n = int(L[0].split()[0])
        sym, x = [], []
        for l in L[2:2 + n]:
            p = l.split()
            s = p[0].capitalize()
            if s not in RCOV:
                s = s if s in RCOV else '?'
            sym.append(s); x.append([float(v) for v in p[1:4]])
        return sym, np.array(x)
    except Exception:
        return None


def files_cov():
    return sorted(glob.glob(f'{REPO}/test_cases/GMTKN55-testset/*/*/struc.xyz')) + sorted(glob.glob(f'{Q0}/[A-Z]*/inp.xyz'))


def files_min():
    out = [f for f in sorted(glob.glob(f'{REPO}/test_cases/GMTKN55-testset/AHB21/*/struc.xyz')) if os.path.basename(os.path.dirname(f))[-1] not in 'AB']
    return out + sorted(glob.glob(f'{Q0}/A2_min_*/inp.xyz')) + sorted(glob.glob(f'{Q0}/A1_cplx_*/inp.xyz')) + sorted(glob.glob(f'{Q0}/A1n_cplx_*/inp.xyz'))


def tag(f):
    return os.path.relpath(f, REPO if f.startswith(REPO) else Q0).replace('test_cases/GMTKN55-testset/', '').replace('/struc.xyz', '').replace('/inp.xyz', '')


def main():
    cov = {p: (9.9, '') for p in PAIRS}
    for f in files_cov():
        m = read_xyz(f)
        if m is None:
            continue
        sym, x = m
        for i in range(len(sym)):
            for j in range(len(sym)):
                if i == j:
                    continue
                p = (sym[i], sym[j])
                if p in cov:
                    r = float(np.linalg.norm(x[i] - x[j]))
                    if r < 1.25 * thr(*p) and r < cov[p][0]:
                        cov[p] = (r, tag(f))
    con = {p: [] for p in PAIRS}
    for f in files_min():
        m = read_xyz(f)
        if m is None:
            continue
        sym, x = m
        n = len(sym)
        D = np.linalg.norm(x[:, None] - x[None], axis=2)
        for i in range(n):
            for j in range(n):
                p = (sym[i], sym[j])
                if i == j or p not in con:
                    continue
                r = D[i, j]
                if r < 1.25 * thr(*p) or r > 4.0:
                    continue  # bonded or far
                if sym[j] == 'H':
                    heavy = sorted((D[j, k], k) for k in range(n) if sym[k] != 'H' and k != j)
                    if not heavy or heavy[0][1] == i or r < 1.25 * heavy[0][0]:
                        continue
                    con[p].append((r, sym[heavy[0][1]], tag(f)))
                else:
                    con[p].append((r, '-', tag(f)))
    print(f'{"pair":6s} {"thr":>6s} {"entry":>6s} {"r_cov":>6s} {"src_cov":24s} {"d_min":>6s} {"D":2s} {"src_contact":22s} {"f_cov":>6s} {"f_ref":>6s} {"f":>6s} {"newentry":>8s} {"s=1":>6s} {"revert":>6s}  check')
    for p in PAIRS:
        t = thr(*p)
        rc, sc = cov[p]
        c = sorted(con[p])
        dmin, dd, sd = c[0] if c else (float('nan'), '-', 'none')
        f_cov = 1.05 * rc / (END * t) if rc < 9 else float('nan')
        if p[1] == 'H':
            f_ref = min(1.0, 0.95 * dmin / (ENTRY * t)) if c else float('nan')
            f = max(f_cov, f_ref) if c else f_cov
        else:
            f_ref = float('nan'); f = f_cov
        ok = (not c) or ENTRY * f * t < dmin
        print(f'{p[0]+"-"+p[1]:6s} {t:6.3f} {ENTRY*t:6.3f} {rc:6.3f} {sc[:24]:24s} {dmin:6.3f} {dd:2s} {sd[:22]:22s} {f_cov:6.3f} {f_ref:6.3f} {f:6.3f} '
              f'{ENTRY*f*t:8.3f} {END*f*t:6.3f} {REV*f*t:6.3f}  {"entry<contact" if ok else "ENTRY>=CONTACT"} (n contacts {len(c)})')
    print('shortest 3 contacts per pair:')
    for p in PAIRS:
        print(f'  {p[0]}-{p[1]}: ' + '; '.join(f'{r:.3f} ({d}, {s})' for r, d, s in sorted(con[p])[:3]))
    for X in HAL:
        m = read_xyz(f'{Q0}/A1h_mol_H{X}/inp.xyz')
        if m:
            print(f'  r(H-{X}) r2SCAN-3c A1h_mol_H{X}: {np.linalg.norm(m[1][0] - m[1][1]):.4f} A')


if __name__ == '__main__':
    main()
