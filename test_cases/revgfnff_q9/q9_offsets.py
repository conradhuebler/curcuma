#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP8 Q9; AI-generated, machine-tested only).
"""Etot change per md.log data row (0.25 fs) at offsets -4..+4 rows from each row that contains an undo ('REACT bond
broken'), the metric of test_cases/revgfnff_q8/q8_offsets.py, for arbitrary arm directories (runs with Cl-O formation
skipped and counted). Also per undo row: median of row 0 and of row +1 (acceptance A2: |median| < 0.01 kcal/mol).
usage: python3 q9_offsets.py ARMDIR [ARMDIR ...]     (ARMDIR = runs/<arm>, containing <system>_s<seed>/md.log)
"""
import glob, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q8'))
from q8_analyze import ANSI, EH  # noqa: E402
BR = re.compile(r'REACT bond broken: ')
CLO = re.compile(r'REACT bond formed: (Cl\d+-O\d+|O\d+-Cl\d+) ')
ROWRE = re.compile(r'^\s*\d+\.\d+(\s+-?(?:\d+\.\d+|nan|inf)){12,}\s*$')
K = 4


def run_rows(d):
    E, ev = [], []
    txt = ANSI.sub('', open(f'{d}/md.log', errors='replace').read())
    if CLO.search(txt):
        return None
    for l in txt.splitlines():
        if ROWRE.match(l):
            E.append(float(l.split()[5]) * EH)
        elif BR.search(l) and E:
            ev.append(len(E))
    return np.array(E), sorted(set(ev))


for arm in sys.argv[1:]:
    acc = np.zeros(2 * K + 1); rest = 0.0; nev = 0; nrun = 0; nskip = 0
    r0, r1 = [], []
    for d in sorted(glob.glob(f'{arm}/*_s*')):
        rr = run_rows(d)
        if rr is None:
            nskip += 1; continue
        nrun += 1
        E, ev = rr
        dE = np.diff(E)
        nev += len(ev)
        evs = np.array(ev) - 1
        evset = set(evs.tolist())
        for e in evs:
            if 0 <= e < len(dE):
                r0.append(dE[e])
            if 0 <= e + 1 < len(dE) and (e + 1) not in evset:
                r1.append(dE[e + 1])
        for i in range(len(dE)):
            if len(evs) == 0: rest += dE[i]; continue
            j = np.argmin(np.abs(evs - i)); off = i - evs[j]
            if abs(off) <= K: acc[off + K] += dE[i]
            else: rest += dE[i]
    print(f"{os.path.basename(arm.rstrip('/')):5s} runs {nrun} (Cl-O skipped {nskip}) undo rows {nev}: "
          + ' '.join(f'{o:+d}:{v:+.1f}' for o, v in zip(range(-K, K + 1), acc)) + f'  rest {rest:+.1f}'
          + (f' | per undo: row0 mean {np.mean(r0):+.4f} median {np.median(r0):+.4f}, row+1 mean {np.mean(r1):+.4f}'
             f' median {np.median(r1):+.4f} (n {len(r0)}/{len(r1)})' if r0 else ''))
