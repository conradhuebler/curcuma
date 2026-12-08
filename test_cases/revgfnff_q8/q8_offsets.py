#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q8; AI-generated, machine-tested only; diagnostic added after the arm results).
"""Etot change of the md.log data rows (every 0.25 fs) at offsets -4..+4 rows from each row that follows an undo
('REACT bond broken' lines between row k-1 and row k: offset 0 = Etot(k) - Etot(k-1)); each row is counted once at
its nearest undo. Sum over the runs of an arm without Cl-O formation (those are skipped and counted), kcal/mol, plus
all remaining rows. usage: python3 q8_offsets.py ARM ..."""
import glob, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from q8_analyze import ANSI, EH  # noqa: E402
BR = re.compile(r'REACT bond broken: ')
CLO = re.compile(r'REACT bond formed: (Cl\d+-O\d+|O\d+-Cl\d+) ')
ROWRE = re.compile(r'^\s*\d+\.\d+(\s+-?(?:\d+\.\d+|nan|inf)){12,}\s*$')
K = 4
for arm in sys.argv[1:]:
    acc = np.zeros(2 * K + 1); rest = 0.0; nev = 0; nrun = 0; nskip = 0
    for d in sorted(glob.glob(f'{HERE}/runs/{arm}/*')):
        E, ev = [], []
        txt = ANSI.sub('', open(f'{d}/md.log', errors='replace').read())
        if CLO.search(txt):
            nskip += 1; continue
        nrun += 1
        for l in txt.splitlines():
            if ROWRE.match(l):
                E.append(float(l.split()[5]) * EH)
            elif BR.search(l) and E:
                ev.append(len(E))  # undo lies between row len(E)-1 and row len(E)
        dE = np.diff(np.array(E))  # dE[k-1] = E[k] - E[k-1]
        ev = sorted(set(ev)); nev += len(ev)
        evs = np.array(ev) - 1
        for i in range(len(dE)):
            if len(evs) == 0: rest += dE[i]; continue
            j = np.argmin(np.abs(evs - i)); off = i - evs[j]
            if abs(off) <= K: acc[off + K] += dE[i]
            else: rest += dE[i]
    print(f"{arm:4s} runs {nrun} (Cl-O skipped {nskip}) undo rows {nev}: " + ' '.join(f'{o:+d}:{v:+.1f}' for o, v in zip(range(-K, K + 1), acc)) + f'  rest {rest:+.1f}')
