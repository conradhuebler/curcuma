#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q25; POST HOC, not pre-registered): same 10 frames and rigid methyl shift as q25_scan.py at
# r = 1.30-1.50 A, to locate the minimum of the total and of the bond term per arm (the MD mean r(N-C) differs by about 0.05 A, PREREG grid starts at 1.50).
# usage: python3 q25_posthoc_min.py BIN > q25_posthoc_min.out
import json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q25_scan as S  # noqa: E402
K = 627.5094740631
b = os.path.abspath(sys.argv[1]); grid = [1.30, 1.35, 1.40, 1.45, 1.50]
meta = json.load(open(f'{HERE}/q25_scan.json'))['frames']; tasks = []
for m in meta:
    tr = f'{S.Q24}/mamide_w25_B0_s{m["seed"]}_nvt{m["T"]}/input.snapshots/input.trj.xyz'
    sym, X = list(S.frames(tr))[m['frame']]
    for r in grid:
        Y, _ = S.shifted(sym, X, r)
        for arm in S.ARMS: tasks.append((m['id'], r, arm, sym, Y))
with ThreadPoolExecutor(8) as ex: res = list(ex.map(lambda t: S.run(b, f'{t[0]}_r{t[1]:.2f}', t[2], t[3], t[4]), tasks))
E = {(t[0], t[1], t[2]): d for t, d in zip(tasks, res)}
print('post hoc; frame-mean E(r) - E(1.50 A), kcal/mol, n = 10 frames; total / bond term; fragment counts', sorted({d['nfrag'] for d in res}))
for arm in S.ARMS:
    for key in ('FINAL', 'Bond'):
        y = [np.mean([(E[(m['id'], r, arm)][key] - E[(m['id'], 1.5, arm)][key]) * K for m in meta]) for r in grid]
        c = np.polyfit(grid, y, 2); print(f'  {arm:3s} {key:6s} ' + ' '.join(f'{r:.2f}:{v:+7.2f}' for r, v in zip(grid, y)) + f'   parabola minimum {-c[1] / (2 * c[0]):.3f} A')
