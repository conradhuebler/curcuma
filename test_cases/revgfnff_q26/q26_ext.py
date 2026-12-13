#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q26; AI-generated). Late extension (named in the report): points r = 1.30, 1.35 A below the registered grid, for the kinetic reading only
# (model minimum lay on the grid edge 1.40 in 6/6 clusters of arm A). Same shift rule as q26_select.py, from the r = 1.40 frame.
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); F = json.load(open(f'{HERE}/q26_frames.json'))
for c, m in enumerate(F['clusters']):
    L = open(f'{HERE}/frames/c{c}_r1.40.xyz').read().splitlines(); n = int(L[0]); rows = [l.split() for l in L[2:2 + n]]
    X = np.array([[float(v) for v in r[1:]] for r in rows]); u = X[1] - X[0]; u /= np.linalg.norm(u)
    for r in (1.30, 1.35):
        Y = X.copy(); Y[m['moved']] += (r - 1.40) * u
        open(f'{HERE}/frames/c{c}_r{r:.2f}.xyz', 'w').write(f'{n}\nq26 c{c} ext r={r:.2f}\n' + ''.join(f'{r_[0]} {a:.8f} {b:.8f} {d:.8f}\n' for r_, (a, b, d) in zip(rows, Y)))
