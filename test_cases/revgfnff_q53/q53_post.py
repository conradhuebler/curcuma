#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q53; post hoc sensitivity, NOT part of the PREREG rules).
"""Well depth as the minimum of the grid values (no spline), DLPNO duplicate check, M4 with grid depth."""
import sys; sys.argv = ['x', 'T']
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open('q53_analyse.py').read())
import numpy as np
def gmin(n, f): r, v = curve(n, f); return float(v.min()), float(r[v.argmin()])
print('grid-minimum well depth (post hoc), O-H...Cl systems, error to DLPNO grid minimum')
for lab, g in (('as is', lambda m, f: (lambda t: em(t, m) - (1 - f) * em(t, m, 'E_HB'))),):
    for m in ('gfnff', 'revgfnff', 'gfn2'):
        for f in ((1.0,) if m == 'gfn2' else (1.0, 0.5, 0.3)):
            d = [gmin(n, g(m, f))[0] - gmin(n, er)[0] for n in oh]
            print(f'- {LAB[m]} f={f}: ' + ', '.join(f'{n} {x:+.2f}' for n, x in zip(oh, d)) + f'; mean {np.mean(d):+.2f}, mean|.| {np.mean(np.abs(d)):.2f} (n=3)')
print('DLPNO duplicate check (optimum geometry = scan point 2.6 A), E_int difference:')
for n in ('chcl3_oh2', 'ch2cl2_oh2', 'chcl3_chcl3', 'h2o_h2o'):
    b = 's5' if n != 'h2o_h2o' else 's2'; print(f'- {n}: {er(n + "_opt") - er(n + "_" + b):+.4f} kcal/mol' + ('' if n != 'h2o_h2o' else ' (opt 2.003 vs s2 2.0, geometries differ by 0.003 A)'))
tot = sum(ref[t][x]['wall'] for t in ref for x in ref[t]) / 3600; print(f'total ORCA wall (sum over 210 jobs, 1 core each): {tot:.1f} core-h; max T1 {max((ref[t][x]["T1"] or 0) for t in ref for x in ref[t]):.3f}')
