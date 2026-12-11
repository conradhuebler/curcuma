#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 18, 2026, RWP8 Q12; AI-generated, machine-tested only).
"""Q12: Cl...O contact distances of the Cl- hydration shell in react MD trajectories (every *.trj.xyz below the given
directories, Cl = first Cl atom): per run the shortest Cl...O per frame; reports the median of the per-frame minimum
and the share of frames with min r(Cl...O) below the plain entry 2.695 A (1.611 thr) and the pair-window entry 2.410 A
(1.611 x 0.895 thr), plus the overall minimum. usage: python3 q12_clo_dist.py DIR [DIR ...]
"""
import glob, os, sys
import numpy as np


def frames(fn):
    with open(fn) as f:
        while True:
            l = f.readline()
            if not l.strip():
                return
            n = int(l.split()[0]); f.readline()
            sym, x = [], []
            for _ in range(n):
                p = f.readline().split(); sym.append(p[0]); x.append([float(v) for v in p[1:4]])
            yield sym, np.array(x)


for d in sys.argv[1:]:
    for fn in sorted(glob.glob(f'{d}/**/*.trj.xyz', recursive=True)):
        m = []
        for sym, x in frames(fn):
            cl = sym.index('Cl'); o = [k for k, s in enumerate(sym) if s == 'O']
            m.append(np.linalg.norm(x[o] - x[cl], axis=1).min())
        m = np.array(m)
        if len(m):
            print(f'{os.path.relpath(fn)[:60]:60s} frames {len(m):5d} median min r {np.median(m):.3f} p5 {np.percentile(m, 5):.3f} '
                  f'< 2.695: {np.mean(m < 2.695):.3f} < 2.410: {np.mean(m < 2.410):.3f} min {m.min():.3f} A')
