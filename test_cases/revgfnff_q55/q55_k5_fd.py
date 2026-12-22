#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 K5: finite-difference gate of the fully assembled surface with -gfnff.frag_charge_counterion true.
-dump_gradient (Eh/Angstrom) against central differences of -sp energies, h = 1e-4 A, 12 Cartesian components per structure
(the three of the first Cl plus nine seeded), arms gfnff and revgfnff. Structures: runs/structures.json keys + the K7 start.
usage: python3 q55_k5_fd.py --bin BIN [--jobs 8] [--off]      -> runs/k5_fd.json"""
import argparse, json, os, random
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

ap = argparse.ArgumentParser(); ap.add_argument('--bin', required=True); ap.add_argument('--jobs', type=int, default=8)
ap.add_argument('--off', action='store_true', help='control without the switch'); ap.add_argument('--h', type=float, default=1e-4)
a = ap.parse_args()
man = json.load(open(f'{L.RUNS}/structures.json'))
CASES = [('pair_Me2EtNHp_Clm', man['pair_Me2EtNHp_Clm']['file'], 0), ('hoC_cluster_L8', man['hoC_cluster_L8']['file'], 2),
         ('k7_start_h3o_cl_w30', f'{L.RUNS}/k7/start.xyz', 0)]
SW = [] if a.off else ['-gfnff.frag_charge_counterion', 'true']
ARMS = {'gfnff': ['-method', 'gfnff'] + SW, 'revgfnff': ['-method', 'revgfnff'] + SW}
D = f'{L.RUNS}/k5'; os.makedirs(D, exist_ok=True)
out = {}
for name, f, q in CASES:
    at, X = L.rxyz(f); rng = random.Random(5505)
    cl = at.index('Cl'); comps = [(cl, c) for c in range(3)]
    while len(comps) < 12:
        c = (rng.randrange(len(at)), rng.randrange(3))
        if c not in comps: comps.append(c)
    for arm, args in ARMS.items():
        g0 = L.sp(a.bin, f, q, args)
        jobs = []
        for n, (i, c) in enumerate(comps):
            for sgn in (+1, -1):
                Y = X.copy(); Y[i, c] += sgn * a.h
                p = f'{D}/{name}_{arm}_{n}_{"p" if sgn > 0 else "m"}.xyz'; L.wxyz(p, at, Y); jobs.append(p)
        with ThreadPoolExecutor(a.jobs) as ex: E = [r['E'] for r in ex.map(lambda p: L.sp(a.bin, p, q, args), jobs)]
        for p in jobs: os.remove(p)
        err = []
        for n, (i, c) in enumerate(comps):
            fd = (E[2 * n] - E[2 * n + 1]) / (2 * a.h); err.append(abs(g0['g'][i][c] - fd))
        out[f'{name}|{arm}'] = dict(max_err=max(err), err_cl=max(err[:3]), comps=comps, gmax=float(np.abs(np.array(g0['g'])).max()), E=g0['E'])
        print(f'{name:24s} {arm:9s} max |g - g_FD| {max(err):.3e} Eh/A (Cl components {max(err[:3]):.3e}), max |g| {out[f"{name}|{arm}"]["gmax"]:.3e}')
json.dump(dict(binary=a.bin, md5=L.md5(a.bin), switch=not a.off, h=a.h, res=out), open(f'{L.RUNS}/k5_fd{"_off" if a.off else ""}.json', 'w'), indent=1)
