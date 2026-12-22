#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 K4: coupling of two neighbouring protonations, w = E(11) - E(10) - E(01) + E(00), on the 6 frozen stage-A dimers of
task K of the new-force-field session (geometry = GFN2/ALPB minimum of pattern 11, N-H protons deleted; read only, copied
to runs/k4). GFN2/ALPB reference: results/nachtrag1_sp.json (patterns 00, 01, 10) and results/sp.json (pattern 11) of that campaign (not recomputed here).
usage: python3 q55_k4.py --bin BIN --tag TAG --arm NAME -- <curcuma args of the arm>     -> runs/k4_<TAG>_<NAME>.json"""
import argparse, json, os, shutil, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

K = '/home/conrad/src/curcuma_branches/newff/curcuma/test_cases/new_ff/ff_stage2_coupling'
CONFS = [f'L2_{p}_s{s}' for p in ('0', 'half', 'full') for s in (0, 1)]
PATS = ('00', '01', '10', '11')
argv = sys.argv[1:]; extra = argv[argv.index('--') + 1:] if '--' in argv else []
ap = argparse.ArgumentParser(); ap.add_argument('--bin', default=L.REF); ap.add_argument('--tag', required=True); ap.add_argument('--arm', required=True)
ap.add_argument('--jobs', type=int, default=6)
a = ap.parse_args(argv[:argv.index('--')] if '--' in argv else argv)
D = f'{L.RUNS}/k4'; os.makedirs(D, exist_ok=True)
jobs = []
for c in CONFS:
    for p in PATS:
        src = f'{K}/structures/opt/D_{c}_p11.xyz' if p == '11' else f'{K}/structures/vertical/V_{c}_p{p}.xyz'
        dst = f'{D}/{c}_p{p}.xyz'
        if not os.path.exists(dst): shutil.copy(src, dst)
        jobs.append((c, p, dst))
with ThreadPoolExecutor(a.jobs) as ex:
    res = list(ex.map(lambda j: L.sp(os.path.abspath(a.bin), j[2], j[1].count('1'), extra), jobs))
E = {(c, p): r['E'] for (c, p, _), r in zip(jobs, res)}
ref = json.load(open(f'{K}/results/nachtrag1_sp.json'))
ref11 = json.load(open(f'{K}/results/sp.json'))   # pattern 11 = the optimised GFN2/ALPB structure of the registered run
out = dict(binary=a.bin, md5=L.md5(a.bin), args=extra, w={}, w_gfn2={}, side={})
for (c, p, f), r in zip(jobs, res):
    if p == '11' and r.get('q'):
        at, X = L.rxyz(f); q = np.array(r['q'])
        out['side'][c] = [round(float(q[s].sum()), 4) for s, pr in L.side_chains(at, X) if pr]
for c in CONFS:
    if any(E[(c, p)] is None for p in PATS): out['w'][c] = None; continue
    out['w'][c] = (E[(c, '11')] - E[(c, '10')] - E[(c, '01')] + E[(c, '00')]) * L.EH2KCAL
    g = {p: (ref11.get(f'gfn2_alpb|D_{c}_p11', {}) if p == '11' else ref.get(f'gfn2_alpb|V_{c}_p{p}', {})).get('E') for p in PATS}
    out['w_gfn2'][c] = (g['11'] - g['10'] - g['01'] + g['00']) * L.EH2KCAL if all(v is not None for v in g.values()) else None
w = np.array([v for v in out['w'].values() if v is not None]); wg = np.array([out['w_gfn2'][c] for c in CONFS if out['w_gfn2'][c] is not None])
print(a.arm, 'w', np.round(w, 2), 'mean %.2f SD %.2f n %d' % (w.mean(), w.std(ddof=1), len(w)))
print('GFN2 w', np.round(wg, 2), 'mean %.2f' % wg.mean() if len(wg) else 'missing', '| side chains (11):', out['side'])
if len(wg) == len(w): print('|w - w_GFN2| per dimer', np.round(np.abs(w - wg), 2), 'max %.2f' % np.abs(w - wg).max(), 'mean diff %.2f' % (w - wg).mean())
json.dump(out, open(f'{L.RUNS}/k4_{a.tag}_{a.arm}.json', 'w'), indent=1)
