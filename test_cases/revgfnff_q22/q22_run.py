#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q22; AI-generated, machine-run only, not reviewed). Criteria: PREREG.md.
"""Model Hessians by central differences of analytic gradients (-sp -dump_gradient), per species, arm, geometry variant.
usage: python3 q22_run.py BIN --arm b2 --geom G1|G2 [--species a,b] [--jobs 2]  -> runs_<arm>_<geom>/<sp>/ (hess.npy, geom.xyz, info.json)"""
import argparse, json, os, subprocess, sys, shutil
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'revgfnff_q15'))
from q22_lib import *
from q15_models import REACT, B0, V1A
ARMS = {'gfnff': ['-method', 'gfnff'], 'b2': ['-method', 'revgfnff'], 'B0': REACT + B0, 'B0_V1a': REACT + B0 + V1A, 'gfn2': ['-method', 'gfn2']}
ANION = [s for s in ORDER if META[s]['charge'] == -1]
COMMON = ['-no_bmt', '-threads', '1', '-verbosity', '0', '-gfnff.cache_topology', 'false']

def xyz(fn, sym, X): open(fn, 'w').write(f'{len(sym)}\n\n' + ''.join(f'{s} {a:.12f} {b:.12f} {c:.12f}\n' for s, (a, b, c) in zip(sym, X)))
def sp_grad(b, flags, ch, sym, X, d, tag):
    os.makedirs(d, exist_ok=True); fn = f'{d}/{tag}.xyz'; xyz(fn, sym, X); g = f'{d}/{tag}.g'
    p = subprocess.run([b, '-sp', fn, *flags, '-charge', str(ch), *COMMON, '-dump_gradient', g], cwd=d, capture_output=True, text=True)
    t = open(g).read().split('\n'); E = float(t[1].split()[2]); G = np.array([float(x) for l in t if not l.startswith('#') for x in l.split()])
    os.remove(fn); os.remove(g); return E, G          # Eh, Eh/Angstrom flat

def fd_hessian(b, flags, ch, sym, X, d, h):
    n = len(sym); H = np.zeros((3 * n, 3 * n))
    for a in range(n):
        for c in range(3):
            Xp = X.copy(); Xp[a, c] += h; Xm = X.copy(); Xm[a, c] -= h
            H[3 * a + c] = (sp_grad(b, flags, ch, sym, Xp, d, 'p')[1] - sp_grad(b, flags, ch, sym, Xm, d, 'm')[1]) / (2 * h)
    asym = np.abs(H - H.T).max(); return 0.5 * (H + H.T), asym

def do(b, arm, geom, sp, outroot, hstep=None):
    d = f'{outroot}/{sp}'; os.makedirs(d, exist_ok=True)
    if os.path.exists(f'{d}/info.json'): return json.load(open(f'{d}/info.json'))
    H0, sym, m, X0, fr = read_hess(hess_path(sp)); ch = META[sp]['charge']; flags = ARMS[arm]; Xa = X0 * B2A; info = {'sp': sp, 'arm': arm, 'geom': geom}
    if geom == 'G2':
        xyz(f'{d}/start.xyz', sym, Xa)
        subprocess.run([b, '-opt', 'start.xyz', *flags, '-charge', str(ch), *COMMON, '-opt.optimizer', 'lbfgs', '-opt.gradient_threshold', '1e-6', '-opt.energy_threshold', '1e-8', '-opt.rmsd_threshold', '1e-6'],
                       cwd=d, capture_output=True, text=True)
        L = open(f'{d}/start.opt.xyz').read().split('\n'); n = int(L[0]); rows = [l.split() for l in L[2:2 + n]]
        assert [r[0] for r in rows] == sym; Xa = np.array([[float(v) for v in r[1:4]] for r in rows])
    E, G = sp_grad(b, flags, ch, sym, Xa, d, 'ref'); info['E'] = E; info['gmax'] = float(np.abs(G).max()); info['gnorm'] = float(np.linalg.norm(G))
    h = hstep or (0.01 if arm == 'gfn2' else 0.005); H, asym = fd_hessian(b, flags, ch, sym, Xa, d, h); info.update(h=h, asym=float(asym))
    np.save(f'{d}/hess.npy', H); xyz(f'{d}/geom.xyz', sym, Xa); json.dump(info, open(f'{d}/info.json', 'w'))
    for f in os.listdir(d):
        if f.endswith('.json') and f.startswith('start') or f.endswith('.bib'): pass
    return info

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arm', required=True); ap.add_argument('--geom', default='G1'); ap.add_argument('--species', default='')
    ap.add_argument('--jobs', type=int, default=2); ap.add_argument('--h', type=float, default=None); ap.add_argument('--root', default=None); a = ap.parse_args()
    b = os.path.abspath(a.curcuma); sps = a.species.split(',') if a.species else (ANION if a.arm == 'B0_V1a' else ORDER)
    root = os.path.abspath(a.root or f'{HERE}/runs_{a.arm}_{a.geom}'); os.makedirs(root, exist_ok=True)
    with ThreadPoolExecutor(min(a.jobs, 2)) as ex: res = list(ex.map(lambda s: do(b, a.arm, a.geom, s, root, a.h), sps))
    for r in res: print(r['sp'], f"E={r['E']:.8f} gmax={r['gmax']:.2e} asym={r['asym']:.1e}")
