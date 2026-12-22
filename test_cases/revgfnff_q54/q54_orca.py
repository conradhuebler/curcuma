#!/usr/bin/env python3
# Claude Generated (Dec 2026, RWP-Q Q54; AI-generated, machine-run only, not reviewed). ORCA driver (reuses q49_orca), at most --jobs (default 4) jobs at once.
#  q54_orca.py opt [--alt] [--only a,b]   r2SCAN-3c Opt -> runs_opt[_alt]/<name>
#  q54_orca.py check [--alt]              acceptance rule of PREREG
#  q54_orca.py geoms [--alt-for a,b]      geoms/<name>.xyz from the optima
#  q54_orca.py ref [--only a,b]           CP-DLPNO-CCSD(T)/aug-cc-pVTZ jobs, largest first;  collect -> q54_ref_T.json
import argparse, json, os, sys, numpy as np
from concurrent.futures import ThreadPoolExecutor
from q54_common import *
def acc_index(n, src='start'): return int(open(f'{HERE}/{src}/{n}.xyz').read().splitlines()[1].split()[2]) - 1
def check(src):
    res = {}
    for n in NAMES:
        p = f'{HERE}/runs_opt{"_alt" if src == "start_alt" else ""}/{n}/inp.xyz'
        if not os.path.exists(p): print(n, 'missing'); continue
        sym, X = Q.read_xyz(p); ia = acc_index(n, 'start'); nw = len(sym) - 3; hs = [nw, nw + 2]
        dA = [np.linalg.norm(X[h] - X[ia]) for h in hs]; hb = hs[int(np.argmin(dA))]
        others = sorted((np.linalg.norm(X[hb] - X[i]), sym[i], i) for i in range(nw) if sym[i] != 'H' and i != ia)
        other = min(min(np.linalg.norm(X[h] - X[i]) for i in range(nw) if sym[i] != 'H' and i != ia) for h in hs)
        ok = min(dA) < 2.3 and other > 2.6
        print(f'{n:22s} H...N {min(dA):.3f} closest water H to other heavy atom {other:.2f} ({others[0][1]}{others[0][2]+1} {others[0][0]:.2f} from the bound H)  {"ACCEPT" if ok else "REJECT"}')
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('--jobs', type=int, default=4); ap.add_argument('--only', default=''); ap.add_argument('--alt', action='store_true')
    ap.add_argument('--alt-for', default=''); a = ap.parse_args(); names = a.only.split(',') if a.only else NAMES
    if a.cmd == 'opt':
        src = 'start_alt' if a.alt else 'start'; tasks = []
        for n in names:
            sym, X = Q.read_xyz(f'{HERE}/{src}/{n}.xyz')
            txt = f'! {Q.OPT}\n%maxcore {Q.MAXCORE}\n* xyz 0 1\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(sym, X)) + '*\n'
            tasks.append((f'{HERE}/runs_opt{"_alt" if a.alt else ""}/{n}', txt))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: Q.run_job(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'check': check('start_alt' if a.alt else 'start')
    elif a.cmd == 'geoms':
        os.makedirs(f'{HERE}/geoms', exist_ok=True); alt = a.alt_for.split(',') if a.alt_for else []
        for n in NAMES:
            p = f'{HERE}/runs_opt{"_alt" if n in alt else ""}/{n}/inp.xyz'
            if not os.path.exists(p): print('no optimum', n); continue
            sym, X = Q.read_xyz(p); Q.write_xyz(f'{HERE}/geoms/{n}.xyz', sym, X, f'{n} r2SCAN-3c optimum ({"tilted start" if n in alt else "start"})'); print(n, 'ok')
    elif a.cmd == 'ref':
        gl = [(n, geom(n)) for n in names if os.path.exists(geom(n))]; tasks = []
        order = lambda n: -len(Q.read_xyz(geom(n))[0]) * (2 if CLASS[n] in ('conj', 'arom') else 1)
        for n, p in sorted(gl, key=lambda g: order(g[0])):
            sym, X = Q.read_xyz(p); na = len(sym) - 3
            for part in ('ab', 'a', 'b'): tasks.append((f'{HERE}/runs_refT/{n}/{part}', Q.cp_text('T', sym, X, na, part)))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: Q.run_job(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'collect':
        out = {}
        for n in NAMES:
            d = f'{HERE}/runs_refT/{n}'
            if all(os.path.exists(f'{d}/{x}/out.log') for x in ('ab', 'a', 'b')): out[n] = {x: Q.parse(f'{d}/{x}') for x in ('ab', 'a', 'b')}
        json.dump(out, open(f'{HERE}/q54_ref_T.json', 'w'), indent=1); print(len(out), 'complexes')
if __name__ == '__main__': main()
