#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q53; derived from q49_orca.py; AI-generated, machine-run only, not reviewed).
"""Q53 ORCA jobs (1 core each, resumable; ORCA 6.1.0).
  q53_orca.py opt [--only a,b] [--jobs 4]      r2SCAN-3c Opt of the complexes -> runs_opt/<name>/, then geoms
  q53_orca.py geoms                            geoms/<name>_opt.xyz and <name>_s0..s8.xyz (B rigid along H...acceptor)
  q53_orca.py ref LEVEL [--only a,b] [--jobs 4] [--tags t1,t2]   counterpoise jobs ab/a/b; LEVEL = T (aug-cc-pVTZ) | D (aug-cc-pVDZ) | probe tags allowed
  q53_orca.py collect LEVEL                    -> q53_ref_LEVEL.json"""
import argparse, json, os, re, shutil, subprocess, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ORCA = '/opt/orca_6_1/orca'
MAXCORE = int(os.environ.get('Q0_MAXCORE_CC', '2800'))
KW = {'T': 'DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF',
      'D': 'DLPNO-CCSD(T) aug-cc-pVDZ aug-cc-pVDZ/C RIJCOSX AutoAux TightPNO TightSCF'}
OPT = 'r2SCAN-3c TightSCF Opt'
MINFREE = int(os.environ.get('Q53_MINFREE_GB', '30')) * 1024 ** 3
DONE = '****ORCA TERMINATED NORMALLY****'
SYS = json.load(open(f'{HERE}/systems.json'))
NAMES = list(SYS)
RS = [1.6 + 0.2 * k for k in range(9)]


def read_xyz(p):
    L = open(p).read().splitlines(); n = int(L[0].split()[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def write_xyz(p, sym, X, comment=''):
    open(p, 'w').write(f'{len(sym)}\n{comment}\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(sym, X)))


def run_job(d, text):
    os.makedirs(d, exist_ok=True)
    if os.path.exists(f'{d}/out.log') and DONE in open(f'{d}/out.log', errors='replace').read(): return d, 'done'
    while shutil.disk_usage(HERE).free < MINFREE: time.sleep(60)   # disk guard
    open(f'{d}/inp.inp', 'w').write(text); t0 = time.time()
    with open(f'{d}/out.log', 'w') as o: p = subprocess.run([ORCA, 'inp.inp'], cwd=d, stdout=o, stderr=subprocess.STDOUT)
    json.dump({'wall': time.time() - t0, 'rc': p.returncode}, open(f'{d}/wall.json', 'w'))
    for fn in os.listdir(d):
        if (fn.endswith(('.densities', '.tmp', '.ges', '.gbw', '.prop', '.cis', '.opt', '.engrad', '.hess', '.mdci')) or '.tmp' in fn) and not fn.endswith('xyz'): os.remove(f'{d}/{fn}')
    return d, f'rc {p.returncode} wall {time.time() - t0:.0f}'


def cp_text(level, sym, X, na, part):
    lines = []
    for i, (s, (x, y, z)) in enumerate(zip(sym, X)):
        ghost = (part == 'a' and i >= na) or (part == 'b' and i < na)
        lines.append(f'{s}{" :" if ghost else " "} {x:.8f} {y:.8f} {z:.8f}')
    return f'! {KW[level]}\n%maxcore {MAXCORE}\n* xyz 0 1\n' + '\n'.join(lines) + '\n*\n'


def parse(d):
    t = open(f'{d}/out.log', errors='replace').read()
    E = re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)', t); T1 = re.findall(r'T1 diagnostic\s*\.*\s*(-?\d+\.\d+)', t)
    w = json.load(open(f'{d}/wall.json'))['wall'] if os.path.exists(f'{d}/wall.json') else None
    return {'E': float(E[-1]) if E else None, 'T1': float(T1[-1]) if T1 else None, 'ok': DONE in t, 'wall': w}


def geom_list():
    g = []
    for n in NAMES: g += [(f'{n}_opt', f'{HERE}/geoms/{n}_opt.xyz')] + [(f'{n}_s{k}', f'{HERE}/geoms/{n}_s{k}.xyz') for k in range(9)]
    return g


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('level', nargs='?'); ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--only', default=''); ap.add_argument('--tags', default=''); ap.add_argument('--start', action='store_true')
    a = ap.parse_args(); names = a.only.split(',') if a.only else NAMES
    if a.cmd == 'opt':
        tasks = []
        for n in names:
            sym, X = read_xyz(f'{HERE}/start/{n}.xyz')
            txt = f'! {OPT}\n%maxcore {MAXCORE}\n* xyz 0 1\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(sym, X)) + '*\n'
            tasks.append((f'{HERE}/runs_opt/{n}', txt))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: run_job(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'optc':   # late decision 1: constrained optimum, H...acceptor frozen at 2.6 A, from the start geometry (free optimum was C-H...O or H...Cl > 3.0 A)
        tasks = []
        for n in names:
            sym, X = read_xyz(f'{HERE}/start/{n}.xyz'); s = SYS[n]; na = s['na']; N = len(sym)
            don = range(na, N) if s['donor'] == 'B' else range(na); acc = range(na) if s['donor'] == 'B' else range(na, N)
            ih, ix = min(((i, j) for i in don if sym[i] == 'H' for j in acc if sym[j] == s['acc']), key=lambda p: np.linalg.norm(X[p[0]] - X[p[1]]))
            txt = f'! {OPT}\n%geom MaxIter 300\n Constraints\n  {{ B {ih} {ix} 2.6 C }}\n end\nend\n%maxcore {MAXCORE}\n* xyz 0 1\n' + ''.join(f'{s_} {x:.8f} {y:.8f} {z:.8f}\n' for s_, (x, y, z) in zip(sym, X)) + '*\n'
            tasks.append((f'{HERE}/runs_opt_c/{n}', txt))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: run_job(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'optcont':   # continue an unconverged optimum (50 cycle limit hit) from its last geometry, MaxIter 300
        tasks = []
        for n in names:
            sym, X = read_xyz(f'{HERE}/runs_opt/{n}/inp.xyz')
            txt = f'! {OPT}\n%geom MaxIter 300 end\n%maxcore {MAXCORE}\n* xyz 0 1\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(sym, X)) + '*\n'
            tasks.append((f'{HERE}/runs_opt_cont/{n}', txt))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: run_job(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'geoms':
        os.makedirs(f'{HERE}/geoms', exist_ok=True)
        for n in names:
            d = f'{HERE}/runs_opt_c/{n}' if os.path.exists(f'{HERE}/runs_opt_c/{n}/inp.xyz') else f'{HERE}/runs_opt_cont/{n}' if os.path.exists(f'{HERE}/runs_opt_cont/{n}/inp.xyz') else f'{HERE}/runs_opt/{n}'
            if not os.path.exists(f'{d}/inp.xyz'): print('no optimum', n); continue
            sym, X = read_xyz(f'{d}/inp.xyz'); write_xyz(f'{HERE}/geoms/{n}_opt.xyz', sym, X, f'{n} r2SCAN-3c optimum')
            s = SYS[n]; na = s['na']; N = len(sym)
            # scan pair after the optimisation: nearest H of the donor fragment to an atom of the acceptor element in the other fragment
            don = range(na, N) if s['donor'] == 'B' else range(na)
            acc = range(na) if s['donor'] == 'B' else range(na, N)
            ih, ix = min(((i, j) for i in don if sym[i] == 'H' for j in acc if sym[j] == s['acc']), key=lambda p: np.linalg.norm(X[p[0]] - X[p[1]]))
            s['ih'], s['ix'] = ih, ix; u = X[ix] - X[ih]; r0 = np.linalg.norm(u); u /= r0
            sign = 1.0 if ix >= na else -1.0
            for k, r in enumerate(RS):
                Y = X.copy(); Y[na:] += sign * (r - r0) * u; write_xyz(f'{HERE}/geoms/{n}_s{k}.xyz', sym, Y, f'{n} scan H...acc = {r:.4f} (optimum {r0:.4f})')
            print(n, f'optimum H...acc {r0:.3f} (atoms {sym[ih]}{ih + 1}, {sym[ix]}{ix + 1})'); json.dump(SYS, open(f'{HERE}/systems.json', 'w'), indent=1)
    elif a.cmd == 'ref':
        tasks = []; gl = geom_list()
        if a.start: gl = [(f'{n}_start', f'{HERE}/start/{n}.xyz') for n in names]
        else: gl = [g for g in gl if g[0].rsplit('_', 1)[0] in names]
        if a.tags: gl = [g for g in gl if g[0] in a.tags.split(',')]
        for tag, p in gl:
            if not os.path.exists(p): continue
            sym, X = read_xyz(p); na = SYS[tag.rsplit('_', 1)[0]]['na']
            for part in ('ab', 'a', 'b'): tasks.append((f'{HERE}/runs_ref{a.level}/{tag}/{part}', cp_text(a.level, sym, X, na, part)))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: run_job(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'collect':
        out = {}
        for tag, p in geom_list():
            d = f'{HERE}/runs_ref{a.level}/{tag}'
            if all(os.path.exists(f'{d}/{x}/out.log') for x in ('ab', 'a', 'b')): out[tag] = {x: parse(f'{d}/{x}') for x in ('ab', 'a', 'b')}
        json.dump(out, open(f'{HERE}/q53_ref_{a.level}.json', 'w'), indent=1); print(len(out), 'geometries')


if __name__ == '__main__':
    main()
