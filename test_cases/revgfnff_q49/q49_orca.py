#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q49; AI-generated, machine-run only, not reviewed).
"""Q49 ORCA jobs (1 core each, resumable, at most --jobs at a time; ORCA 6.1.0).
  q49_orca.py opt [--alt] [--jobs 8]      r2SCAN-3c Opt of the complexes (start/ or start_alt/ -> runs_opt/<name>/), then writes geoms/<name>.xyz
  q49_orca.py geoms                       scan geometries geoms/<name>_s0..s6.xyz from the optima (water rigid along A->H)
  q49_orca.py ref LEVEL [--only a,b] [--jobs 8]   counterpoise jobs (ab, a = A with ghost B, b = B with ghost A); LEVEL = T (aug-cc-pVTZ) | D (aug-cc-pVDZ) | S (HF def2-SVP, ghost test)
  q49_orca.py collect LEVEL               -> q49_ref_LEVEL.json (E, T1, wall)"""
import argparse, glob, json, os, re, shutil, subprocess, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ORCA = '/opt/orca_6_1/orca'
MAXCORE = int(os.environ.get('Q0_MAXCORE_CC', '2800'))
KW = {'T': 'DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF',
      'D': 'DLPNO-CCSD(T) aug-cc-pVDZ aug-cc-pVDZ/C RIJCOSX AutoAux TightPNO TightSCF',
      'S': 'HF def2-SVP TightSCF'}
OPT = 'r2SCAN-3c TightSCF Opt'
MINFREE = int(os.environ.get('Q49_MINFREE_GB', '30')) * 1024 ** 3
DONE = '****ORCA TERMINATED NORMALLY****'
NAMES = ['nh3', 'ch3nh2', 'me2nh', 'me3n', 'pyridine', 'aniline', 'h2o', 'ch3oh', 'me2o', 'formamide']
SCAN = ['nh3', 'me3n', 'pyridine', 'h2o']
RS = [1.6 + k / 6 for k in range(7)]
COST = {'aniline': 2800, 'me3n': 2100, 'pyridine': 2100, 'me2nh': 1100, 'me2o': 900, 'ch3nh2': 500, 'formamide': 500, 'ch3oh': 400, 'nh3': 170, 'h2o': 120}


def read_xyz(p):
    L = open(p).read().splitlines(); n = int(L[0].split()[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def write_xyz(p, sym, X, comment=''):
    open(p, 'w').write(f'{len(sym)}\n{comment}\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(sym, X)))


def acceptor_index(name):
    return int(open(f'{HERE}/start/{name}.xyz').read().splitlines()[1].split()[2]) - 1


def run_job(d, text, extra_clean=True):
    os.makedirs(d, exist_ok=True)
    if os.path.exists(f'{d}/out.log') and DONE in open(f'{d}/out.log', errors='replace').read(): return d, 'done'
    while shutil.disk_usage(HERE).free < MINFREE: time.sleep(60)   # disk guard (Dec 20, 2026: the 99 % full disk made 3 DLPNO jobs fail)
    open(f'{d}/inp.inp', 'w').write(text); t0 = time.time()
    with open(f'{d}/out.log', 'w') as o: p = subprocess.run([ORCA, 'inp.inp'], cwd=d, stdout=o, stderr=subprocess.STDOUT)
    json.dump({'wall': time.time() - t0, 'rc': p.returncode}, open(f'{d}/wall.json', 'w'))
    for fn in os.listdir(d):
        if fn.endswith(('.densities', '.tmp', '.ges', '.gbw', '.prop', '.cis', '.opt', '.engrad', '.hess')) or '.tmp' in fn:
            if not fn.endswith('xyz'): os.remove(f'{d}/{fn}')
    return d, f'rc {p.returncode} wall {time.time() - t0:.0f}'


def cp_text(level, sym, X, na, part):
    """part: ab | a | b ; first na atoms = A (acceptor molecule), rest = water (B)."""
    lines = []
    for i, (s, (x, y, z)) in enumerate(zip(sym, X)):
        ghost = (part == 'a' and i >= na) or (part == 'b' and i < na)
        lines.append(f'{s}{" :" if ghost else " "} {x:.8f} {y:.8f} {z:.8f}')
    return f'! {KW[level]}\n%maxcore {MAXCORE}\n* xyz 0 1\n' + '\n'.join(lines) + '\n*\n'


def parse(d):
    t = open(f'{d}/out.log', errors='replace').read()
    E = re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)', t); T1 = re.findall(r'T1 diagnostic\s*\.*\s*(-?\d+\.\d+)', t)
    w = json.load(open(f'{d}/wall.json'))['wall'] if os.path.exists(f'{d}/wall.json') else None
    return {'E': float(E[-1]) if E else None, 'T1': float(T1[-1]) if T1 else None, 'ok': DONE in t, 'wall': w, 'scf_not_conv': len(re.findall(r'SCF NOT CONVERGED', t))}


def geom_list():
    g = [(n, f'{HERE}/geoms/{n}.xyz') for n in NAMES]
    g += [(f'{n}_s{k}', f'{HERE}/geoms/{n}_s{k}.xyz') for n in SCAN for k in range(7)]
    return g


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('level', nargs='?'); ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--only', default=''); ap.add_argument('--alt', action='store_true')
    a = ap.parse_args()
    if a.cmd == 'opt':
        src = 'start_alt' if a.alt else 'start'; tasks = []
        names = a.only.split(',') if a.only else NAMES
        for n in names:
            sym, X = read_xyz(f'{HERE}/{src}/{n}.xyz')
            txt = f'! {OPT}\n%maxcore {MAXCORE}\n* xyz 0 1\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(sym, X)) + '*\n'
            tasks.append((f'{HERE}/runs_opt{"_alt" if a.alt else ""}/{n}', txt))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: run_job(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'geoms':
        os.makedirs(f'{HERE}/geoms', exist_ok=True)
        for n in NAMES:
            d = f'{HERE}/runs_opt/{n}'
            if not os.path.exists(f'{d}/inp.xyz'): print('no optimum', n); continue
            sym, X = read_xyz(f'{d}/inp.xyz'); write_xyz(f'{HERE}/geoms/{n}.xyz', sym, X, f'{n} r2SCAN-3c optimum')
            if n in SCAN:
                ia = acceptor_index(n); nw = len(sym) - 3; u = X[nw] - X[ia]; r0 = np.linalg.norm(u); u /= r0
                for k, r in enumerate(RS):
                    Y = X.copy(); Y[nw:] += (r - r0) * u; write_xyz(f'{HERE}/geoms/{n}_s{k}.xyz', sym, Y, f'{n} scan H...A = {r:.4f} (optimum {r0:.4f})')
            print(n, 'ok')
    elif a.cmd == 'ref':
        tasks = []
        gl = geom_list()
        if a.only: gl = [g for g in gl if g[0] in a.only.split(',')]
        gl.sort(key=lambda g: -COST[g[0].split('_s')[0]])
        for tag, p in gl:
            if not os.path.exists(p): continue
            sym, X = read_xyz(p); base = tag.split('_s')[0]; na = len(sym) - 3
            for part in ('ab', 'a', 'b'):
                tasks.append((f'{HERE}/runs_ref{a.level}/{tag}/{part}', cp_text(a.level, sym, X, na, part)))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: run_job(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'collect':
        out = {}
        for tag, p in geom_list():
            d = f'{HERE}/runs_ref{a.level}/{tag}'
            if all(os.path.exists(f'{d}/{x}/out.log') for x in ('ab', 'a', 'b')): out[tag] = {x: parse(f'{d}/{x}') for x in ('ab', 'a', 'b')}
        json.dump(out, open(f'{HERE}/q49_ref_{a.level}.json', 'w'), indent=1); print(len(out), 'geometries')


if __name__ == '__main__':
    main()
