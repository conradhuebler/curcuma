#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q26; AI-generated, machine-run only, not reviewed).
"""Q26 ORCA jobs (1 core each, resumable, at most --jobs at a time). Level R1 = DLPNO (as Q15), R2 = DFT line.
  python3 q26_orca.py run LEVEL [--jobs 8] [--only c0_r1.60,...]     LEVEL = R1 | R2
  python3 q26_orca.py collect LEVEL                                  -> q26_ref_LEVEL.json (E, T1, wall seconds)"""
import argparse, glob, json, os, re, subprocess, time
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
ORCA = '/opt/orca_6_1/orca'
MAXCORE = int(os.environ.get('Q0_MAXCORE_CC', '2800'))
KW = {'R1': 'DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF',
      'R2': 'wB97X-V def2-TZVPD RIJCOSX AutoAux TightSCF',
      'R2G': 'wB97X-V def2-TZVPD RIJCOSX AutoAux TightSCF'}
DONE = '****ORCA TERMINATED NORMALLY****'


def tag(p): return os.path.basename(p)[:-4]


def run(level, xyz):
    d = f'{HERE}/runs_{level}/{tag(xyz)}'; os.makedirs(d, exist_ok=True)
    if os.path.exists(f'{d}/out.log') and DONE in open(f'{d}/out.log', errors='replace').read(): return tag(xyz), 'done'
    L = open(xyz).read().splitlines(); n = int(L[0]); q = -1
    open(f'{d}/inp.inp', 'w').write(f'! {KW[level]}\n%maxcore {MAXCORE}\n* xyz {q} 1\n' + '\n'.join(L[2:2 + n]) + '\n*\n')
    t0 = time.time()
    with open(f'{d}/out.log', 'w') as o: p = subprocess.run([ORCA, 'inp.inp'], cwd=d, stdout=o, stderr=subprocess.STDOUT)
    json.dump({'wall': time.time() - t0, 'rc': p.returncode}, open(f'{d}/wall.json', 'w'))
    for fn in os.listdir(d):
        if fn.endswith(('.gbw', '.densities', '.tmp', '.ges', '.mdci.tmp')) or '.tmp' in fn: os.remove(f'{d}/{fn}')
    return tag(xyz), f'rc {p.returncode} wall {time.time() - t0:.0f}'


def parse(d):
    t = open(f'{d}/out.log', errors='replace').read()
    E = re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)', t); T1 = re.findall(r'T1 diagnostic\s*\.*\s*(-?\d+\.\d+)', t)
    w = json.load(open(f'{d}/wall.json'))['wall'] if os.path.exists(f'{d}/wall.json') else None
    return {'E': float(E[-1]) if E else None, 'T1': float(T1[-1]) if T1 else None, 'ok': DONE in t, 'wall': w,
            'scf_not_conv': len(re.findall(r'SCF NOT CONVERGED', t))}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('level'); ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--only', default='')
    a = ap.parse_args()
    files = sorted(glob.glob(f'{HERE}/frames/c*_r*.xyz'))
    if a.cmd == 'run':
        if a.only: files = [f for f in files if tag(f) in a.only.split(',')]
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda f: run(a.level, f), files): print(*r, flush=True)
    else:
        out = {tag(f): parse(f'{HERE}/runs_{a.level}/{tag(f)}') for f in files if os.path.exists(f'{HERE}/runs_{a.level}/{tag(f)}/out.log')}
        json.dump(out, open(f'{HERE}/q26_ref_{a.level}.json', 'w'), indent=1); print(len(out), 'points', sum(v['E'] is None for v in out.values()), 'without energy')


if __name__ == '__main__':
    main()
