#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q15 part 1; AI-generated, machine-run only, not reviewed).
"""Q15 part 1 reference: rigid bond-stretch frames and ORCA 6.1.0 jobs (one core each, resumable).
  python3 q15_orca.py opt   [--jobs N]   r2SCAN-3c Opt Freq of the two vinyl species (geom/*_start.xyz -> runs_orca/opt_<sp>/)
  python3 q15_orca.py frames             write frames/<sp>.xyz (15 frames f = 0.90..1.60) from the r2SCAN-3c minima
  python3 q15_orca.py scan  [--jobs N]   DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO single point per frame (runs_orca/<sp>/fNN/)
  python3 q15_orca.py collect            parse energies + T1 into q15_ref.json
Species table SPECIES: name -> (charge, minimum geometry, bond atoms (0-based, i = site side, j = moved side))."""
import argparse, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = os.path.abspath(os.path.join(HERE, '..', '..', '..', '_q0_orca', 'jobs'))
ORCA = '/opt/orca_6_1/orca'
MAXCORE = int(os.environ.get('Q0_MAXCORE_CC', '2800'))
DLPNO = 'DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF'   # = Q0 X_dlpno_* (F1.4 protocol)
OPT = 'r2SCAN-3c TightSCF Opt Freq'
FS = [round(0.90 + 0.05 * k, 2) for k in range(15)]
SPECIES = {
    'ch3nh_m': (-1, f'{Q0}/A8b_CH3NH_m/inp.xyz', (4, 0)), 'ch3nh2': (0, f'{Q0}/A1n_mol_CH3NH2/inp.xyz', None),
    'ch3ph_m': (-1, f'{Q0}/A8b_CH3PH_m/inp.xyz', None), 'ch3ph2': (0, f'{Q0}/A1n_mol_CH3PH2/inp.xyz', None),
    'ch3o_m': (-1, f'{Q0}/A8_CH3O_m/inp.xyz', None), 'ch3oh': (0, f'{Q0}/A1_mol_CH3OH/inp.xyz', None),
    'ch3s_m': (-1, f'{Q0}/A8_CH3S_m/inp.xyz', None), 'ch3sh': (0, f'{Q0}/A1_mol_CH3SH/inp.xyz', None),
    'me2n_m': (-1, f'{Q0}/A9_Me2N/inp.xyz', None), 'me2nh': (0, f'{Q0}/A9_Me2NH/inp.xyz', None),
    'n2h3_m': (-1, f'{Q0}/H13_N2H3_A/inp.xyz', None), 'n2h4': (0, f'{Q0}/H13b_N2H3_HA/inp.xyz', None),
    'vinylamide_m': (-1, f'{HERE}/runs_orca/opt_vinylamide_m/inp.xyz', None), 'vinylamine': (0, f'{HERE}/runs_orca/opt_vinylamine/inp.xyz', None),
}
COV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.63, 'P': 1.11, 'S': 1.03}


def read_xyz(p):
    L = open(p).read().splitlines(); n = int(L[0].split()[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def bonds(sym, X):
    n = len(sym); B = [[] for _ in range(n)]
    for a in range(n):
        for b in range(a + 1, n):
            if np.linalg.norm(X[a] - X[b]) < 1.25 * (COV[sym[a]] + COV[sym[b]]):
                B[a].append(b); B[b].append(a)
    return B


def stretch_bond(name, sym, X):
    """site atom i = the heteroatom with fewest H ... chosen by rule: the anion site / acid site X (N, O, P, S) bonded to the moved
    heavy atom j; j = the C bonded to X (for N2H3-/N2H4 the other N; for Me2N(H) the first C; for vinyl the C bonded to N)."""
    B = bonds(sym, X)
    het = [a for a, s in enumerate(sym) if s in ('N', 'O', 'P', 'S')]
    if name.startswith('n2h'):
        n1, n2 = het
        # site side = the N with fewer H in the anion (NH-); in N2H4 both are NH2: take the first
        nh = lambda a: sum(1 for b in B[a] if sym[b] == 'H')
        i, j = (n1, n2) if nh(n1) <= nh(n2) else (n2, n1)
    else:
        i = het[0]; j = min(b for b in B[i] if sym[b] == 'C')
    # moved fragment = connected component of j after removing bond i-j
    seen = {j}; st = [j]
    while st:
        a = st.pop()
        for b in B[a]:
            if b != i and b not in seen and not (a == j and b == i):
                seen.add(b); st.append(b)
    assert i not in seen, (name, 'ring bond')
    return i, j, sorted(seen)


def frames(name):
    sym, X = read_xyz(SPECIES[name][1]); i, j, mv = stretch_bond(name, sym, X)
    u = X[j] - X[i]; re_ = np.linalg.norm(u); u /= re_; out = []
    for f in FS:
        Y = X.copy(); Y[mv] += (f - 1.0) * re_ * u; out.append(Y)
    return sym, out, i, j, mv, re_


def write_frames():
    os.makedirs(f'{HERE}/frames', exist_ok=True); meta = {}
    for name in SPECIES:
        sym, fr, i, j, mv, re_ = frames(name)
        with open(f'{HERE}/frames/{name}.xyz', 'w') as fh:
            for f, Y in zip(FS, fr):
                fh.write(f'{len(sym)}\nf={f:.2f} r={f * re_:.5f}\n' + ''.join(f'{s} {a:.10f} {b:.10f} {c:.10f}\n' for s, (a, b, c) in zip(sym, Y)))
        meta[name] = {'charge': SPECIES[name][0], 'i': i, 'j': j, 'moved': mv, 're': re_, 'sym_i': sym[i], 'sym_j': sym[j], 'natoms': len(sym)}
        print(f'{name:13s} q {SPECIES[name][0]:+d} bond {sym[i]}{i + 1}-{sym[j]}{j + 1} Re {re_:.4f} A moved {len(mv)} atoms')
    json.dump({'f': FS, 'species': meta}, open(f'{HERE}/frames/meta.json', 'w'), indent=1)


def run_orca(d, kw, charge, sym, Y):
    os.makedirs(d, exist_ok=True)
    if os.path.exists(f'{d}/out.log') and '****ORCA TERMINATED NORMALLY****' in open(f'{d}/out.log', errors='replace').read():
        return d, 'done'
    open(f'{d}/inp.inp', 'w').write(f'! {kw}\n%maxcore {MAXCORE}\n* xyz {charge} 1\n'
                                    + ''.join(f'{s} {a:.10f} {b:.10f} {c:.10f}\n' for s, (a, b, c) in zip(sym, Y)) + '*\n')
    with open(f'{d}/out.log', 'w') as o:
        p = subprocess.run([ORCA, 'inp.inp'], cwd=d, stdout=o, stderr=subprocess.STDOUT)
    for ext in ('gbw', 'densities', 'tmp'):
        for fn in os.listdir(d):
            if fn.endswith('.' + ext) and ext != 'gbw': os.remove(f'{d}/{fn}')
    return d, f'rc {p.returncode}'


def parse(d):
    t = open(f'{d}/out.log', errors='replace').read()
    E = re.findall(r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)', t); T1 = re.findall(r'T1 diagnostic\s*\.*\s*(-?\d+\.\d+)', t)
    return {'E': float(E[-1]) if E else None, 'T1': float(T1[-1]) if T1 else None, 'ok': '****ORCA TERMINATED NORMALLY****' in t,
            'scf_not_conv': len(re.findall(r'SCF NOT CONVERGED', t))}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('cmd'); ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--only', default='')
    a = ap.parse_args()
    if a.cmd == 'opt':
        tasks = []
        for nm, q in (('vinylamide_m', -1), ('vinylamine', 0)):
            sym, X = read_xyz(f'{HERE}/geom/{nm.replace("_m", "")}_start.xyz'); tasks.append((f'{HERE}/runs_orca/opt_{nm}', OPT, q, sym, X))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: run_orca(*t), tasks): print(*r)
    elif a.cmd == 'frames':
        write_frames()
    elif a.cmd == 'scan':
        meta = json.load(open(f'{HERE}/frames/meta.json')); tasks = []
        names = a.only.split(',') if a.only else list(SPECIES)
        # largest systems first, so the pool tail is short
        names.sort(key=lambda n: -meta['species'][n]['natoms'])
        for nm in names:
            sym, fr, *_ = frames(nm)
            for k, Y in enumerate(fr): tasks.append((f'{HERE}/runs_orca/{nm}/f{k:02d}', DLPNO, SPECIES[nm][0], sym, Y))
        with ThreadPoolExecutor(a.jobs) as ex:
            for r in ex.map(lambda t: run_orca(*t), tasks): print(*r, flush=True)
    elif a.cmd == 'collect':
        meta = json.load(open(f'{HERE}/frames/meta.json')); out = {'f': FS, 'method': DLPNO, 'species': {}}
        for nm in SPECIES:
            rs = [parse(f'{HERE}/runs_orca/{nm}/f{k:02d}') if os.path.exists(f'{HERE}/runs_orca/{nm}/f{k:02d}/out.log') else {'E': None}
                  for k in range(len(FS))]
            out['species'][nm] = {'E': [r['E'] for r in rs], 'T1': [r.get('T1') for r in rs], 'ok': [r.get('ok') for r in rs], **meta['species'][nm]}
            print(nm, sum(r['E'] is not None for r in rs), 'of', len(FS), 'T1 max', max([r.get('T1') or 0 for r in rs]))
        json.dump(out, open(f'{HERE}/q15_ref.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
