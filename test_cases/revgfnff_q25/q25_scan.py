#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q25; AI-generated, machine-run only, not reviewed).
"""Q25 part (a)/(b): rigid N-C scan of 10 arm-A (B0) frames of Q24 with arms A, B (V1a), B' (V1a + bond_keep); term split per point.
Frame choice and scan as pre-registered in PREREG.md. Writes q25_scan.json (raw rows). usage: python3 q25_scan.py BIN [--jobs 8]"""
import argparse, json, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q19'))
from q19_analyse import frames  # noqa: E402
Q24 = os.path.join(HERE, '..', 'revgfnff_q24', 'runs_a')
WD = os.path.join(HERE, 'runs_scan')
PICK = [(800, s) for s in (100, 106, 112, 118, 124)] + [(1000, s) for s in (103, 109, 115, 121, 127)]
GRID = [round(1.50 + 0.05 * k, 2) for k in range(9)]
FLAGS = ['-method', 'revgfnff', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true',
         '-gfnff.cache_topology', 'false', '-gfnff.disp_c6_fused', 'false', '-threads', '1', '-no_bmt',
         '-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
         '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true',
         '-gfnff.topology_mode', 'react', '-charge', '-1', '-verbosity', '3']
V1A = ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']
ARMS = {'A': [], 'B': V1A, 'Bk': V1A + ['-gfnff.rev_anion_hyb_bond_keep', 'true']}
STRIP = re.compile(r'\x1b\[[0-9;]*m')
ROW = re.compile(r'^\[RESULT\]\s+([A-Za-z][A-Za-z0-9 ()\-]*?)\s+([-+]\d+\.\d{6,})\s', re.M)
TOT = re.compile(r'Final Energy: (-?\d+\.\d+) Eh')
ENS = re.compile(r'frag_charge_model ensemble: (\d+) fragments, .*?(\d+) variant\(s\)')


USED = set()


def pick_frame(T, seed):
    # PREREG: next seed (+1) until a frame is found; late detail: within 100-129, wrapping to 100, a seed used once is skipped
    for s in [100 + (seed - 100 + j) % 30 for j in range(30)]:
        if (T, s) in USED: continue
        tr = f'{Q24}/mamide_w25_B0_s{s}_nvt{T}/input.snapshots/input.trj.xyz'
        best = None
        for k, (sym, X) in enumerate(frames(tr)):
            if k < 100: continue
            r = float(np.linalg.norm(X[0] - X[1]))
            if 1.55 <= r <= 1.65 and (best is None or abs(r - 1.60) < abs(best[1] - 1.60)): best = (k, r, sym, X)
        if best: USED.add((T, s)); return s, best
    raise SystemExit(f'no frame for {T} {seed}')


def shifted(sym, X, r):
    u = X[1] - X[0]; u /= np.linalg.norm(u)
    move = [1] + [i for i, s in enumerate(sym) if s == 'H' and np.linalg.norm(X[i] - X[1]) < 1.25]
    d = (r - np.linalg.norm(X[1] - X[0])) * u; Y = X.copy(); Y[move] += d
    return Y, move


def parse(log):
    t = STRIP.sub('', open(log, errors='replace').read()); d = {}
    i = t.rfind('Energy Decomposition')
    if i >= 0:
        for m in ROW.finditer(t[i:]): d.setdefault(m.group(1).strip(), float(m.group(2)))
    e = TOT.findall(t); d['FINAL'] = float(e[-1]) if e else None
    m = ENS.findall(t); d['nfrag'], d['nvar'] = (int(m[-1][0]), int(m[-1][1])) if m else (None, None)
    return d


def run(binary, tag, arm, sym, Y):
    wd = f'{WD}/{tag}_{arm}'; os.makedirs(wd, exist_ok=True)
    if not os.path.exists(f'{wd}/out.log'):
        with open(f'{wd}/p.xyz', 'w') as f:
            f.write(f'{len(sym)}\n{tag}\n' + ''.join(f'{s} {x:.8f} {y:.8f} {z:.8f}\n' for s, (x, y, z) in zip(sym, Y)))
        with open(f'{wd}/out.log', 'w') as lf:
            subprocess.run([binary, '-sp', 'p.xyz', *FLAGS, *ARMS[arm]], cwd=wd, stdout=lf, stderr=subprocess.STDOUT)
    return parse(f'{wd}/out.log')


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--jobs', type=int, default=8)
    a = ap.parse_args(); b = os.path.abspath(a.curcuma); os.makedirs(WD, exist_ok=True)
    meta, tasks = [], []
    for T, s0 in PICK:
        s, (k, r0, sym, X) = pick_frame(T, s0)
        nhn = int(sum(1 for i, x in enumerate(sym) if x == 'H' and np.linalg.norm(X[i] - X[0]) < 2.2 and np.linalg.norm(X[i] - X[1]) >= 1.25))
        fid = f'T{T}_s{s}_f{k}'; meta.append({'id': fid, 'T': T, 'seed': s, 'frame': k, 'r0': r0, 'n_HN': nhn})
        for r in GRID:
            Y, mv = shifted(sym, X, r)
            for arm in ARMS: tasks.append((fid, r, arm, sym, Y))
        meta[-1]['moved'] = mv
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda t: run(b, f'{t[0]}_r{t[1]:.2f}', t[2], t[3], t[4]), tasks))
    rows = [{'id': t[0], 'r': t[1], 'arm': t[2], **d} for t, d in zip(tasks, res)]
    json.dump({'frames': meta, 'rows': rows}, open(f'{HERE}/q25_scan.json', 'w'), indent=1)
    for m in meta: print(m)
    print(len(rows), 'points;', sum(1 for r in rows if r['FINAL'] is None), 'without energy')


if __name__ == '__main__':
    main()
