#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q13 criterion C5; AI-generated, machine-run only, not reviewed).
"""C5: the relaxed GFN2 path NH3 + OH- -> NH2- + H2O in 6 waters of F1.25 (test_cases/revgfnff_q2b_evb/f125_scan.py, frames
f125_sp/scan/xtb/xtbscan.log, 37 frames), curcuma -sp -batch with the topology carried frame to frame (fwd, bwd:
-batch_reuse_topology true, react_check_every 1) and fresh, react flags of F1.25 + the Q13 arm flags (q13_md.ARMS).
Metric: largest neighbour step of E per arm and of dE = E_arm - E_B0 (kcal/mol) at the original frames.
C5 (fixed in the task): largest step of dE(BL - B0) <= 5 kcal/mol OR not larger than the largest step of B0 itself.
usage: python3 q13_scan.py BIN [--arms B0,V1a,BL] [--jobs 3] > q13_scan.out   (work dir runs_scan/, not for commit)
"""
import argparse, json, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q6'); sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q2b_evb'); sys.path.insert(0, HERE)
from g1_carried_scan import build_path, write_path  # noqa: E402
from f125_scan import read_frames, REACT  # noqa: E402
from q13_md import ARMS  # noqa: E402

K = 627.5094740631
WD = f'{HERE}/runs_scan'
MODES = ['fresh', 'fwd', 'bwd']


def run(binary, arm, sym, frames, mode):
    fr, idx = build_path(frames, mode)
    d = tempfile.mkdtemp(prefix=f'{arm}_{mode}_', dir=WD); write_path(f'{d}/p.xyz', sym, fr)
    cmd = [binary, '-sp', 'p.xyz', *REACT, *ARMS[arm], '-charge', '-1', '-batch', 'true', '-batch_out', 'p.jsonl', '-no_bmt',
           '-threads', '1', '-verbosity', '0']
    if mode != 'fresh': cmd += ['-batch_reuse_topology', 'true', '-gfnff.react_check_every', '1']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=7200)
    open(f'{d}/run.log', 'w').write(' '.join(cmd) + '\n' + p.stdout + p.stderr)
    E = [None] * len(fr)
    if os.path.exists(f'{d}/p.jsonl'):
        for line in open(f'{d}/p.jsonl'):
            r = json.loads(line); E[r['frame']] = r.get('energy_eh')
    return {'rc': p.returncode, 'E': E, 'idx': idx}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arms', default='B0,V1a,BL')
    ap.add_argument('--jobs', type=int, default=3); a = ap.parse_args(); b = os.path.abspath(a.curcuma)
    os.makedirs(WD, exist_ok=True)
    fr = read_frames(f'{REPO}/test_cases/revgfnff_q2b_evb/f125_sp/scan/xtb/xtbscan.log'); sym = fr[0][0]; X = [x for _, x in fr]
    arms = a.arms.split(',')
    tasks = [(arm, m) for arm in arms for m in MODES]
    with ThreadPoolExecutor(a.jobs) as ex: res = dict(zip(tasks, ex.map(lambda t: run(b, t[0], sym, X, t[1]), tasks)))
    print(f'binary {b}; {len(X)} frames; steps in kcal/mol at the original frames (frame index of the larger frame of the pair)')
    out = {}
    for (arm, m), r in res.items():
        if any(e is None for e in r['E']): print(arm, m, 'FAILED rc', r['rc']); continue
        E = np.array(r['E'])[r['idx']] * K; st = np.abs(np.diff(E))
        line = f'{arm:4s} {m:5s} rc {r["rc"]} maxstep E {st.max():8.2f} at {int(st.argmax()) + 1:2d}'
        if arm != 'B0' and not any(e is None for e in res[('B0', m)]['E']):
            dE = E - np.array(res[('B0', m)]['E'])[r['idx']] * K; sd = np.abs(np.diff(dE))
            line += f'  maxstep dE {sd.max():7.2f} at {int(sd.argmax()) + 1:2d}  dE {dE.min():+7.2f}..{dE.max():+7.2f}  frames dE != 0: {int((np.abs(dE) > 1e-6).sum())}'
            out[f'{arm}_{m}'] = {'max_step': float(st.max()), 'max_dstep': float(sd.max()), 'dE': dE.tolist()}
        else:
            out[f'{arm}_{m}'] = {'max_step': float(st.max())}
        print(line)
    json.dump(out, open(f'{HERE}/q13_scan.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
