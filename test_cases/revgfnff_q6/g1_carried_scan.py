#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q6 gate G1; AI-generated, machine-tested only).
"""Q6 G1: the A2 proton-transfer scans (7 systems, 110 r2SCAN-3c frames) with a react topology CARRIED from frame
to frame instead of a fresh single point per frame.

Method: `curcuma -sp path.xyz -batch true -batch_reuse_topology true` keeps ONE EnergyCalculator (one GFNFF instance,
react slots, transition windows, fading wells) and calls updateGeometry() + CalculateEnergy() per frame, which is the
call sequence of an MD run without the integrator. (`reuse_topology_check` acts in topology_mode auto only, not in
react.) Paths:
  fresh       every frame a new calculator (batch without reuse) = the F0.2 numbers
  fwd / bwd   carried along the 110 frames forward / backward, react scan every call (react_check_every 1)
  fineN_fwd/bwd  N-1 linearly interpolated geometries between neighbour frames (carried), energies read at the
              original frames; the largest neighbour step on the fine grid is reported too
  fwd_def     carried forward with the default scan cadence (every 5 calls or 0.25 Bohr), fine10 grid
Metric (as F0.2): difference curve E - E_ref after removing its mean; largest neighbour step and rms.

usage: python3 g1_carried_scan.py [--curcuma BIN] [--q0 DIR] [--out DIR] [--jobs 8]
"""
import argparse, json, os, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q2b_evb')
import a2_proton_transfer as A  # load_ref, SYSTEMS, REACT

K = A.K
VARS = {'b2_react': A.VARS['b2_react'], 'b2_csr_react': A.VARS['b2_csr_react']}


def write_path(fn, sym, frames):
    with open(fn, 'w') as f:
        for x in frames:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {a:.10f} {b:.10f} {c:.10f}\n' for s, (a, b, c) in zip(sym, x)))


def build_path(xyz, mode):
    """returns (frames, index of each original frame in the path)"""
    n = len(xyz); order = list(range(n)) if 'bwd' not in mode else list(range(n - 1, -1, -1))
    sub = 1
    if mode.startswith('fine'):
        sub = int(mode[4:].split('_')[0])
    elif mode == 'fwd_def':
        sub = 10
    frames, at = [], {}
    for j, k in enumerate(order):
        if j > 0:
            p = order[j - 1]
            for t in range(1, sub):
                frames.append(xyz[p] + (xyz[k] - xyz[p]) * t / sub)
        at[k] = len(frames); frames.append(xyz[k])
    return frames, [at[k] for k in range(n)]


def run(binary, args, sym, frames, chg, mode, log_prefix):
    d = tempfile.mkdtemp(prefix='g1_', dir=TMP)
    write_path(f'{d}/p.xyz', sym, frames)
    cmd = [binary, '-sp', 'p.xyz', *args, '-charge', str(chg), '-batch', 'true', '-batch_out', 'p.jsonl', '-no_bmt',
           '-threads', '1', '-verbosity', '0']
    if mode != 'fresh':
        cmd += ['-batch_reuse_topology', 'true']
    if mode not in ('fresh', 'fwd_def'):
        cmd += ['-gfnff.react_check_every', '1']
    env = dict(os.environ, CURCUMA_REACT_EVENTLOG='1')
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=3600, env=env)
    open(f'{log_prefix}.log', 'w').write(' '.join(cmd) + '\n' + p.stdout + p.stderr)
    E = [None] * len(frames); terms = [None] * len(frames)
    for line in open(f'{d}/p.jsonl'):
        r = json.loads(line); E[r['frame']] = r.get('energy_eh'); terms[r['frame']] = r.get('terms')
    events = [l for l in (p.stdout + p.stderr).splitlines() if 'REACT' in l.upper() and 'event' in l.lower()]
    return {'rc': p.returncode, 'E': E, 'n_event_lines': len(events)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', default=f'{REPO}/release_m/curcuma')
    ap.add_argument('--q0', default=os.path.normpath(f'{REPO}/../_q0_orca'))
    ap.add_argument('--out', default=f'{HERE}/g1')
    ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--modes', default='fresh,fwd,bwd,fine10_fwd,fine10_bwd,fwd_def')
    a = ap.parse_args()
    global TMP
    os.makedirs(f'{a.out}/logs', exist_ok=True); TMP = f'{a.out}/_tmp'; os.makedirs(TMP, exist_ok=True)
    ref = A.load_ref(a.q0)
    modes = a.modes.split(',')
    tasks = [(v, n, m) for v in VARS for n in ref for m in modes]

    def work(t):
        v, n, m = t; r = ref[n]
        frames, idx = build_path(r['xyz'], m)
        res = run(os.path.abspath(a.curcuma), VARS[v], r['sym'], frames, r['chg'], m, f'{a.out}/logs/{v}_{n}_{m}')
        return t, res, idx

    with ThreadPoolExecutor(a.jobs) as ex:
        out = list(ex.map(work, tasks))
    R = {}
    for (v, n, m), res, idx in out:
        r = ref[n]; Ef = res['E']
        o = {'rc': res['rc'], 'n_path': len(Ef), 'n_event_lines': res['n_event_lines']}
        if any(e is None for e in Ef):
            o['failed'] = [i for i, e in enumerate(Ef) if e is None]
        else:
            Ef = np.array(Ef) * K
            E = Ef[idx]; E = E - E.min(); diff = E - r['E']; diff -= diff.mean(); ds = np.abs(np.diff(diff))
            fine = np.abs(np.diff(Ef))
            o.update(max_diff_step=float(ds.max()), at=int(ds.argmax()), rms=float(np.sqrt((diff ** 2).mean())),
                     max_raw_step_path=float(fine.max()), at_path=int(fine.argmax()), E=E.tolist(), E_abs_kcal=Ef[idx].tolist(), E_path=(Ef - Ef.min()).tolist())
        R.setdefault(v, {}).setdefault(n, {})[m] = o
    json.dump(R, open(f'{a.out}/g1_results.json', 'w'), indent=1)
    L = ['G1: largest neighbour step of the difference curve (kcal/mol) / rms after offset; [max raw step on the path]']
    for v in R:
        L.append(f'== {v}')
        L.append(f'{"system":8s} ' + ' '.join(f'{m:>24s}' for m in modes))
        for n in ref:
            row = []
            for m in modes:
                x = R[v][n][m]
                row.append('FAILED rc=%d' % x['rc'] if 'failed' in x else f'{x["max_diff_step"]:6.2f}@{x["at"]:<2d}/{x["rms"]:5.2f} [{x["max_raw_step_path"]:6.2f}]')
            L.append(f'{n:8s} ' + ' '.join(f'{c:>24s}' for c in row))
        for m in modes:
            rr = [R[v][n][m]['rms'] for n in ref if 'rms' in R[v][n][m]]
            L.append(f'  median rms {m}: {np.median(rr):.2f} (n = {len(rr)})')
    t = '\n'.join(L); open(f'{a.out}/g1_tables.txt', 'w').write(t + '\n'); print(t)


if __name__ == '__main__':
    main()
