#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP8 Q9; AI-generated, machine-tested only).
"""Q9 runner: react NVE energy loss at undone formations (docs/REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md).

Every arm = the Q8 react NVE run (test_cases/revgfnff_q8/q8_md.py: same eq start states of Q7, read only; same flags,
5 ps unless --maxtime, csv row every 0.25 fs, 1 thread) for cl_w30 and h3o_w30, seeds 42-44, plus the arm's flags and
environment. NOTE: -md.time_step 0.125 is overridden by the restart file (dT 0.25): every run integrates at 0.25 fs.

  D0     Q8 E0 flags + CURCUMA_REACT_SURFJUMP=1 (diagnostic probe: surface change per call, Q9UNDO lines)
  D2     Q8 E2 flags (react_frag_charge_ensemble false) + CURCUMA_REACT_SURFJUMP=1
  F0     Q8 E0 flags + -gfnff.react_undo_energy_consistent true (the fix, acceptance arm A1-A3)
  F0d    F0 + CURCUMA_REACT_SURFJUMP=1 (diagnostic of the fix)
  F2/F2d F0 / F0d with react_frag_charge_ensemble false (the Q8 E2 arm with the fix)
  R0     Q8 E0 flags with the new binary, switch off (bitwise check against Q8 E0)
  W0/W2  Q8 E0/E2 flags + CURCUMA_REACT_WORKCHECK=1 (work mismatch per call; no extra evaluation, trajectory unchanged)
  P2     Q8 E2 flags + CURCUMA_REACT_SURFJUMP=2 (probe twice, only in the call after an undo) + WORKCHECK
  P3     as P2, plus the frozen-state path x_N-1 -> x_N in 8 segments (PATH lines)
  The following arms need the experiment binaries of Dec 8/9 (their environment switches were removed from the code):
  X2/X2d CURCUMA_Q9_RESOLVE: Phase-2 charges re-solved in the undo call (the fix's mechanism before it became a PARAM)
  K0d    CURCUMA_Q9_UNDO_KEEPHB: F0d with the returned corner's HB/XB lists and bond-HB data kept at the undo
  B0     CURCUMA_Q9_BONDDIFF: F0d plus the per-undo diff of the regenerated bond list against the returned corner
  V2     CURCUMA_REACT_REEVAL: second evaluation of every call at its own geometry (idempotent by the EEQ geometry cache)

usage: python3 q9_md.py --curcuma BIN [--jobs 8] [--arms D0,F0] [--out DIR] [--maxtime FS] [--systems cl_w30,h3o_w30]
       [--seeds 42,43,44]
"""
import argparse, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
Q8 = os.path.join(HERE, '..', 'revgfnff_q8')
Q7 = os.path.join(HERE, '..', 'revgfnff_q7')
sys.path.insert(0, Q7)
sys.path.insert(0, Q8)
from q7_md import SYSTEMS, SEEDS, read_xyz, wall_radius, write_xyz  # noqa: E402
from q8_md import base_with  # noqa: E402

SJ = {'CURCUMA_REACT_SURFJUMP': '1'}
FIX = ['-gfnff.react_undo_energy_consistent', 'true']
ARMS = {
    'D0': ([], SJ),
    'D2': (['-gfnff.react_frag_charge_ensemble', 'false'], SJ),
    'F0': (FIX, None),
    'F0d': (FIX, SJ),
    'F2': (FIX + ['-gfnff.react_frag_charge_ensemble', 'false'], None),
    'F2d': (FIX + ['-gfnff.react_frag_charge_ensemble', 'false'], SJ),
    'R0': ([], None),
    'W0': ([], {'CURCUMA_REACT_WORKCHECK': '1'}),
    'W2': (['-gfnff.react_frag_charge_ensemble', 'false'], {'CURCUMA_REACT_WORKCHECK': '1'}),
    'P2': (['-gfnff.react_frag_charge_ensemble', 'false'], {'CURCUMA_REACT_SURFJUMP': '2', 'CURCUMA_REACT_WORKCHECK': '1'}),
    'P3': (['-gfnff.react_frag_charge_ensemble', 'false'], {'CURCUMA_REACT_SURFJUMP': '3', 'CURCUMA_REACT_WORKCHECK': '1'}),
    'X2': (['-gfnff.react_frag_charge_ensemble', 'false'], {'CURCUMA_Q9_RESOLVE': '1', 'CURCUMA_REACT_WORKCHECK': '1'}),
    'X2d': (['-gfnff.react_frag_charge_ensemble', 'false'], {'CURCUMA_Q9_RESOLVE': '1', 'CURCUMA_REACT_SURFJUMP': '1'}),
    'K0d': (FIX, {'CURCUMA_Q9_UNDO_KEEPHB': '1', 'CURCUMA_REACT_SURFJUMP': '1'}),
    'B0': (FIX, {'CURCUMA_Q9_BONDDIFF': '1', 'CURCUMA_REACT_SURFJUMP': '1'}),
    'V2': (['-gfnff.react_frag_charge_ensemble', 'false'], {'CURCUMA_REACT_REEVAL': '1'}),
}


def job(a, arm, sysn, seed):
    extra, env = ARMS[arm]
    eq = os.path.join(Q7, 'runs', 'eq', f'{sysn}_s{seed}')
    wd = f'{a.out}/{arm}/{sysn}_s{seed}'
    os.makedirs(wd, exist_ok=True)
    res_f = f'{wd}/result.json'
    if os.path.exists(res_f):
        return json.load(open(res_f))
    st = json.load(open(f'{eq}/input.snapshots/input.final.json'))
    st['MD']['thermostat'] = 'none'; st['MD']['MaxTime'] = a.maxtime; st['MD']['currentStep'] = 0.0
    json.dump(st, open(f'{wd}/start.json', 'w'))
    atoms = read_xyz(f'{Q7}/structs/{sysn}.xyz')
    write_xyz(f'{wd}/input.xyz', atoms, sysn)
    argv = ['-md', 'input.xyz', *base_with(extra), '-gfnff.topology_mode', 'react', '-md.restart_file', 'start.json',
            '-maxtime', str(a.maxtime), '-md.time_step', '0.125', '-md.thermostat', 'none', '-md.dump_frequency', '8',
            '-md.print_frequency', '0.25', '-md.wall_radius', str(wall_radius(atoms)), '-charge', str(SYSTEMS[sysn])]
    open(f'{wd}/cmd.txt', 'w').write(' '.join(argv) + '\n')
    t0 = time.time()
    with open(f'{wd}/md.log', 'w') as lf:
        rc = subprocess.run([a.curcuma, *argv], cwd=wd, stdout=lf, stderr=subprocess.STDOUT,
                            env={**os.environ, **(env or {})}).returncode
    r = {'arm': arm, 'dir': wd, 'rc': rc, 'wall_s': round(time.time() - t0, 1)}
    json.dump(r, open(res_f, 'w'))
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', required=True)
    ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--arms', default='D0')
    ap.add_argument('--out', default=f'{HERE}/runs')
    ap.add_argument('--maxtime', type=float, default=5000.0)
    ap.add_argument('--systems', default=','.join(SYSTEMS))
    ap.add_argument('--seeds', default=','.join(map(str, SEEDS)))
    a = ap.parse_args(); a.curcuma = os.path.abspath(a.curcuma)
    jobs = [(a, arm, s, int(sd)) for arm in a.arms.split(',') for s in a.systems.split(',') for sd in a.seeds.split(',')]
    with ThreadPoolExecutor(a.jobs) as ex:
        for r in ex.map(lambda j: job(*j), jobs):
            print(r, flush=True)


if __name__ == '__main__':
    main()
