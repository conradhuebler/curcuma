#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q8; AI-generated, machine-tested only).
"""Q8 runner: where does the react-NVE energy loss of Q7 (docs/REV_GFNFF_Q7_HYSTERESIS_MD_2026-12-08.md, arm 2) come from?
Results in docs/REV_GFNFF_Q8_REACT_NVE_LOSS_2026-12-08.md.

Every arm = the Q7 react NVE run (same eq start states test_cases/revgfnff_q7/runs/eq/*, read only; same flags, dt 0.125
fs, 5 ps, csv row every 0.25 fs, 1 thread) for cl_w30 and h3o_w30, seeds 42-44 (n = 6), plus the arm's extra flags:

  E0     none (repeat of Q7: bitwise reproducible?)
  E0ev   none, with CURCUMA_REACT_EVENTLOG=1 (log only: per-event kind and term split REACT_EVT)
  E1     -gfnff.react_check_every 1
  E1x    -gfnff.react_check_every 5 (diagnostic, added before the runs: the revgfnff preset sets 1, see the doc)
  E2     -gfnff.react_frag_charge_ensemble false
  E3     E1 + E2
  E4a/b  -gfnff.rev_bo2_form 0.05 / 0.2      (formation threshold, PARAM default 0.1)
  E4c/d  -gfnff.rev_tr_begin 0.01 / 0.05     (undo threshold of an order-switch formation at s = 0, default 0.02)
  E5     -gfnff.hb_update_force_every 1 (diagnostic, defined AFTER the E0-E4 results: HB/XB lists rebuilt every call)
  C5     as E5 but -gfnff.topology_mode constant (its control; compare with the Q7 'const' arm)

Criterion (fixed before the runs): an arm explains the loss if its median drift <= 1/3 of the reference (Q7 react arm,
median over n = 6, recomputed from runs/nve of Q7 by q8_analyze.py).

usage: python3 q8_md.py --curcuma BIN [--jobs 8] [--arms E0,E1,...] [--out DIR]
"""
import argparse, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
Q7 = os.path.join(HERE, '..', 'revgfnff_q7')
sys.path.insert(0, Q7)
from q7_md import BASE, SYSTEMS, SEEDS, read_xyz, wall_radius, write_xyz  # noqa: E402

ARMS = {
    'E0': ([], None),
    'E0ev': ([], {'CURCUMA_REACT_EVENTLOG': '1'}),
    'E1': (['-gfnff.react_check_every', '1'], None),
    'E1x': (['-gfnff.react_check_every', '5'], None),
    'E2': (['-gfnff.react_frag_charge_ensemble', 'false'], None),
    'E3': (['-gfnff.react_check_every', '1', '-gfnff.react_frag_charge_ensemble', 'false'], None),
    'E4a': (['-gfnff.rev_bo2_form', '0.05'], None),
    'E4b': (['-gfnff.rev_bo2_form', '0.2'], None),
    'E4c': (['-gfnff.rev_tr_begin', '0.01'], None),
    'E4d': (['-gfnff.rev_tr_begin', '0.05'], None),
    'E5': (['-gfnff.hb_update_force_every', '1'], None),
    'C5': (['-gfnff.hb_update_force_every', '1'], None),
}
TOPO = {'C5': 'constant'}  # every other arm: react


def base_with(extra):
    """BASE of Q7 with the arm's flags; a flag already in BASE gets the arm's value (no duplicate key)."""
    b = list(BASE)
    ex = list(extra)
    for k in range(0, len(ex), 2):
        if ex[k] in b:
            b[b.index(ex[k]) + 1] = ex[k + 1]
            ex[k] = None
    return b + [x for k in range(0, len(ex), 2) if ex[k] is not None for x in ex[k:k + 2]]


def job(a, arm, sysn, seed):
    extra, env = ARMS[arm]
    eq = os.path.join(Q7, 'runs', 'eq', f'{sysn}_s{seed}')
    wd = f'{a.out}/{arm}/{sysn}_s{seed}'
    os.makedirs(wd, exist_ok=True)
    res_f = f'{wd}/result.json'
    if os.path.exists(res_f):
        return json.load(open(res_f))
    st = json.load(open(f'{eq}/input.snapshots/input.final.json'))
    st['MD']['thermostat'] = 'none'; st['MD']['MaxTime'] = 5000.0; st['MD']['currentStep'] = 0.0
    json.dump(st, open(f'{wd}/start.json', 'w'))
    atoms = read_xyz(f'{Q7}/structs/{sysn}.xyz')
    write_xyz(f'{wd}/input.xyz', atoms, sysn)  # run file only; geometry is replaced by the restart state
    argv = ['-md', 'input.xyz', *base_with(extra), '-gfnff.topology_mode', TOPO.get(arm, 'react'), '-md.restart_file', 'start.json',
            '-maxtime', '5000.0', '-md.time_step', '0.125', '-md.thermostat', 'none', '-md.dump_frequency', '8',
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
    ap.add_argument('--arms', default=','.join(ARMS))
    ap.add_argument('--out', default=f'{HERE}/runs')
    a = ap.parse_args(); a.curcuma = os.path.abspath(a.curcuma)
    jobs = [(a, arm, s, sd) for arm in a.arms.split(',') for s in SYSTEMS for sd in SEEDS]
    with ThreadPoolExecutor(a.jobs) as ex:
        for r in ex.map(lambda j: job(*j), jobs):
            print(r, flush=True)


if __name__ == '__main__':
    main()
