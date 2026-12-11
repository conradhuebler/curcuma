#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP8 Q10; AI-generated, machine-tested only).
"""Time-step check of the react NVE drift that remains with react_corner_consistent + react_undo_energy_consistent
(arm C1 of q10_md.py): the same run with the restart file's MD dT set to DT (the restart dT overrides -md.time_step,
docs/REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md section 6), csv row every 0.25 fs as before. Integration error of a smooth
surface shrinks as dt^2 (velocity Verlet); a surface defect does not.
usage: python3 q10_dt.py --curcuma BIN --dt 0.125 [--arm C1] [--systems h3o_w30] [--seeds 42,43,44] [--jobs 3] [--maxtime FS]
"""
import argparse, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import q10_md  # noqa: E402,F401  (fills q9_md.ARMS)
import q9_md  # noqa: E402
from q9_md import Q7, SYSTEMS, read_xyz, wall_radius, write_xyz, base_with  # noqa: E402


def job(a, sysn, seed):
    extra, env = q9_md.ARMS[a.arm]
    eq = os.path.join(Q7, 'runs', 'eq', f'{sysn}_s{seed}')
    wd = f'{a.out}/{a.arm}_dt{a.dt}/{sysn}_s{seed}'
    os.makedirs(wd, exist_ok=True)
    st = json.load(open(f'{eq}/input.snapshots/input.final.json'))
    st['MD']['thermostat'] = 'none'; st['MD']['MaxTime'] = a.maxtime; st['MD']['currentStep'] = 0.0; st['MD']['dT'] = a.dt
    json.dump(st, open(f'{wd}/start.json', 'w'))
    atoms = read_xyz(f'{Q7}/structs/{sysn}.xyz')
    write_xyz(f'{wd}/input.xyz', atoms, sysn)
    argv = ['-md', 'input.xyz', *base_with(extra), '-gfnff.topology_mode', 'react', '-md.restart_file', 'start.json',
            '-maxtime', str(a.maxtime), '-md.time_step', str(a.dt), '-md.thermostat', 'none', '-md.dump_frequency', '8',
            '-md.print_frequency', '0.25', '-md.wall_radius', str(wall_radius(atoms)), '-charge', str(SYSTEMS[sysn])]
    t0 = time.time()
    with open(f'{wd}/md.log', 'w') as lf:
        rc = subprocess.run([a.curcuma, *argv], cwd=wd, stdout=lf, stderr=subprocess.STDOUT, env={**os.environ, **(env or {})}).returncode
    return {'dir': wd, 'rc': rc, 'wall_s': round(time.time() - t0, 1)}


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', required=True); ap.add_argument('--dt', type=float, required=True)
    ap.add_argument('--arm', default='C1'); ap.add_argument('--systems', default='h3o_w30'); ap.add_argument('--seeds', default='42,43,44')
    ap.add_argument('--jobs', type=int, default=3); ap.add_argument('--maxtime', type=float, default=5000.0)
    ap.add_argument('--out', default=f'{HERE}/runs_dt')
    a = ap.parse_args(); a.curcuma = os.path.abspath(a.curcuma)
    with ThreadPoolExecutor(a.jobs) as ex:
        for r in ex.map(lambda j: job(a, *j), [(s, int(x)) for s in a.systems.split(',') for x in a.seeds.split(',')]):
            print(r, flush=True)
