#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 17, 2026, RWP8 Q11; AI-generated, machine-tested only).
"""Q11: react events of the Cl-(H2O) cluster (r2SCAN-3c minimum ../_q0_orca/jobs/A2_min_clh2o/inp.xyz, charge -1).
No equilibrated start state exists for it, so (deviation from the NVE protocol of the water clusters) each run is NVT
csvr 10 fs at 800 K, 1 ps, dt 0.25 fs, from the minimum with fresh velocities (seeds 42-44), Q7 BASE flags, harmonic
spheric wall (Q7 rule: centroid radius + 2 A), topology_mode react, CURCUMA_REACT_EVENTLOG=1. Arms as q11_md.py.
usage: python3 q11_cluster.py --curcuma BIN [--arms offe,cce,hse,hscce] [--jobs 6] [--out DIR]
"""
import argparse, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q7'))
sys.path.insert(0, HERE)
from q7_md import BASE, read_xyz, wall_radius, write_xyz, run  # noqa: E402
from q11_md import q9_md  # noqa: E402  (ARMS of q11_md.py)

SRC = os.path.normpath(f'{HERE}/../../../_q0_orca/jobs/A2_min_clh2o/inp.xyz')


def job(a, arm, seed):
    extra, env = q9_md.ARMS[arm]
    wd = f'{a.out}/{arm}/clh2o_s{seed}'; os.makedirs(wd, exist_ok=True)
    atoms = read_xyz(SRC); write_xyz(f'{wd}/input.xyz', atoms, 'clh2o')
    argv = ['-md', 'input.xyz', *q9_md.base_with(extra), '-gfnff.topology_mode', 'react', '-temperature', '800', '-maxtime', '1000',
            '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '4',
            '-md.print_frequency', '10', '-md.wall_radius', str(wall_radius(atoms)), '-charge', '-1', '-seed', str(seed), '-md.no_restart']
    r = run(a.curcuma, wd, argv, env)
    r['arm'] = arm
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', required=True); ap.add_argument('--arms', default='offe,cce,hse,hscce')
    ap.add_argument('--jobs', type=int, default=6); ap.add_argument('--out', default=f'{HERE}/cluster')
    a = ap.parse_args(); a.curcuma = os.path.abspath(a.curcuma)
    jobs = [(a, arm, s) for arm in a.arms.split(',') for s in (42, 43, 44)]
    with ThreadPoolExecutor(a.jobs) as ex:
        for r in ex.map(lambda j: job(*j), jobs):
            print(r, flush=True)


if __name__ == '__main__':
    main()
