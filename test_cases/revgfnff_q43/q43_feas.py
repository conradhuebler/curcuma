#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43 feasibility F1/F2; AI-generated, machine-run only, not reviewed).
"""F1 (mamide_w25 V1a 1000 K) and F2 (cl_w30 B0 2000 K) at dt 0.25 / 0.125 / 0.0625 fs, 0.5 ps, seeds 100-103, verbosity 2,
flags as Q24a / Q21 (q19_md.py, q19_nvt_clw.py). usage: python3 q43_feas.py [--jobs 4] [--repro]"""
import argparse, math, os, subprocess
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = f'{HERE}/curcuma_b2_copy'
BASE = ['-method', 'revgfnff', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true',
        '-gfnff.cache_topology', 'false', '-gfnff.disp_c6_fused', 'false', '-md.rev_dt_cap', '0', '-threads', '1', '-no_bmt',
        '-verbosity', '2', '-md.rattle_12', 'false', '-md.write_restart_frequency', '100000000', '-md.wall_type', 'spheric',
        '-md.wall_potential', 'harmonic', '-md.wall_temp', '3000']
B0 = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
      '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
V1A = ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']
SYS = {'mamide_w25': (-1, 1000, B0 + V1A), 'cl_w30': (-1, 2000, B0)}


def wall_radius(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0])
    at = [list(map(float, l.split()[1:4])) for l in L[2:2 + n]]
    c = [sum(a[k] for a in at) / n for k in range(3)]
    return round(max(math.dist(c, a) for a in at) + 2.0, 3)


def one(sysn, dt, seed, ps, tag):
    q, T, arm = SYS[sysn]
    wd = f'{HERE}/runs_{tag}/{sysn}_dt{dt}_s{seed}'; os.makedirs(wd, exist_ok=True)
    if os.path.exists(f'{wd}/rc'): return
    open(f'{wd}/input.xyz', 'w').write(open(f'{HERE}/{sysn}.xyz').read())
    a = [BIN, '-md', 'input.xyz', *BASE, *arm, '-gfnff.topology_mode', 'react', '-charge', str(q),
         '-md.wall_radius', str(wall_radius(f'{HERE}/{sysn}.xyz')), '-maxtime', str(ps * 1000), '-md.time_step', str(dt),
         '-md.thermostat', 'csvr', '-md.coupling', '10', '-temperature', str(T), '-seed', str(seed), '-md.dump_frequency', '40',
         '-md.print_frequency', '1']
    with open(f'{wd}/nvt.log', 'w') as lf:
        rc = subprocess.run(a, cwd=wd, stdout=lf, stderr=subprocess.STDOUT).returncode
    open(f'{wd}/rc', 'w').write(str(rc))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--jobs', type=int, default=4); ap.add_argument('--repro', action='store_true')
    a = ap.parse_args()
    if a.repro:
        jobs = [('mamide_w25', 0.25, 100, 2.0, 'repro')]
    else:
        jobs = [(s, dt, seed, 0.5, 'feas') for dt in (0.0625, 0.125, 0.25) for s in SYS for seed in (100, 101, 102, 103)]
    with ThreadPoolExecutor(a.jobs) as ex:
        list(ex.map(lambda j: one(*j), jobs))
