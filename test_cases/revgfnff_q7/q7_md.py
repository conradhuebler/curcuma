#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q7; AI-generated, machine-tested only).
"""Q7 runner: does the history dependence of the carried react surface (docs/REV_GFNFF_Q6_BOND_DETECTION_2026-12-08.md)
pump energy in react MD? Analysis in q7_analyze.py; results in docs/REV_GFNFF_Q7_HYSTERESIS_MD_2026-12-08.md.

Protocol (Q5 A6 = docs/REV_GFNFF_EEQ_PHASE2_REG.md 3.2): revgfnff (preset b2) + topology_mode react +
react_frag_charge_ensemble + react_frag_proton_assign, cache_topology false, disp_c6_fused false, rev_dt_cap 0, 1 thread,
harmonic spheric wall (centroid radius + 2 A, wall_temp 3000), structures cl_w30 (charge -1) and h3o_w30 (+1).

  arm1  NVT csvr 10 fs, dt 0.25 fs, 2 ps, T in {600, 800, 1000} K, seeds 42-44; trajectory every step (Epot in the
        comment line) for the proton coordinate.
  eq    NVT 1 ps at 800 K (same flags as arm1, dump every 40 steps), seeds 42-44; its final state is the NVE start.
  nve   from the eq final state (restart file with thermostat none, MaxTime 5000 fs, currentStep 0): 5 ps NVE at dt
        0.125 fs, csv row every 0.25 fs, trajectory every 8 steps (1 fs); arm 'react' (as above) and control 'const'
        (-gfnff.topology_mode constant, everything else equal; 'static' is not a valid name and falls back to constant).

  arm1c as arm1 with -gfnff.topology_mode constant (control for the supplementary S2 metric, added after arm 1).

  dtscan  diagnostic (added after the main NVE runs): react NVE 5 ps at dt 0.0625 and 0.25 fs; event-log replay.

usage: python3 q7_md.py --curcuma BIN [--jobs 8] [--phase arm1,eq,nve,arm1c,dtscan] [--out DIR]
"""
import argparse, json, math, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
SYSTEMS = {'cl_w30': -1, 'h3o_w30': 1}
SEEDS = [42, 43, 44]
TEMPS = [600, 800, 1000]
BASE = ['-method', 'revgfnff', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true',
        '-gfnff.cache_topology', 'false', '-gfnff.disp_c6_fused', 'false', '-md.rev_dt_cap', '0', '-threads', '1', '-no_bmt',
        '-verbosity', '1', '-md.rattle_12', 'false', '-md.write_restart_frequency', '100000000', '-md.wall_type', 'spheric',
        '-md.wall_potential', 'harmonic', '-md.wall_temp', '3000']


def read_xyz(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0])
    return [(l.split()[0], *map(float, l.split()[1:4])) for l in L[2:2 + n]]


def wall_radius(atoms):
    c = [sum(a[k] for a in atoms) / len(atoms) for k in (1, 2, 3)]
    return round(max(math.dist(c, a[1:]) for a in atoms) + 2.0, 3)


def write_xyz(path, atoms, title):
    with open(path, 'w') as fh:
        fh.write(f'{len(atoms)}\n{title}\n' + ''.join(f'{s} {x:.12f} {y:.12f} {z:.12f}\n' for s, x, y, z in atoms))


def run(binary, wd, argv, env=None):
    res_f = f'{wd}/result.json'
    if os.path.exists(res_f):
        return json.load(open(res_f))
    t0 = time.time()
    open(f'{wd}/cmd.txt', 'w').write(' '.join(argv) + '\n')
    with open(f'{wd}/md.log', 'w') as lf:
        rc = subprocess.run([binary, *argv], cwd=wd, stdout=lf, stderr=subprocess.STDOUT,
                            env={**os.environ, **(env or {})}).returncode
    r = {'dir': wd, 'rc': rc, 'wall_s': round(time.time() - t0, 1)}
    json.dump(r, open(res_f, 'w'))
    return r


def job_arm1(a, sysn, T, seed):
    wd = f'{a.out}/arm1/{sysn}_T{T}_s{seed}'; os.makedirs(wd, exist_ok=True)
    atoms = read_xyz(f'{HERE}/structs/{sysn}.xyz'); write_xyz(f'{wd}/input.xyz', atoms, sysn)
    argv = ['-md', 'input.xyz', *BASE, '-gfnff.topology_mode', 'react', '-temperature', str(T), '-maxtime', '2000',
            '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '1',
            '-md.print_frequency', '10', '-md.wall_radius', str(wall_radius(atoms)), '-charge', str(SYSTEMS[sysn]),
            '-seed', str(seed), '-md.no_restart']
    return run(a.curcuma, wd, argv)


def job_arm1c(a, sysn, T, seed):
    """Control of arm 1 (added after the arm-1 runs, for the supplementary S2 metric): -gfnff.topology_mode constant."""
    wd = f'{a.out}/arm1c/{sysn}_T{T}_s{seed}'; os.makedirs(wd, exist_ok=True)
    atoms = read_xyz(f'{HERE}/structs/{sysn}.xyz'); write_xyz(f'{wd}/input.xyz', atoms, sysn)
    argv = ['-md', 'input.xyz', *BASE, '-gfnff.topology_mode', 'constant', '-temperature', str(T), '-maxtime', '2000',
            '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '1',
            '-md.print_frequency', '10', '-md.wall_radius', str(wall_radius(atoms)), '-charge', str(SYSTEMS[sysn]),
            '-seed', str(seed), '-md.no_restart']
    return run(a.curcuma, wd, argv)


def job_eq(a, sysn, seed):
    wd = f'{a.out}/eq/{sysn}_s{seed}'; os.makedirs(wd, exist_ok=True)
    atoms = read_xyz(f'{HERE}/structs/{sysn}.xyz'); write_xyz(f'{wd}/input.xyz', atoms, sysn)
    argv = ['-md', 'input.xyz', *BASE, '-gfnff.topology_mode', 'react', '-temperature', '800', '-maxtime', '1000',
            '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '40',
            '-md.print_frequency', '10', '-md.wall_radius', str(wall_radius(atoms)), '-charge', str(SYSTEMS[sysn]),
            '-seed', str(seed), '-md.no_restart']
    return run(a.curcuma, wd, argv)


def job_nve(a, sysn, seed, arm, dt=0.125, ps=5.0, tag='nve', dump=8, env=None):
    eq = f'{a.out}/eq/{sysn}_s{seed}'
    wd = f'{a.out}/{tag}/{sysn}_s{seed}_{arm}'; os.makedirs(wd, exist_ok=True)
    st = json.load(open(f'{eq}/input.snapshots/input.final.json'))
    st['MD']['thermostat'] = 'none'; st['MD']['MaxTime'] = ps * 1000.0; st['MD']['currentStep'] = 0.0
    json.dump(st, open(f'{wd}/start.json', 'w'))
    atoms = read_xyz(f'{HERE}/structs/{sysn}.xyz'); write_xyz(f'{wd}/input.xyz', atoms, sysn)  # geometry replaced by the restart
    topo = 'react' if arm == 'react' else 'constant'
    argv = ['-md', 'input.xyz', *BASE, '-gfnff.topology_mode', topo, '-md.restart_file', 'start.json', '-maxtime', str(ps * 1000.0),
            '-md.time_step', str(dt), '-md.thermostat', 'none', '-md.dump_frequency', str(dump), '-md.print_frequency', '0.125' if tag == 'nve_evlog' else '0.25',
            '-md.wall_radius', str(wall_radius(atoms)), '-charge', str(SYSTEMS[sysn])]
    return run(a.curcuma, wd, argv, env)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', required=True)
    ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--phase', default='arm1,eq,nve')
    ap.add_argument('--out', default=f'{HERE}/runs')
    a = ap.parse_args(); a.curcuma = os.path.abspath(a.curcuma)
    ph = a.phase.split(',')
    first = []
    if 'eq' in ph: first += [(job_eq, (a, s, sd)) for s in SYSTEMS for sd in SEEDS]
    if 'arm1c' in ph: first += [(job_arm1c, (a, s, T, sd)) for s in SYSTEMS for T in TEMPS for sd in SEEDS]
    if 'arm1' in ph: first += [(job_arm1, (a, s, T, sd)) for s in SYSTEMS for T in TEMPS for sd in SEEDS]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: j[0](*j[1]), first))
        for r in res: print(r, flush=True)
        if 'nve' in ph:
            # react NVE runs are the long ones: start them first
            nj = [(a, s, sd, arm) for arm in ('react', 'const') for s in SYSTEMS for sd in SEEDS]
            for r in ex.map(lambda j: job_nve(*j), nj): print(r, flush=True)
        if 'dtscan' in ph:
            # diagnostic added after the main NVE runs: react NVE, 5 ps, dt 0.25 and 0.0625 fs from the same eq states
            # (the 0.125 fs runs are the middle point), plus one replay of h3o_w30 s43 (dt 0.125, 1 ps,
            # every 0.125 fs a row) with CURCUMA_REACT_EVENTLOG=1 to place the Etot steps on react events
            nj = [(a, s, sd, 'react', dt, 5.0, f'nve_dt{dt}', 4) for dt in (0.0625, 0.25) for s in SYSTEMS for sd in SEEDS]
            nj.append((a, 'h3o_w30', 43, 'react', 0.125, 1.0, 'nve_evlog', 8, {'CURCUMA_REACT_EVENTLOG': '1'}))
            for r in ex.map(lambda j: job_nve(*j), nj): print(r, flush=True)


if __name__ == '__main__':
    main()
