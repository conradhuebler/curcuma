#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP8 Q12b; AI-generated, machine-tested only).
"""Q12b: fluoride in water (F- + 25 H2O), react NVE at 800 K, does F...H 'formation' start in the shell?

Structure (constructed, procedure of test_cases/revgfnff_q2b_evb/f122_build.py for hydroxide-water30): cl_w30 of Q7 with
Cl -> F at the same place; of the 30 waters the 25 whose O is nearest to F are kept (the 5 outermost dropped; choice made
here, named in the doc). Charge -1, 76 atoms. Not optimised.
Phases (Q7 protocol, q7_md.BASE flags: revgfnff b2, react, frag ensemble + proton assignment, cache off, disp_c6_fused
false, rev_dt_cap 0, 1 thread, harmonic spheric wall centroid radius + 2 A):
  eq   NVT csvr 10 fs, 800 K, 1 ps, dt 0.25 fs, seeds 42-44, arm off (no Q12 switch): the common start states
  nve  from the eq final state (restart, thermostat none), 1 ps, dt 0.25 fs, csv every 0.25 fs, CURCUMA_REACT_EVENTLOG=1;
       arms off and WSccue (react_contact_window_pair + skip F-H + react_corner_consistent + react_undo_energy_consistent)
Analysis: per run the master-instance F-H begin_form events (all / at r > 1.4 A; r = r/thr of the log x thr, thr = the
plain threshold of q12_events.thr), undone / kept formations, drift (linear fit of Etot, kcal/mol/ps, q8_analyze).
Each run is meant to be started in its own memory scope:
  systemd-run --user --scope -p MemoryMax=16G python3 q12b_fh2o.py --curcuma BIN --phase nve --arm off --seed 42
usage: python3 q12b_fh2o.py --curcuma BIN --phase build|eq|nve|analyse [--arm off|WSccue] [--seed 42] [--out DIR]
"""
import argparse, json, os, re, statistics, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TC = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(TC, 'revgfnff_q7'))
sys.path.insert(0, os.path.join(TC, 'revgfnff_q8'))
sys.path.insert(0, HERE)
from q7_md import BASE, read_xyz, wall_radius, write_xyz, run  # noqa: E402
from q8_analyze import run_metrics  # noqa: E402
import q12_events as QE  # noqa: E402

ARMS = {'off': [], 'WS': ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H']}
ARMS['WSccue'] = ARMS['WS'] + ['-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
SEEDS = [42, 43, 44]


def build(out):
    cw = read_xyz(f'{TC}/revgfnff_q7/structs/cl_w30.xyz')
    ic = [k for k, a in enumerate(cw) if a[0] == 'Cl'][0]
    f = ('F', *cw[ic][1:])
    wat = [a for k, a in enumerate(cw) if k != ic]
    mol = [wat[3 * k:3 * k + 3] for k in range(len(wat) // 3)]
    assert all(m[0][0] == 'O' for m in mol), 'cl_w30 water order O H H expected'
    d = [np.linalg.norm(np.array(m[0][1:]) - np.array(f[1:])) for m in mol]
    keep = sorted(np.argsort(d)[:25])
    atoms = [f] + [x for k in keep for x in mol[k]]
    os.makedirs(out, exist_ok=True)
    write_xyz(f'{out}/f_w25.xyz', atoms, 'F- + 25 H2O from cl_w30 (Cl -> F, 25 waters nearest by O), q12b_fh2o.py')
    X = np.array([a[1:] for a in atoms])
    dm = min(np.linalg.norm(X[i] - X[k]) for i in range(len(X)) for k in range(i))
    fh = min(np.linalg.norm(X[0] - X[k]) for k in range(len(X)) if atoms[k][0] == 'H')
    print(f'f_w25: {len(atoms)} atoms, min distance {dm:.3f} A, shortest F...H {fh:.3f} A, wall radius {wall_radius(atoms)}')


def eq(a, seed):
    atoms = read_xyz(f'{a.out}/f_w25.xyz')
    wd = f'{a.out}/eq/f_w25_s{seed}'; os.makedirs(wd, exist_ok=True); write_xyz(f'{wd}/input.xyz', atoms, 'f_w25')
    argv = ['-md', 'input.xyz', *BASE, '-gfnff.topology_mode', 'react', '-temperature', '800', '-maxtime', '1000',
            '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '40',
            '-md.print_frequency', '10', '-md.wall_radius', str(wall_radius(atoms)), '-charge', '-1', '-seed', str(seed),
            '-md.no_restart']
    print(run(a.curcuma, wd, argv))


def nve(a, arm, seed):
    eqd = f'{a.out}/eq/f_w25_s{seed}'
    wd = f'{a.out}/nve/{arm}/f_w25_s{seed}'; os.makedirs(wd, exist_ok=True)
    st = json.load(open(f'{eqd}/input.snapshots/input.final.json'))
    st['MD']['thermostat'] = 'none'; st['MD']['MaxTime'] = 1000.0; st['MD']['currentStep'] = 0.0
    json.dump(st, open(f'{wd}/start.json', 'w'))
    atoms = read_xyz(f'{a.out}/f_w25.xyz'); write_xyz(f'{wd}/input.xyz', atoms, 'f_w25')
    argv = ['-md', 'input.xyz', *BASE, *ARMS[arm], '-gfnff.topology_mode', 'react', '-md.restart_file', 'start.json',
            '-maxtime', '1000.0', '-md.time_step', '0.25', '-md.thermostat', 'none', '-md.dump_frequency', '4',
            '-md.print_frequency', '0.25', '-md.wall_radius', str(wall_radius(atoms)), '-charge', '-1']
    print(run(a.curcuma, wd, argv, {'CURCUMA_REACT_EVENTLOG': '1'}))


def analyse(a):
    for arm in ARMS:
        rows = []
        for seed in SEEDS:
            wd = f'{a.out}/nve/{arm}/f_w25_s{seed}'
            if not os.path.exists(f'{wd}/result.json'):
                continue
            m = run_metrics(wd); ev = QE.analyse(wd)
            fh = ev['r'].get('F-H', [])
            rows.append((seed, ev['dt'], m['drift'], m['dEtot'], m['t_end_fs'], len(fh), sum(1 for x in fh if x > 1.4),
                         ev['c'][('undone', 'F-H')], ev['c']['form_kept'], ev['c']['begin_form']))
            print(f'{arm:7s} s{seed} dt {ev["dt"]} t_end {m["t_end_fs"]:.1f} fs drift {m["drift"]:+.2f} kcal/mol/ps dEtot '
                  f'{m["dEtot"]:+.2f}; F-H begins {len(fh)} (r > 1.4 A: {rows[-1][6]}, r ' +
                  (f'{min(fh):.3f}-{max(fh):.3f}' if fh else '-') + f'), F-H undone {rows[-1][7]}, kept (all pairs) '
                  f'{rows[-1][8]}, begins (all pairs) {rows[-1][9]}')
        if rows:
            print(f'{arm:7s} n = {len(rows)}: median drift {statistics.median(r[2] for r in rows):+.2f}, F-H begins sum '
                  f'{sum(r[5] for r in rows)} (r > 1.4 A: {sum(r[6] for r in rows)})')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma'); ap.add_argument('--phase', required=True)
    ap.add_argument('--arm', default='off'); ap.add_argument('--seed', type=int, default=42)
    ap.add_argument('--out', default=f'{HERE}/fh2o_b')
    a = ap.parse_args()
    if a.curcuma:
        a.curcuma = os.path.abspath(a.curcuma)
    if a.phase == 'build':
        build(a.out)
    elif a.phase == 'eq':
        eq(a, a.seed)
    elif a.phase == 'nve':
        nve(a, a.arm, a.seed)
    else:
        analyse(a)


if __name__ == '__main__':
    main()
