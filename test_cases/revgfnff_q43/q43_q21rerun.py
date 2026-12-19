#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43 F4): rerun one Q21 cell with the q5_md.py argument list (Q21 = q19_nvt_clw.py -> q10_nvt.py
# -> q5_md.one) at verbosity 3 with the Q37 b2 copy, to see the per-call variant weights around the large plan-signature jumps.
# usage: q43_q21rerun.py ARM SEED
import math, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
arm, seed = sys.argv[1], int(sys.argv[2])
B0 = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
      '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
ARMS = {'B0': B0, 'B0Xh': B0 + ['-gfnff.rev_well_tail_match_skip_h', 'true']}
ARMS['B0XhS'] = ARMS['B0Xh'] + ['-gfnff.react_frag_heavy_split_blend', 'true']
BASE = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true',
        '-gfnff.react_frag_proton_assign', 'true', '-gfnff.cache_topology', 'false', '-gfnff.disp_c6_fused', 'false']
lines = open(f'{HERE}/../revgfnff_q7/structs/cl_w30.xyz').read().splitlines()
atoms = [(l.split()[0], *map(float, l.split()[1:4])) for l in lines[2:] if l.strip()]
c = [sum(a[k] for a in atoms) / len(atoms) for k in (1, 2, 3)]
rw = round(max(math.dist(c, a[1:]) for a in atoms) + 2.0, 3)
wd = f'{HERE}/runs_f4/cl_w30_{arm}_{seed}'; os.makedirs(wd, exist_ok=True)
with open(f'{wd}/input.xyz', 'w') as fh:
    fh.write(f'{len(atoms)}\ncl_w30\n' + ''.join(f'{s} {x:.12f} {y:.12f} {z:.12f}\n' for s, x, y, z in atoms))
argv = [f'{HERE}/curcuma_b2_copy', '-md', 'input.xyz', *BASE, *ARMS[arm], '-md.rev_dt_cap', '0', '-temperature', '2000', '-maxtime', '2000.0',
        '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '1', '-md.wall_radius', str(rw),
        '-charge', '-1', '-seed', str(seed), '-threads', '1', '-no_bmt', '-verbosity', '3', '-md.rattle_12', 'false', '-md.no_restart',
        '-md.write_restart_frequency', '100000000', '-md.wall_type', 'spheric', '-md.wall_potential', 'harmonic', '-md.wall_temp', '3000']
env = dict(os.environ, CURCUMA_REACT_EVENTLOG='1')
subprocess.run(argv, cwd=wd, stdout=open(f'{wd}/md.log', 'w'), stderr=subprocess.STDOUT, env=env)
