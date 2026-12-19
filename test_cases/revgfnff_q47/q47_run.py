#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q47; AI-generated, machine-run only): part (a), one cl_w30 run of the Q44/Q21 protocol
# (revgfnff_q44/q44_run.py unchanged except arms and the event log as -gfnff.dev_react_eventlog). usage: q47_run.py ARM SEED [BIN]
import math, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
arm, seed = sys.argv[1], int(sys.argv[2])
BIN = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else f'{HERE}/curcuma_copy'
B0 = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
      '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
OLD = ['-gfnff.eeq_matrix_rebuild_eps_bohr', '1e-300']
ARMS = {'N': B0, 'O': B0 + OLD, 'NU': B0[:-2]}
ARMS.update({'PN': ARMS['N'], 'PNU': ARMS['NU']})   # late arms: pre-merge binary 477e49a0 (Q44 copy), Q47_ENVLOG=1
BASE = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true',
        '-gfnff.react_frag_proton_assign', 'true', '-gfnff.cache_topology', 'false', '-gfnff.disp_c6_fused', 'false']
# cl_w30.xyz is untracked campaign data of the revgfnff main checkout (Q7); Q47_CLW30 overrides the path
src = os.environ.get('Q47_CLW30', f'{HERE}/../revgfnff_q7/structs/cl_w30.xyz')
if not os.path.exists(src): src = '/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q7/structs/cl_w30.xyz'
lines = open(src).read().splitlines()
atoms = [(l.split()[0], *map(float, l.split()[1:4])) for l in lines[2:] if l.strip()]
c = [sum(a[k] for a in atoms) / len(atoms) for k in (1, 2, 3)]
rw = round(max(math.dist(c, a[1:]) for a in atoms) + 2.0, 3)
wd = os.environ.get('Q47_OUT', f'{HERE}/runs_{arm}') + f'/s{seed}'; os.makedirs(wd, exist_ok=True)
with open(f'{wd}/input.xyz', 'w') as fh:
    fh.write(f'{len(atoms)}\ncl_w30\n' + ''.join(f'{s} {x:.12f} {y:.12f} {z:.12f}\n' for s, x, y, z in atoms))
EVLOG = [] if os.environ.get('Q47_ENVLOG') else ['-gfnff.dev_react_eventlog', 'true']   # Q47_ENVLOG=1: old binary, env variable
argv = [BIN, '-md', 'input.xyz', *BASE, *ARMS[arm], '-md.rev_dt_cap', '0', '-temperature', '2000', '-maxtime', '2000.0',
        '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '1', '-md.wall_radius', str(rw),
        '-charge', '-1', '-seed', str(seed), '-threads', '1', '-no_bmt', '-verbosity', '3', '-md.rattle_12', 'false', '-md.no_restart',
        '-md.write_restart_frequency', '100000000', '-md.wall_type', 'spheric', '-md.wall_potential', 'harmonic', '-md.wall_temp', '3000', *EVLOG]
env = dict(os.environ, CURCUMA_REACT_EVENTLOG='1') if os.environ.get('Q47_ENVLOG') else dict(os.environ)
rc = subprocess.run(argv, cwd=wd, stdout=open(f'{wd}/md.log', 'w'), stderr=subprocess.STDOUT, env=env, stdin=subprocess.DEVNULL).returncode
open(f'{wd}/rc', 'w').write(str(rc))
