#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43 F3 probe): rerun a F3 cell to time T with a frame every step (same seed, same
# trajectory as F3 up to T; verbosity 3). usage: q43_dump.py SYS DT SEED T_FS
import sys, subprocess, os
import q43_feas as F
s, dt, seed, T = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
q, Tk, arm = F.SYS[s]
wd = f'{F.HERE}/runs_probe/{s}_dt{dt}_s{seed}_to{int(T)}'; os.makedirs(wd, exist_ok=True)
open(f'{wd}/input.xyz', 'w').write(open(f'{F.HERE}/{s}.xyz').read())
b = list(F.BASE); b[b.index('-verbosity') + 1] = '3'
a = [F.BIN, '-md', 'input.xyz', *b, *arm, '-gfnff.topology_mode', 'react', '-charge', str(q), '-md.wall_radius', str(F.wall_radius(f'{F.HERE}/{s}.xyz')),
     '-maxtime', str(T), '-md.time_step', str(dt), '-md.thermostat', 'csvr', '-md.coupling', '10', '-temperature', str(Tk), '-seed', str(seed),
     '-md.dump_frequency', '1', '-md.print_frequency', '1']
subprocess.run(a, cwd=wd, stdout=open(f'{wd}/nvt.log', 'w'), stderr=subprocess.STDOUT)
