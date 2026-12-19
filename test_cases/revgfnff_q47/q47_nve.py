#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q47; AI-generated, machine-run only): part (c), Q13 NVE protocol (q13_md.job, nvt 0),
# arms N / O / NU, event log as -gfnff.dev_react_eventlog. usage: q47_nve.py BIN ARM SYS SEED OUTDIR
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13'))
import q13_md as Q  # noqa: E402
B0 = Q.B0
Q.ARMS.update({'N': B0, 'O': B0 + ['-gfnff.eeq_matrix_rebuild_eps_bohr', '1e-300'], 'NU': B0[:-2], 'PN': B0, 'PNU': B0[:-2]})
_run = Q.runlog
if not os.environ.get('Q47_ENVLOG'):   # Q47_ENVLOG=1: pre-merge binary, event log by the environment variable (late arms PN, PNU)
    Q.runlog = lambda binary, wd, argv, name, env: _run(binary, wd, argv + ['-gfnff.dev_react_eventlog', 'true'], name, {})
binp, arm, sysn, seed, out = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
os.makedirs(out, exist_ok=True)
Q.job(binp, out, sysn, arm, seed, 0, False)
