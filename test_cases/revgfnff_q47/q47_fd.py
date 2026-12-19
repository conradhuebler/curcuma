#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q47; AI-generated, machine-run only): part (f), FD error of the undo calls with the
# protocol of ctest cli_gfnff_25 (water27-ohm-h2o6, 800 K csvr, 500 fs, 6 checks, h = 1e-4 A), arms new / old path x
# react_undo_energy_consistent on / off, seeds 42 43 44. usage: q47_fd.py BIN OUT.json [JOBS]
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.abspath(sys.argv[1]); OUT = sys.argv[2]; J = int(sys.argv[3]) if len(sys.argv) > 3 else 6
XYZ = os.path.join(HERE, '..', 'cli', 'gfnff', '25_react_undo_energy_consistent', 'water27-ohm-h2o6.xyz')
if not os.path.exists(XYZ):
    XYZ = os.path.join(HERE, '..', 'structures', 'clusters', 'water27-ohm-h2o6.xyz')
MD = ["-method", "revgfnff", "-gfnff.topology_mode", "react", "-gfnff.react_frag_charge_ensemble", "true",
      "-gfnff.react_frag_proton_assign", "true", "-gfnff.cache_topology", "false", "-gfnff.disp_c6_fused", "false",
      "-charge", "-1", "-temperature", "800", "-md.time_step", "0.25", "-md.thermostat", "csvr", "-md.coupling", "10",
      "-threads", "1", "-no_bmt", "-md.rev_dt_cap", "0", "-md.no_restart", "-verbosity", "1", "-maxtime", "500",
      "-gfnff.dev_react_fd", "6", "-gfnff.dev_react_fd_undo", "true", "-gfnff.dev_react_fd_every", "1", "-gfnff.dev_react_fd_h", "1e-4"]
FDRE = re.compile(r"REACT_FD call (\d+) h \S+ A max\|FD-ana\| (\S+) Eh/A")
ARMS = {'new_off': [], 'new_on': ['-gfnff.react_undo_energy_consistent', 'true'],
        'old_off': ['-gfnff.eeq_matrix_rebuild_eps_bohr', '1e-300'],
        'old_on': ['-gfnff.eeq_matrix_rebuild_eps_bohr', '1e-300', '-gfnff.react_undo_energy_consistent', 'true']}


def run(job):
    arm, seed = job
    d = tempfile.mkdtemp(); shutil.copy(XYZ, os.path.join(d, 's.xyz'))
    r = subprocess.run([B, '-md', 's.xyz', *MD, '-seed', str(seed), *ARMS[arm]], cwd=d, capture_output=True, text=True, timeout=1800)
    out = re.sub(r"\x1b\[[0-9;]*m", "", r.stdout)
    fd = [(int(m.group(1)), float(m.group(2))) for m in FDRE.finditer(out)]
    shutil.rmtree(d, ignore_errors=True)
    return arm, seed, r.returncode, fd


jobs = [(a, s) for s in (42, 43, 44) for a in ARMS]
with ThreadPoolExecutor(J) as ex:
    res = list(ex.map(run, jobs))
json.dump([dict(arm=a, seed=s, rc=rc, fd=fd) for a, s, rc, fd in res], open(OUT, 'w'), indent=1)
for a, s, rc, fd in res:
    print(f"{a:8s} seed {s} rc {rc} n {len(fd)} " + " ".join(f"{v:.1e}" for _, v in fd))
