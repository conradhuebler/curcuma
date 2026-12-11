#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q14; AI-generated, machine-run only, not reviewed).
"""Per NVT run directory: max r(N1-C2) over the trajectory (A), FRAGENS plan changes (count, count with |dE_jump| > 1 kcal/mol,
largest |dE_jump| kcal/mol), rows in the csv, t_end.  usage: q14_nc_stats.py RUNDIR [RUNDIR ...]"""
import glob, os, re, sys
import numpy as np
K = 627.5094740631
STRIP = re.compile(r'\x1b\[[0-9;]*m')


def traj_nc(path, i=0, j=1):
    L = open(path).read().splitlines(); k = 0; out = []
    while k < len(L) and L[k].strip():
        n = int(L[k]); a = L[k + 2 + i].split(); b = L[k + 2 + j].split()
        out.append(float(np.linalg.norm(np.array(a[1:4], float) - np.array(b[1:4], float)))); k += n + 2
    return out


def stats(d):
    logs = [p for p in glob.glob(f'{d}/*.log') if os.path.basename(p) in ('nvt.log', 'nve.log', 'run.log', 'md.log')]
    log = STRIP.sub('', open(logs[0], errors='replace').read()) if logs else ''
    pc = re.findall(r'FRAGENS plan change #\d+: \d+ -> \d+ variant\(s\), dE_jump = (-?[0-9.eE+-]+|n/a) Eh', log)
    dj = [abs(float(x)) * K for x in pc if x != 'n/a']
    tr = glob.glob(f'{d}/**/*.trj.xyz', recursive=True)
    nc = traj_nc(tr[0]) if tr else []
    csv = glob.glob(f'{d}/**/*.md.csv', recursive=True)
    t_end = 0.0
    if csv:
        rows = [l.split(';') for l in open(csv[0], encoding='utf-8-sig').read().splitlines()[1:]]
        rows = [r for r in rows if len(r) > 6]
        t_end = float(rows[-1][1]) * 1000 if rows else 0.0
    return dict(dir=d, nc_max=max(nc, default=float('nan')), nc_frames=len(nc), plan=len(pc), plan_gt1=sum(x > 1 for x in dj),
                plan_max=max(dj, default=0.0), t_end=t_end)


if __name__ == '__main__':
    print(f'{"run":45s} {"rNCmax":>7s} {"frames":>6s} {"plan":>5s} {"pl>1":>5s} {"plmax":>8s} {"t_end":>7s}')
    for d in sys.argv[1:]:
        s = stats(d)
        print(f'{os.path.relpath(d)[-45:]:45s} {s["nc_max"]:7.3f} {s["nc_frames"]:6d} {s["plan"]:5d} {s["plan_gt1"]:5d} {s["plan_max"]:8.2f} {s["t_end"]:7.1f}')
