#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q15 criterion P3; AI-generated, machine-run only, not reviewed).
"""Per NVT run directory (CH3NH- + 25 H2O, N1 = atom 1, C2 = atom 2): max r(N1-C2) over the trajectory (q14_nc_stats.traj_nc), FRAGENS plan
changes split into (a) N...H-O bridge changes and (b) all others. Rule (fixed before the runs were read): a change is a bridge change if, over
the variants of the plan before and after it (keys 'a,<fragment per atom>' of the plan-change lines), every non-hydrogen atom keeps one
assignment and every hydrogen whose assignment differs is placed on the fragment of N1 in at least one of them. The first plan change of a
run compares with the 1-variant base plan (all keys of its own line; the earlier plan is unknown) .
usage: python3 q15_md_stats.py RUNDIR [RUNDIR ...]"""
import glob, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q14'))
from q14_nc_stats import traj_nc, K, STRIP  # noqa: E402
LINE = re.compile(r'FRAGENS plan change #\d+: (\d+) -> (\d+) variant\(s\), dE_jump = (-?[0-9.eE+-]+|n/a) Eh[^;]*;(.*)$', re.M)
VAR = re.compile(r'\[a,([0-9,]+)\|q,[^\]]*w ([0-9.]+)\]')


def classify(prev, new, sym):
    allv = prev + new
    heavy = [i for i, s in enumerate(sym) if s != 'H']
    if any(len({v[i] for v in allv}) > 1 for i in heavy): return 'other'
    for i, s in enumerate(sym):
        if s == 'H' and len({v[i] for v in allv}) > 1:
            if not any(v[i] == v[0] for v in allv): return 'other'   # never on the fragment of N1 (atom index 0)
    return 'bridge'


def stats(d):
    log = STRIP.sub('', open(f'{d}/nvt.log', errors='replace').read())
    L = open(f'{d}/input.xyz').read().splitlines(); n = int(L[0]); sym = [l.split()[0] for l in L[2:2 + n]]
    prev = None; cnt = {'bridge': 0, 'other': 0}; jumps = {'bridge': [], 'other': []}
    for m in LINE.finditer(log):
        new = [[int(x) for x in v[0].split(',')] for v in VAR.findall(m.group(4))]
        c = classify(prev if prev is not None else new, new, sym); cnt[c] += 1
        if m.group(3) != 'n/a': jumps[c].append(abs(float(m.group(3))) * K)
        prev = new
    tr = glob.glob(f'{d}/**/*.trj.xyz', recursive=True)
    nc = traj_nc(tr[0]) if tr else []
    return dict(nc_max=max(nc, default=float('nan')), plan=cnt['bridge'] + cnt['other'], bridge=cnt['bridge'], other=cnt['other'],
                max_bridge=max(jumps['bridge'], default=0.0), max_other=max(jumps['other'], default=0.0), frames=len(nc))


if __name__ == '__main__':
    print(f'{"run":40s} {"rNCmax":>7s} {"frames":>6s} {"plan":>5s} {"bridge":>6s} {"other":>5s} {"maxjb":>7s} {"maxjo":>7s}')
    for d in sys.argv[1:]:
        s = stats(d)
        print(f'{os.path.basename(d.rstrip("/"))[-40:]:40s} {s["nc_max"]:7.3f} {s["frames"]:6d} {s["plan"]:5d} {s["bridge"]:6d} {s["other"]:5d} '
              f'{s["max_bridge"]:7.2f} {s["max_other"]:7.2f}')
