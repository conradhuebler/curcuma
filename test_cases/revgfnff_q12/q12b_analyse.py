#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP8 Q12b; AI-generated, machine-tested only).
"""Q12b B2/B4: per arm of the react NVE (Q12 runs/off and runs/Wccue for comparison, Q12b runs_b/WS, WScc, WSccue):
median drift (q8_analyze.run_metrics, linear fit of Etot, kcal/mol/ps, n = 6) and master-instance formation begins
(q12_events.analyse); A3' (post hoc, defined after Q12): begins minus Cl-H begins at r > 2.0 A, sum over the 6 runs,
ratio to off (criterion 0.7-1.3). Also Cl-O and F-H begins.
usage: python3 q12b_analyse.py
"""
import os, statistics, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q8'))
sys.path.insert(0, HERE)
from q8_analyze import run_metrics  # noqa: E402
import q12_events as QE  # noqa: E402

ARMS = [('off', 'runs/off'), ('Wccue (Q12)', 'runs/Wccue'), ('WS', 'runs_b/WS'), ('WScc', 'runs_b/WScc'), ('WSccue', 'runs_b/WSccue')]
RUNS = [f'{s}_s{x}' for s in ('cl_w30', 'h3o_w30') for x in (42, 43, 44)]
ref = None
for name, d in ARMS:
    dr, beg, clh, clo, dts = [], 0, 0, 0, set()
    for r in RUNS:
        wd = f'{HERE}/{d}/{r}'
        if not os.path.exists(f'{wd}/result.json'):
            continue
        dr.append(run_metrics(wd)['drift'])
        e = QE.analyse(wd); c = e['c']; dts |= set(e['dt'])
        beg += c['begin_form']; clh += c['ClH_begin_gt_2.0']; clo += c[('begin', 'Cl-O')]
    a3 = beg - clh
    if name == 'off':
        ref = a3
    print(f'{name:12s} n {len(dr)} dt {sorted(dts)} drift median {statistics.median(dr):+.2f} (' + ' '.join(f'{x:+.2f}' for x in dr) +
          f') | begins {beg}, Cl-H > 2.0 A {clh}, A3\' {a3} (ratio {a3 / ref:.2f}), Cl-O begins {clo}')
