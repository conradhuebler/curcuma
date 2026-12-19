#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43 preparation; AI-generated, machine-run only, not reviewed).
"""Classify the parsed plan changes (q43_plan_parse.py output) per cell: share of sum |dE| by the weight that enters
(w_enter, printed now) and by the weight that leaves (w_leave_prev, printed at the previous plan line), by grouping
vs. placement change. usage: python3 q43_plan_classes.py PARSED.json"""
import json, math, re, sys
from collections import defaultdict
d = json.load(open(sys.argv[1]))
cells = defaultdict(list)
for p, recs in d.items():
    m = re.search(r'/(\w+?)_(B0|V1a\w*)_s(\d+)_nvt(\d+)/', p)
    cell = f'{m.group(1)} {m.group(2)} {m.group(4)}K' if m else p
    for r in recs:
        if 'w_enter' in r and not math.isnan(r['de']):
            r['run'] = p; cells[cell].append(r)
bins = [(0, 0.0005, 'w=0.000'), (0.0005, 0.0105, '0.001-0.010'), (0.0105, 0.1005, '0.011-0.100'), (0.1005, 0.5005, '0.101-0.500'), (0.5005, 9, '>0.500')]
for cell, rs in sorted(cells.items()):
    tot = sum(abs(r['de']) for r in rs)
    if tot < 1: continue
    big = [r for r in rs if abs(r['de']) >= 1.0]
    print(f'== {cell}: {len(rs)} plan lines, sum |dE| {tot:.1f} kcal/mol, {len(big)} >= 1 kcal/mol carry {sum(abs(r["de"]) for r in big):.1f}')
    for key in ('w_enter', 'w_leave_prev'):
        s = []
        for lo, hi, lab in bins:
            sel = [r for r in rs if lo <= r[key] < hi]
            s.append(f'{lab}: n {len(sel)} {100*sum(abs(r["de"]) for r in sel)/tot:.1f}%')
        print(f'  {key:13s} ' + ' | '.join(s))
    both0 = [r for r in rs if r['w_enter'] < 0.0005 and r['w_leave_prev'] < 0.0005]
    print(f'  both entering and leaving weight 0.000 (continuous by the printed weights): n {len(both0)}, {100*sum(abs(r["de"]) for r in both0)/tot:.1f}% of sum, max |dE| {max([abs(r["de"]) for r in both0] or [0]):.2f}')
    for k in ('grouping', 'placement'):
        sel = [r for r in rs if r['kind'] == k]
        print(f'  kind {k}: n {len(sel)}, {100*sum(abs(r["de"]) for r in sel)/tot:.1f}%')
    tr = defaultdict(lambda: [0, 0.0])
    for r in rs:
        tr[r['nv_prev'] if 'nv_prev' in r else 0][0] += 0
