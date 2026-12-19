#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q41; AI-generated, machine-run only, not reviewed).
"""Q41 robustness numbers for the main cells: per-run share of plan changes, concentration in the largest events, size classes of plan jumps,
plan sub-types where the log printed the plan line. usage: python3 -I q41_extra.py"""
import os, sys, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q41_parse as P, q41_analyse as A  # noqa: E402

CELLS = ['Q21 cl_w30 2000K B0', 'Q21 cl_w30 2000K B0Xh', 'Q24a mamide_w25 NVT 1000K arm V1a', 'Q24a mamide_w25 NVT 800K arm V1a']
cells = collections.OrderedDict()
for label, spec in A.all_runs():
    if label in CELLS: cells.setdefault(label, []).append(spec)
for label in CELLS:
    specs = cells[label]; per_run = []; allv = []; pl = []; sub = collections.defaultdict(lambda: [0, 0.0])
    for sp in specs:
        r = P.parse_log(sp['log'], sp['xyz'])
        ev = [e for e in r['events'] if e['de_kcal'] is not None]
        tot = sum(abs(e['de_kcal']) for e in ev); pls = sum(abs(e['de_kcal']) for e in ev if e['cls'] == 'plan')
        per_run.append(pls / tot if tot > 0 else float('nan'))
        allv += [(abs(e['de_kcal']), e['cls']) for e in ev]
        pl += [abs(e['de_kcal']) for e in ev if e['cls'] == 'plan']
        for e in ev:
            if e['cls'] == 'plan': sub[e['plan_sub'] or 'not printed'][0] += 1; sub[e['plan_sub'] or 'not printed'][1] += abs(e['de_kcal'])
    allv.sort(reverse=True); tot = sum(v for v, c in allv); pl = np.array(pl)
    pr = [x for x in per_run if x == x]
    print(f'## {label} (n runs {len(specs)}; seeds {sorted({s["seed"] for s in specs})[0]}-{sorted({s["seed"] for s in specs})[-1]})')
    print(f'   plan share of sum|dE| per run: median {np.median(pr):.2f}, min {min(pr):.2f}, runs with plan share > 0.5: {sum(x > 0.5 for x in pr)} of {len(pr)}')
    print(f'   largest 10 events: {100 * sum(v for v, c in allv[:10]) / tot:.1f} % of sum|dE| ({sum(1 for v, c in allv[:10] if c == "plan")} of 10 are plan); largest 100: {100 * sum(v for v, c in allv[:100]) / tot:.1f} % ({sum(1 for v, c in allv[:100] if c == "plan")} plan)')
    print(f'   plan jumps: n {len(pl)}, |dE| > 1 kcal/mol: {(pl > 1).sum()} (sum {pl[pl > 1].sum():.1f}), 0.1-1: {((pl > 0.1) & (pl <= 1)).sum()} (sum {pl[(pl > 0.1) & (pl <= 1)].sum():.1f}), <= 0.1: {(pl <= 0.1).sum()} (sum {pl[pl <= 0.1].sum():.1f})')
    print('   plan sub-type where the plan line was printed (n, sum|dE|):', {k: (v[0], round(v[1], 1)) for k, v in sub.items()})
