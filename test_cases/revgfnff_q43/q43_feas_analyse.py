#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43 F1/F2 evaluation; AI-generated, machine-run only, not reviewed).
"""Per cell (system x dt, 4 seeds pooled): plan lines, median |dE|, sum |dE| per ps, share of lines >= 1 kcal/mol,
ratios to dt 0.25; also all REACT rebuild lines (sum |dE| per ps) for comparison. usage: q43_feas_analyse.py PARSED.json"""
import json, math, re, statistics as st, sys, glob, os
from collections import defaultdict
EH = 627.5094740631
d = json.load(open(sys.argv[1]))
cell = defaultdict(list); runsum = defaultdict(list); rebuild = defaultdict(list)
for p, rs in d.items():
    m = re.search(r'/(\w+?)_dt([0-9.]+)_s(\d+)/', p); key = (m.group(1), float(m.group(2)))
    de = [abs(r['de']) for r in rs if not math.isnan(r['de'])]
    cell[key] += de; runsum[key].append(sum(de) / 0.5)
    tot = 0.0
    for l in open(p, errors='replace'):
        if 'REACT rebuild' in l:
            mm = re.search(r'dE_jump = (\S+) Eh', l)
            if mm and mm.group(1) != 'n/a':
                v = float(mm.group(1))
                if v == v: tot += abs(v) * EH
    rebuild[key].append(tot / 0.5)
res = {}
for s in sorted({k[0] for k in cell}):
    ref = None
    for dt in (0.25, 0.125, 0.0625):
        x = cell[(s, dt)]; med = st.median(x) if x else float('nan'); big = sum(v for v in x if v >= 1.0) / max(sum(x), 1e-30)
        r = dict(n_lines=len(x), median=med, p90=sorted(x)[int(0.9 * len(x))] if x else float('nan'), max=max(x or [0]),
                 sum_per_ps_runs=runsum[(s, dt)], sum_per_ps_median=st.median(runsum[(s, dt)]), share_ge1=big,
                 rebuild_sum_per_ps_runs=rebuild[(s, dt)])
        if dt == 0.25: ref = r
        r['ratio_median'] = med / ref['median']; r['ratio_sum'] = r['sum_per_ps_median'] / ref['sum_per_ps_median']
        res[f'{s} dt {dt}'] = r
        print(f"{s:11s} dt {dt:6.4f}: lines {len(x):6d} median {med:.4f} p90 {r['p90']:.3f} max {r['max']:.2f} kcal/mol | "
              f"sum/ps per run median {r['sum_per_ps_median']:.1f} (runs {', '.join(f'{v:.0f}' for v in runsum[(s, dt)])}) | "
              f">=1: {100*big:.1f}% | ratio median {r['ratio_median']:.2f} sum {r['ratio_sum']:.2f} | all rebuild lines sum/ps "
              f"{', '.join(f'{v:.0f}' for v in rebuild[(s, dt)])}")
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'q43_feas_results.json'), 'w'), indent=1)
