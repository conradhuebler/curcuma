#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43; AI-generated, machine-run only, not reviewed).
"""Q21 logs (no printed plan lines): plan-signature rebuild lines (Q41 rule: a 'REACT rebuild' line that is not paired with a
preceding 'REACT bond formed/broken' line of its MD step; boundaries = status rows and 'Wall stats' lines) and their distance in MD steps to the nearest heavy-atom react event (REACT_EV with both Z > 1,
any instance). A base-fragment merge or cut between non-hydrogens is a discrete plan change (Q14); a plan line far from any
heavy-atom event is a proton-window line (drift by F3). usage: q43_q21_heavy.py RUNDIR_GLOB..."""
import re, sys, glob, bisect, json
STRIP = re.compile(r'\x1b\[[0-9;]*m')
RB = re.compile(r'REACT rebuild #\d+: \d+ bonds, dE_jump = (n/a|-?[\d.]+(?:e[-+]?\d+)?)')
EV = re.compile(r'REACT_EV (\w+) (\d+) (\d+) (\d+) (\d+) ')
ROW = re.compile(r'^\s+\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+')
BOND = re.compile(r'REACT bond (formed|broken)')
EH = 627.5094740631
out = {}
for pat in sys.argv[1:]:
    for log in sorted(glob.glob(pat)):
        step, pending_bonds, at_boundary, plans, heavy = 0, 0, False, [], []
        for line in open(log, errors='replace'):
            line = STRIP.sub('', line)
            if ROW.match(line) or line.startswith('Wall stats'):
                if not at_boundary: step += 1
                at_boundary = True; pending_bonds = 0; continue
            at_boundary = False
            if BOND.search(line): pending_bonds += 1; continue
            m = EV.search(line)
            if m and int(m.group(4)) > 1 and int(m.group(5)) > 1: heavy.append(step); continue
            m = RB.search(line)
            if m:
                if pending_bonds > 0: pending_bonds -= 1
                elif m.group(1) != 'n/a': plans.append((step, abs(float(m.group(1))) * EH))
        heavy = sorted(set(heavy))
        def dist(s):
            k = bisect.bisect_left(heavy, s); c = []
            if k < len(heavy): c.append(abs(heavy[k] - s))
            if k > 0: c.append(abs(s - heavy[k - 1]))
            return min(c) if c else 10**9
        out[log] = dict(sum=sum(d for _, d in plans), near4=sum(d for s, d in plans if dist(s) <= 4), near40=sum(d for s, d in plans if dist(s) <= 40),
                        n=len(plans), n_heavy_steps=len(heavy), max=max([d for _, d in plans] or [0]),
                        cover4=sum(1 for t in range(step + 1) if dist(t) <= 4) / max(step + 1, 1), cover40=sum(1 for t in range(step + 1) if dist(t) <= 40) / max(step + 1, 1))
tot = sum(v['sum'] for v in out.values())
for k in ('near4', 'near40'):
    print(f"{k}: {sum(v[k] for v in out.values()):.1f} of {tot:.1f} kcal/mol ({100*sum(v[k] for v in out.values())/max(tot,1e-9):.1f} %)")
print(f"chance coverage (share of MD steps within 4 / 40 steps of a heavy-atom event), median over runs: {sorted(v['cover4'] for v in out.values())[len(out)//2]:.3f} / {sorted(v['cover40'] for v in out.values())[len(out)//2]:.3f}")
print('runs', len(out), 'runs with any heavy-atom event', sum(1 for v in out.values() if v['n_heavy_steps']))
big = sorted(out.items(), key=lambda kv: -kv[1]['sum'])[:6]
for k, v in big: print(f"  {k.split('/')[-3]} sum {v['sum']:.1f} near4 {v['near4']:.1f} near40 {v['near40']:.1f} max {v['max']:.1f} heavy steps {v['n_heavy_steps']}")
json.dump(out, open('q43_q21_heavy.json', 'w'), indent=1)
