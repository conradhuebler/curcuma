#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q7; AI-generated, machine-tested only).
"""Q7 diagnostic: place the NVE total-energy steps of the CURCUMA_REACT_EVENTLOG replay (runs/nve_evlog, h3o_w30 s43,
react, dt 0.125 fs, 1 ps, a csv row every 0.125 fs) on the react event kinds. Each REACT_EV line is given the time of the
next 'REACT bond ... (t = ...)' line; dEtot of an event = Etot(t + 0.5 fs) - Etot(t - 0.5 fs) (windows of events closer
than 1 fs overlap and are attributed to each). usage: python3 q7_evlog.py [RUNDIR]"""
import glob, re, sys, statistics as st, collections
import numpy as np
d = sys.argv[1] if len(sys.argv) > 1 else 'runs/nve_evlog/h3o_w30_s43_react'
log = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{d}/md.log', errors='replace').read()).splitlines()
f = glob.glob(f'{d}/**/*.md.csv', recursive=True)[0]
rows = [r for r in (l.split(';') for l in open(f, encoding='utf-8-sig').read().splitlines()[1:]) if len(r) >= 16]
t = np.array([float(r[1]) for r in rows]) * 1000; e = np.array([float(r[6]) for r in rows]) * 627.5094740631
pend, evs = [], []
for l in log:
    if l.startswith('REACT_EV '):
        p = l.split(); k = (p[1], p[2], p[3])
        if not pend or pend[-1] != k: pend.append(k)
    m = re.search(r'REACT bond (formed|broken): \S+ \(t = ([-+\d.]+) fs\)', l)
    if m:
        for k in pend: evs.append((float(m.group(2)), *k))
        pend = []
by = collections.defaultdict(list)
for te, kind, i, j in evs:
    if te < 0.5 or te > t[-1] - 0.5: continue
    by[kind].append(e[np.searchsorted(t, te + 0.5)] - e[np.searchsorted(t, te - 0.5)])
tot = e[-1] - e[0]
print(f'run {d}: t_end {t[-1]:.1f} fs, Etot end - start {tot:+.2f} kcal/mol, events {len(evs)}')
for k, v in sorted(by.items()):
    print(f'{k:22s} n {len(v):4d} sum {sum(v):+7.2f} mean {st.mean(v):+.3f} median {st.median(v):+.4f} min {min(v):+.2f} max {max(v):+.2f}')
de = np.diff(e); big = np.where(np.abs(de) > 0.5)[0]
print(f'rows with |dEtot| > 0.5 kcal/mol: {len(big)}, their sum {de[big].sum():+.2f}; sum of all other rows {de.sum() - de[big].sum():+.2f}')
for i in big:
    near = [(round(te - t[i + 1], 2), kind, i_, j_) for te, kind, i_, j_ in evs if abs(te - t[i + 1]) <= 0.5]
    print(f'  t {t[i + 1]:8.3f} dEtot {de[i]:+6.2f}  events within 0.5 fs: {near}')
