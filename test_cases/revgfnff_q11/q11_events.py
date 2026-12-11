#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 17, 2026, RWP8 Q11; AI-generated, machine-tested only).
"""Q11: contact distances at react events from CURCUMA_REACT_EVENTLOG lines (gfnff_method.cpp):
  REACT_EV begin_form|begin_break i j Zi Zj r/thr w_a                 (r/thr on the UNSCALED threshold)
  REACT_EV <why>_<form|break>_<kept|undone> i j Zi Zj s c              (why = complete, revert, promote, demote)
For a formation on the order switch (tight) c = 0.5 (1 + erf(-6 (r - R2)/R2)), R2 = 1.4 thr c_scale; inverted here for
r/thr (c_scale = --scale for H-halogen pairs of a run with react_hbond_window_scale). k = transitions in flight just
before a begin (after a snap), counted per instance from the event sequence (begins minus finishes and rollbacks).
Binaries since Q11 append an instance tag (M = master, V<address> = frag-ensemble variant, each a react instance of its own);
--master keeps only M lines (untagged logs of older binaries: every line counts, variants included).
Also checks the integrator step from the log line 'time_step X fs' (the restart file sets it).
usage: python3 q11_events.py RUNDIR [RUNDIR ...] [--scale 0.78] [--master]
"""
import math, re, statistics as st, sys
from collections import Counter, defaultdict

RC = {1: 0.32, 9: 0.60, 17: 1.00, 35: 1.17, 53: 1.36, 8: 0.64, 7: 0.71, 6: 0.75, 16: 1.04}
FAT = {1: 1.02, 9: 1.05, 17: 1.00, 35: 1.00, 53: 0.98, 8: 1.02, 7: 1.00, 6: 1.00, 16: 1.00}
HAL = {9, 17, 35, 53}
EV = re.compile(r'REACT_EV (\S+) (\d+) (\d+) (\d+) (\d+) (\S+) (\S+)(?: ([MV]\S*))?')
DT = re.compile(r'time_step (\S+) fs')
SYM = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I'}


def erfinv(y):
    lo, hi = -8.0, 8.0
    for _ in range(100):
        m = 0.5 * (lo + hi)
        if math.erf(m) < y: lo = m
        else: hi = m
    return 0.5 * (lo + hi)


def thr(a, b):
    return (RC[a] + RC[b]) * FAT[a] * FAT[b]


def ptype(a, b):
    return '-'.join(sorted([SYM.get(a, str(a)), SYM.get(b, str(b))]))


def r_from_c(c, a, b, cs):
    c = min(max(c, 1e-300), 1 - 1e-16)
    x = erfinv(2 * c - 1)
    return 1.4 * cs * (1 + x / -6.0) * thr(a, b)


def analyse(d, scale, master=False):
    txt = open(f'{d}/md.log', errors='replace').read()
    dts = set(DT.findall(txt))
    k = Counter(); kb = []; rows = defaultdict(list); cnt = Counter(); tags = set()
    for m in EV.finditer(txt):
        kind, i, j, a, b, x1, x2, tag = m.groups(); a, b = int(a), int(b); tag = tag or '?'
        tags.add(tag)
        if master and tag != 'M':
            continue
        if kind == 'rollback':
            k[tag] -= 1; cnt[('rollback', '-')] += 1
            continue
        p = ptype(a, b); cs = scale if (scale != 1.0 and ((a == 1 and b in HAL) or (b == 1 and a in HAL))) else 1.0
        if kind.startswith('begin'):
            kb.append(k[tag]); k[tag] += 1
            cnt[(kind, p)] += 1
            if kind == 'begin_form' and a in thr.__globals__['RC'] and b in RC:
                rows[('begin', p)].append(float(x1) * thr(a, b))
        else:
            k[tag] -= 1
            cnt[(kind, p)] += 1
            if '_form_' in kind and a in RC and b in RC:
                rows[(kind.split('_')[0], p)].append(r_from_c(float(x2), a, b, cs))
    return dts, kb, rows, cnt, tags


def main():
    args = sys.argv[1:]; scale = 1.0; master = '--master' in args
    args = [x for x in args if x != '--master']
    if '--scale' in args:
        i = args.index('--scale'); scale = float(args[i + 1]); del args[i:i + 2]
    allrows = defaultdict(list); allk = []; allc = Counter(); dts = set()
    for d in args:
        dt, kb, rows, cnt, tags = analyse(d, scale, master)
        dts |= dt; allk += kb; allc += cnt
        for key, v in rows.items(): allrows[key] += v
        print(f'{d}: dt {sorted(dt)} begins {sum(v for (kk, _), v in cnt.items() if kk.startswith("begin"))} '
              f'demote {sum(v for (kk, _), v in cnt.items() if kk.startswith("demote_form"))} '
              f'revert_form {sum(v for (kk, _), v in cnt.items() if kk.startswith("revert_form"))} '
              f'k>=4 before begin {sum(1 for x in kb if x >= 4)} instances {len(tags)}')
    print(f'time_step lines: {sorted(dts)}; runs {len(args)}')
    print('event      pair    n   r median  r p10   r p90 (A)')
    for (ev, p), v in sorted(allrows.items(), key=lambda t: (t[0][1], t[0][0])):
        v = sorted(v)
        print(f'{ev:9s} {p:6s} {len(v):5d}  {st.median(v):6.3f}  {v[len(v) // 10]:6.3f}  {v[(9 * len(v)) // 10]:6.3f}')
    kc = Counter(min(x, 4) for x in allk)
    print('k in flight before a begin (after snap): ' + ', '.join(f'{x}: {kc[x]}' for x in sorted(kc)))
    print('counts: ' + ', '.join(f'{kk}/{p} {v}' for (kk, p), v in sorted(allc.items())))


if __name__ == '__main__':
    main()
