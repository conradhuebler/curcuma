#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 18, 2026, RWP8 Q12; AI-generated, machine-tested only).
"""Q12: react events of the MASTER instance (REACT_EV ... M, CURCUMA_REACT_EVENTLOG=1) per run directory (md.log inside,
also nested one level for the q5 NVT layout). Per run: formation begins, undone formations (<why>_form_undone),
kept formations, Cl-H begins at r > 2.0 A, Cl-O begins; per element pair: begin distances in A (r/thr of the log line,
which is on the UNSCALED threshold, times thr). Also the 'time_step X fs' lines (restart dT).
usage: python3 q12_events.py RUNDIR [RUNDIR ...] [--pairs]
"""
import glob, os, re, statistics as st, sys
from collections import Counter, defaultdict

RC = {1: 0.32, 6: 0.75, 7: 0.71, 8: 0.64, 9: 0.60, 16: 1.04, 17: 1.00, 35: 1.17, 53: 1.36}
FAT = {1: 1.02, 6: 1.00, 7: 1.00, 8: 1.02, 9: 1.05, 16: 1.00, 17: 1.00, 35: 1.00, 53: 0.98}
SYM = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I'}
EV = re.compile(r'REACT_EV (\S+) (\d+) (\d+) (\d+) (\d+) (\S+) (\S+) ([MV]\S*)')
DT = re.compile(r'time_step (\S+) fs')


def thr(a, b):
    return (RC[a] + RC[b]) * FAT[a] * FAT[b]


def pair(a, b):
    return '-'.join(sorted([SYM.get(a, str(a)), SYM.get(b, str(b))]))


def log_of(d):
    f = f'{d}/md.log'
    if os.path.exists(f):
        return f
    g = glob.glob(f'{d}/*/md.log')
    return g[0] if g else None


def analyse(d):
    f = log_of(d)
    txt = open(f, errors='replace').read() if f else ''
    c = Counter(); r = defaultdict(list)
    for m in EV.finditer(txt):
        kind, i, j, a, b, x1, x2, tag = m.groups(); a, b = int(a), int(b)
        if tag != 'M':
            continue
        p = pair(a, b)
        if kind == 'begin_form':
            c['begin_form'] += 1; c[('begin', p)] += 1
            if a in RC and b in RC:
                r[p].append(float(x1) * thr(a, b))
        elif kind == 'begin_break':
            c['begin_break'] += 1
        elif kind.endswith('_form_undone'):
            c['form_undone'] += 1; c[('undone', p)] += 1
        elif kind.endswith('_form_kept'):
            c['form_kept'] += 1
    c['ClH_begin_gt_2.0'] = sum(1 for x in r.get('Cl-H', []) if x > 2.0)
    return {'dir': d, 'dt': sorted(set(DT.findall(txt))), 'c': c, 'r': r}


def main():
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    allr = defaultdict(list); tot = Counter(); dts = set()
    for d in args:
        a = analyse(d); dts |= set(a['dt']); tot += a['c']
        for k, v in a['r'].items():
            allr[k] += v
        c = a['c']
        print(f"{d}: dt {a['dt']} begin_form {c['begin_form']} undone {c['form_undone']} kept {c['form_kept']} begin_break {c['begin_break']} "
              f"Cl-H {c[('begin', 'Cl-H')]} (r>2.0: {c['ClH_begin_gt_2.0']}) Cl-O {c[('begin', 'Cl-O')]} O-O {c[('begin', 'O-O')]}")
    print(f'time_step values: {sorted(dts)}; runs {len(args)}')
    if '--pairs' in sys.argv:
        for p, v in sorted(allr.items()):
            v = sorted(v)
            print(f'  begin {p:6s} n {len(v):5d} r median {st.median(v):.3f} p10 {v[len(v) // 10]:.3f} p90 {v[9 * len(v) // 10]:.3f} min {v[0]:.3f} max {v[-1]:.3f} A')


if __name__ == '__main__':
    main()
