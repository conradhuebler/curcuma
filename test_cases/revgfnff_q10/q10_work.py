#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP8 Q10; AI-generated, machine-tested only).
"""Where the react NVE energy goes, from the WORK lines of CURCUMA_REACT_WORKCHECK=1 runs (q10_md.py arms R0w/C0w/C1w).

A WORK line per gradient call of the react master: mismatch = E_N - E_N-1 - (g_N + g_N-1)/2 . (x_N - x_N-1) (kcal/mol; a
surface jump in the call plus the O(dx^3) trapezoid error of a smooth surface). Calls are classed by what happened in them:
undo, complete, begin (begin or swap rebuild), hb (HB/XB re-detection only), after_undo (first call after an undo, no event),
flight (a transition in flight, no event), plain (nothing in flight, no event). Per run: sum and median per class and the sum
of all mismatches against Etot(end) - Etot(start) of the csv (kcal/mol).
usage: python3 q10_work.py RUNDIR|ARMDIR [...]
"""
import glob, os, re, sys
from collections import defaultdict
import numpy as np

ANSI = re.compile(r'\x1b\[[0-9;]*m')
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'revgfnff_q8'))
from q8_analyze import EH, csv_rows  # noqa: E402


def classify(p):
    rev, comp, beg, hb, since, k = int(p[6]), int(p[8]), int(p[10]), int(p[12]), int(p[14]), int(p[16])
    if rev: return 'undo'
    if comp: return 'complete'
    if beg: return 'begin'
    if hb: return 'hb'
    if since == 1: return 'after_undo'
    return 'flight' if k > 0 else 'plain'


def run(d):
    acc = defaultdict(list)
    for l in ANSI.sub('', open(f'{d}/md.log', errors='replace').read()).splitlines():
        l = re.sub(r'^\[[A-Z]+\]\s*', '', l)
        if l.startswith('WORK '):
            p = l.split()
            acc[classify(p)].append(float(p[2]))
    return acc


tot = defaultdict(list)
for a in sys.argv[1:]:
    for d in sorted(glob.glob(f'{a}/*_s*')) or [a]:
        acc = run(d)
        try:
            t, e = csv_rows(d); dE = (e[-1] - e[0]) * EH
        except Exception:
            dE = float('nan')
        s = sum(sum(v) for v in acc.values())
        print(f'{d}: dEtot {dE:+.2f} sum mismatch {s:+.2f} | ' + ' '.join(f'{k} {len(v)}/{sum(v):+.2f}' for k, v in sorted(acc.items())))
        for k, v in acc.items():
            tot[(a, k)] += v
    for k in sorted({k for (aa, k) in tot if aa == a}):
        v = tot[(a, k)]
        print(f'  {os.path.basename(a.rstrip("/"))} {k:10s} n {len(v):7d} sum {sum(v):+8.2f} median {np.median(v):+.5f} mean {np.mean(v):+.5f}')
