#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP8 Q10; AI-generated, machine-tested only).
"""Per-undo decomposition of the logged undo jump from the Q10UNDO lines (CURCUMA_REACT_Q10=1, gfnff_method.cpp).

At each undo of a formation (finishTransition, revert) the diagnostic evaluates, at the same geometry:
  e0      all corners before the undo (the logged 'energy before')
  e_mid   after endTransition, before the slot regeneration: the stored corner the undo returns to (blended with the
          other transitions in flight); e_mid - e0 = weight of the dropped corners (0 when s = 0 exactly)
  e_nc    e_mid with the fading-well copy of the undone pair removed from that corner (copy = 1 if it had one)
  e_hb    e_nc with the corner's HB/XB lists and bond-HB data re-detected now on the corner's own topology snapshot
  e1      after the regeneration (the logged 'energy after')
Columns d_copy = e_nc - e_mid, d_hb = e_hb - e_nc, d_rest = e1 - e_hb, total = e1 - e0 (kcal/mol), with the bond and
hbond term parts of d_copy / d_hb. Per arm directory: sums and medians, split by copy = 0/1, n = number of undo lines
(master and frag-ensemble variant instances alike).
usage: python3 q10_undo.py RUNDIR|ARMDIR [...]
"""
import glob, os, re, sys
import numpy as np

ANSI = re.compile(r'\x1b\[[0-9;]*m')


def lines(d):
    out = []
    for f in glob.glob(f'{d}/md.log') + glob.glob(f'{d}/*/md.log'):
        for l in ANSI.sub('', open(f, errors='replace').read()).splitlines():
            l = re.sub(r'^\[[A-Z]+\]\s*', '', l)
            if l.startswith('Q10UNDO '):
                p = l.split()
                kv = dict(zip(p[3::2], p[4::2]))
                out.append({k: float(v) for k, v in kv.items()})
    return out


def report(name, U):
    if not U:
        print(f'{name}: no Q10UNDO lines'); return
    keys = ['mid', 'copy', 'copy_bond', 'hb', 'hb_hbond', 'hb_bond', 'rest', 'total']
    print(f'{name}: n {len(U)} undos, with copy {sum(1 for u in U if u["has_copy"] > 0)}')
    for sel, lab in ((lambda u: True, 'all'), (lambda u: u['has_copy'] > 0, 'copy=1'), (lambda u: u['has_copy'] == 0, 'copy=0')):
        S = [u for u in U if sel(u)]
        if not S:
            continue
        print(f'  {lab:7s} n {len(S):5d} ' + ' '.join(
            f'{k} sum {sum(u[k] for u in S):+8.3f} med {np.median([u[k] for u in S]):+.4f}' for k in keys))


for a in sys.argv[1:]:
    runs = sorted(glob.glob(f'{a}/*_s*')) or [a]
    allU = []
    for r in runs:
        U = lines(r)
        allU += U
        report(f'  {os.path.basename(r)}', U)
    if len(runs) > 1:
        report(os.path.basename(a.rstrip('/')), allU)
