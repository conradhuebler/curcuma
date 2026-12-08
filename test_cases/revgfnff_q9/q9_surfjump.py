#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP8 Q9; AI-generated, machine-tested only).
"""Attribution of the react NVE energy loss to state changes of the surface (CURCUMA_REACT_SURFJUMP=1 runs).

Each 'SURFJ call dE ...' line is the change of the energy surface in one call: E_new(x) - E_frozen_previous_state(x),
kcal/mol. Calls are classified by what happened in them: 'undo' (a finishTransition revert), 'complete', 'begin'
(begin or swap rebuild), 'fade' (fading-well removal), 'hb' (HB/XB re-detection only) - an 'hb' call within W calls
after an undo is 'hb_after_undo' -, 'none' (no counted event: D4/repulsion list refresh or frag-ensemble re-plan).
Per run: sum per class and per term, compared with Etot(end) - Etot(start) of the csv (kcal/mol).
Q9UNDO lines: H-bond triples of the undone pair in the corner the undo returns to ('ret_pair'), in the formed slot
('slot_pair') and after the regeneration ('new_pair').
usage: python3 q9_surfjump.py RUNDIR [RUNDIR ...] [--window 20]
"""
import argparse, glob, os, re, sys
from collections import defaultdict
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q8'))
from q8_analyze import ANSI, EH, csv_rows  # noqa: E402

TERMS = ['bond', 'angle', 'tors', 'inv', 'brep', 'nbrep', 'coul', 'disp', 'hbond', 'over', 'batm', 'rest']


def parse(d, window):
    cls = defaultdict(lambda: {'n': 0, 'dE': 0.0, **{t: 0.0 for t in TERMS}})
    last_undo = -10**9
    undo = []
    for l in ANSI.sub('', open(f'{d}/md.log', errors='replace').read()).splitlines():
        l = re.sub(r'^\[[A-Z]+\]\s*', '', l)
        if l.startswith('Q9UNDO '):
            p = l.split()
            kv = dict(zip(p[3::2], p[4::2]))
            undo.append({k: float(v) for k, v in kv.items()})
            continue
        if not l.startswith('SURFJ '):
            continue
        a, b = l.split('|')
        p = a.split()
        call, de = int(p[1]), float(p[2])
        kv = dict(zip(p[3::2], map(int, p[4::2])))
        tv = b.split()
        terms = {tv[i]: float(tv[i + 1]) for i in range(0, len(tv), 2)}
        if kv['rev'] > 0:
            c = 'undo'; last_undo = call
        elif kv['comp'] > 0:
            c = 'complete'
        elif kv['begin'] > 0:
            c = 'begin'
        elif kv['fade'] > 0:
            c = 'fade'
        elif kv['hb'] > 0:
            c = 'hb_after_undo' if call - last_undo <= window else 'hb'
        else:
            c = 'none'
        g = cls[c]
        g['n'] += 1; g['dE'] += de
        for t in TERMS:
            g[t] += terms.get(t, 0.0)
    return cls, undo


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dirs', nargs='+')
    ap.add_argument('--window', type=int, default=20)
    a = ap.parse_args()
    tot = defaultdict(lambda: {'n': 0, 'dE': 0.0, **{t: 0.0 for t in TERMS}})
    allundo = []
    for d in a.dirs:
        cls, undo = parse(d, a.window)
        allundo += undo
        try:
            t, e = csv_rows(d)
            detot = (e[-1] - e[0]) * EH
        except Exception:
            detot = float('nan')
        s = sum(g['dE'] for g in cls.values())
        print(f"{os.path.basename(os.path.dirname(d))}/{os.path.basename(d)}: Etot end-start {detot:+.2f}, sum SURFJ {s:+.2f}, "
              + ', '.join(f"{c} {g['n']}/{g['dE']:+.2f}" for c, g in sorted(cls.items())))
        for c, g in cls.items():
            T = tot[c]; T['n'] += g['n']; T['dE'] += g['dE']
            for t in TERMS:
                T[t] += g[t]
    print('\nsum over runs per class (kcal/mol): class n dE | ' + ' '.join(TERMS))
    for c, g in sorted(tot.items()):
        print(f"{c:14s} {g['n']:7d} {g['dE']:+9.2f} | " + ' '.join(f"{g[t]:+.2f}" for t in TERMS))
    if allundo:
        u = allundo
        n = len(u)
        has_ret = sum(1 for x in u if x['ret_pair'] > 0)
        has_slot = sum(1 for x in u if x['slot_pair'] > 0)
        has_new = sum(1 for x in u if x['new_pair'] > 0)
        print(f"\nQ9UNDO n {n}: pair triple in returned corner {has_ret}, in formed slot {has_slot}, after regeneration {has_new}")
        dn = np.array([x['new_nhb'] - x['ret_nhb'] for x in u])
        print(f"  HB triple count new - returned corner: median {np.median(dn):+.0f}, mean {dn.mean():+.2f}, >0 in {int((dn > 0).sum())}")
        de = np.array([x['dE'] for x in u if np.isfinite(x['dE'])])
        dh = np.array([x['dhb'] for x in u if np.isfinite(x['dE'])])
        print(f"  logged undo jump (kcal/mol): sum {de.sum():+.2f} median {np.median(de):+.4f}; HB part sum {dh.sum():+.2f}")


if __name__ == '__main__':
    main()
