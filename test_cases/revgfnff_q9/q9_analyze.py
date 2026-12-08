#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 9, 2026, RWP8 Q9; AI-generated, machine-tested only).
"""Acceptance A1/A3 of Q9 (docs/REV_GFNFF_Q9_UNDO_ENERGY_2026-12-09.md) on the react NVE arms of q9_md.py.

Per run the metrics of test_cases/revgfnff_q8/q8_analyze.run_metrics (drift = slope of a linear fit of Etot incl. wall,
kcal/mol/ps; 'REACT bond formed/broken' counts; Cl-O formations; sum of the logged rebuild dE_jump). Per arm: median
drift (n = 6) and median without Cl-O runs; event counts (sum and median of 'bond broken' = undo events) against a
reference arm (default Q8 E0). A1: median drift >= -2.11 kcal/mol/ps. A3: |median undo count / reference - 1| <= 0.30.
usage: python3 q9_analyze.py ARMDIR [ARMDIR ...] [--ref ARMDIR]
"""
import argparse, glob, os, statistics, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q8'))
from q8_analyze import run_metrics  # noqa: E402


def arm(d):
    rs = [run_metrics(x) for x in sorted(glob.glob(f'{d}/*_s*')) if glob.glob(f'{x}/**/*.md.csv', recursive=True)]
    return rs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('arms', nargs='+')
    ap.add_argument('--ref', default=os.path.join(HERE, '..', 'revgfnff_q8', 'runs', 'E0'))
    a = ap.parse_args()
    ref = arm(a.ref)
    ref_med_undo = statistics.median(r['n_broken'] for r in ref)
    print(f"reference {a.ref}: n {len(ref)}, median drift {statistics.median(r['drift'] for r in ref):+.2f}, "
          f"undo median {ref_med_undo} sum {sum(r['n_broken'] for r in ref)}, formed sum {sum(r['n_formed'] for r in ref)}")
    for d in a.arms:
        rs = arm(d)
        if not rs:
            continue
        for r in rs:
            print(f"  {os.path.basename(r['dir'])}: drift {r['drift']:+7.2f} dEtot {r['dEtot']:+7.1f} formed {r['n_formed']:5d} "
                  f"broken {r['n_broken']:5d} ClO {r['n_ClO']:3d} sum dE_jump {r['sum_jump_kcal']:+7.1f} t_end {r['t_end_fs']:.0f}")
        md = statistics.median(r['drift'] for r in rs)
        noclo = [r['drift'] for r in rs if r['n_ClO'] == 0]
        mu = statistics.median(r['n_broken'] for r in rs)
        print(f"{os.path.basename(d.rstrip('/'))}: n {len(rs)} median drift {md:+.2f} (w/o Cl-O {statistics.median(noclo) if noclo else float('nan'):+.2f}, "
              f"n {len(noclo)}) A1 {'met' if md >= -2.11 else 'MISSED'}; undo median {mu} sum {sum(r['n_broken'] for r in rs)} "
              f"(ratio {mu / ref_med_undo:.2f}) A3 {'met' if abs(mu / ref_med_undo - 1) <= 0.30 else 'MISSED'}; formed sum "
              f"{sum(r['n_formed'] for r in rs)}")


if __name__ == '__main__':
    main()
