#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 18, 2026, RWP8 Q12; AI-generated, machine-tested only).
"""Q12 A5: the A2 proton-transfer scans with a CARRIED react topology (test_cases/revgfnff_q6/g1_carried_scan.py: one
calculator along the r2SCAN-3c frames, react scan every call, modes fwd / bwd; metric = largest neighbour step of the
difference curve to the reference after removing its mean, kcal/mol) for the arms off / W / Wcc of q12_md.py.
usage: python3 q12_pt.py --curcuma BIN [--out DIR] [--jobs 6] [--modes fwd,bwd]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q6'))
import g1_carried_scan as G  # noqa: E402

base = G.A.VARS['b2_react']
G.VARS.clear()
G.VARS.update({'off': base, 'W': base + ['-gfnff.react_contact_window_pair', 'true'],
               'Wcc': base + ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_corner_consistent', 'true']})

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/pt']
    if '--modes' not in sys.argv:
        sys.argv += ['--modes', 'fwd,bwd']
    G.main()
