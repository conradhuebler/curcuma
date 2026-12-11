#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP8 Q12b; AI-generated, machine-tested only).
"""Q12b B1: the carried proton-transfer scans of q12_pt.py (test_cases/revgfnff_q6/g1_carried_scan.py, 7 systems, fwd/bwd,
react scan every call; metric = largest neighbour step of the difference curve to r2SCAN-3c after removing its mean) for
off and the F-H-skip arms WS / WScc / WSccue. Criterion (fixed before the runs): for clh2o, fh2o, ohh2o the largest step
of each arm, fwd and bwd, not larger than off (+0.01).
usage: python3 q12b_pt.py --curcuma BIN [--out DIR] [--jobs 6] [--modes fwd,bwd]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q6'))
import g1_carried_scan as G  # noqa: E402

base = G.A.VARS['b2_react']
WS = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H']
CC = ['-gfnff.react_corner_consistent', 'true']
UE = ['-gfnff.react_undo_energy_consistent', 'true']
G.VARS.clear()
G.VARS.update({'off': base, 'WS': base + WS, 'WScc': base + WS + CC, 'WSccue': base + WS + CC + UE})

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/pt_b']
    if '--modes' not in sys.argv:
        sys.argv += ['--modes', 'fwd,bwd']
    G.main()
