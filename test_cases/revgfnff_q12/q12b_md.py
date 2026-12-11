#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP8 Q12b; AI-generated, machine-tested only).
"""Q12b runner: the react NVE of q12_md.py (Q8-Q11 protocol, Q7 eq start states at 800 K, 5 ps, dt 0.25 fs from the
restart, cl_w30 / h3o_w30, seeds 42-44, CURCUMA_REACT_EVENTLOG=1) with F-H taken out of the pair window
(-gfnff.react_contact_window_pair_skip F-H).
  WS      react_contact_window_pair true + skip F-H
  WScc    WS + react_corner_consistent
  WSccue  WScc + react_undo_energy_consistent
usage: python3 q12b_md.py --curcuma BIN [--jobs 1] [--arms WS] [--out DIR] [--maxtime FS] [--systems ...] [--seeds ...]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import q12_md  # noqa: E402  (fills q9_md.ARMS with the Q12 arms)

q9_md = q12_md.q9_md
WS = q12_md.W + ['-gfnff.react_contact_window_pair_skip', 'F-H']
q9_md.ARMS.update({'WS': (WS, q12_md.EV), 'WScc': (WS + q12_md.CC, q12_md.EV), 'WSccue': (WS + q12_md.CC + q12_md.UE, q12_md.EV)})

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/runs_b']
    q9_md.main()
