#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 18, 2026, RWP8 Q12; AI-generated, machine-tested only).
"""Acceptance A4 of Q12: the react NVT protocol of Q10/Q11 A4 (test_cases/revgfnff_q10/q10_nvt.py -> q9_nvt.py -> q5_md.py:
cl_w30 / h3o_w30, 2000 K, 2 ps, csvr 10 fs, harmonic spheric wall, dt 0.25 fs, ensemble + proton assignment, seeds 42-44).
Arms: off (no switch, rerun with the event log), W (react_contact_window_pair), Wcc (W + react_corner_consistent),
Wccue (Wcc + react_undo_energy_consistent). CURCUMA_REACT_EVENTLOG=1 is set for every run (printing only), so the
Cl-O begin distances can be read (q12_events.py). Collapse, dE_jump sums and variant-limit stops as in q10_nvt.py.
usage: python3 q12_nvt.py --curcuma BIN --structs ../revgfnff_q7/structs [--arms off,W,Wcc] [--systems cl_w30:-1]
       [--seeds 42] [--jobs 1] [--out DIR]
"""
import os, runpy, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q5'))
import q5_md  # noqa: E402

W = ['-gfnff.react_contact_window_pair', 'true']
CC = ['-gfnff.react_corner_consistent', 'true']
UE = ['-gfnff.react_undo_energy_consistent', 'true']
q5_md.ARMS.update({'W': W, 'Wcc': W + CC, 'Wccue': W + CC + UE})
os.environ['CURCUMA_REACT_EVENTLOG'] = '1'

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/nvt']
    if '--arms' not in sys.argv:
        sys.argv += ['--arms', 'off,W,Wcc']
    sys.modules['q5_md'] = q5_md
    runpy.run_path(os.path.join(HERE, '..', 'revgfnff_q10', 'q10_nvt.py'), run_name='__main__')
