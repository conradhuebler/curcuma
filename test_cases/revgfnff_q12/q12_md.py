#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 18, 2026, RWP8 Q12; AI-generated, machine-tested only).
"""Q12 runner: react NVE of the Q8-Q11 protocol (test_cases/revgfnff_q9/q9_md.py: Q7 eq start states at 800 K, Q8 BASE
flags, 5 ps, csv row every 0.25 fs, 1 thread, cl_w30 / h3o_w30, seeds 42-44; the restart file sets dt 0.25 fs, check the
log line 'time_step'). Every arm logs its react events (CURCUMA_REACT_EVENTLOG=1, REACT_EV with instance tag; printing only).
  off     no switch (Q8 E0 flags)
  W       -gfnff.react_contact_window_pair true
  Wcc     W + react_corner_consistent
  Wccue   Wcc + react_undo_energy_consistent
  cc      react_corner_consistent alone (switch-off log check against the Q11 runs_new/cce logs, 1 ps)
usage: python3 q12_md.py --curcuma BIN [--jobs 1] [--arms off,W] [--out DIR] [--maxtime FS] [--systems ...] [--seeds ...]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q9'))
import q9_md  # noqa: E402

EV = {'CURCUMA_REACT_EVENTLOG': '1'}
W = ['-gfnff.react_contact_window_pair', 'true']
CC = ['-gfnff.react_corner_consistent', 'true']
UE = ['-gfnff.react_undo_energy_consistent', 'true']
q9_md.ARMS.clear()
q9_md.ARMS.update({'off': ([], EV), 'W': (W, EV), 'Wcc': (W + CC, EV), 'Wccue': (W + CC + UE, EV), 'cc': (CC, EV)})

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/runs']
    q9_md.main()
