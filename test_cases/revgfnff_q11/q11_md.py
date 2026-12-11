#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 17, 2026, RWP8 Q11; AI-generated, machine-tested only).
"""Q11 runner: react NVE of the Q8/Q9/Q10 protocol (test_cases/revgfnff_q9/q9_md.py: Q7 eq start states at 800 K,
Q8 BASE flags, csv row every 0.25 fs, 1 thread, cl_w30 / h3o_w30, seeds 42-44; the restart file sets dt 0.25 fs, check
the log line 'time_step') with the Q11 arms. Event arms (suffix e) set CURCUMA_REACT_EVENTLOG=1 (REACT_EV lines).

  off / offe   no switch (Q8 E0 flags)
  cc / cce     -gfnff.react_corner_consistent true
  hs / hse     -gfnff.react_hbond_window_scale 0.78 (pre-registered, q11_ref_contacts.py)
  hscc / hscce hs + cc
  hsccue       hs + cc + react_undo_energy_consistent (A1 information arm)
  ccue         cc + react_undo_energy_consistent (Q10 C1, reference for A1)

usage: python3 q11_md.py --curcuma BIN [--jobs 1] [--arms offe,cce] [--out DIR] [--maxtime FS] [--systems ...] [--seeds ...]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q9'))
import q9_md  # noqa: E402

EV = {'CURCUMA_REACT_EVENTLOG': '1'}
CC = ['-gfnff.react_corner_consistent', 'true']
UE = ['-gfnff.react_undo_energy_consistent', 'true']
HS = ['-gfnff.react_hbond_window_scale', '0.78']
q9_md.ARMS.clear()
q9_md.ARMS.update({
    'off': ([], None), 'offe': ([], EV),
    'cc': (CC, None), 'cce': (CC, EV),
    'hs': (HS, None), 'hse': (HS, EV),
    'hscc': (HS + CC, None), 'hscce': (HS + CC, EV),
    'hsccue': (HS + CC + UE, None), 'ccue': (CC + UE, None),
})

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/runs']
    q9_md.main()
