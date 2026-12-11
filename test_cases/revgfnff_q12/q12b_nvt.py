#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP8 Q12b; AI-generated, machine-tested only).
"""Q12b B3: the react NVT protocol of q12_nvt.py (Q10/Q11/Q12 A4: cl_w30 / h3o_w30, 2000 K, 2 ps, csvr 10 fs, harmonic
spheric wall, dt 0.25 fs, ensemble + proton assignment, seeds 42-44, CURCUMA_REACT_EVENTLOG=1) with the arms WS, WScc,
WSccue of q12b_md.py (react_contact_window_pair + skip F-H). One run per call (own memory scope), as in Q12:
  systemd-run --user --scope -p MemoryMax=16G python3 q12b_nvt.py --curcuma BIN --structs ../revgfnff_q7/structs
      --arms WSccue --systems cl_w30:-1 --seeds 42 --jobs 1 --out nvt_b/WSccue_cl_w30_42
"""
import os, runpy, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q5'))
import q5_md  # noqa: E402

W = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H']
CC = ['-gfnff.react_corner_consistent', 'true']
UE = ['-gfnff.react_undo_energy_consistent', 'true']
q5_md.ARMS.update({'WS': W, 'WScc': W + CC, 'WSccue': W + CC + UE})
os.environ['CURCUMA_REACT_EVENTLOG'] = '1'

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/nvt_b']
    if '--arms' not in sys.argv:
        sys.argv += ['--arms', 'WS,WScc,WSccue']
    sys.modules['q5_md'] = q5_md
    runpy.run_path(os.path.join(HERE, '..', 'revgfnff_q10', 'q10_nvt.py'), run_name='__main__')
