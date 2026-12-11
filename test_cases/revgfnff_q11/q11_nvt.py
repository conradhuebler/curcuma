#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 17, 2026, RWP8 Q11; AI-generated, machine-tested only).
"""Acceptance A4 of Q11: the react NVT protocol of Q10 A4 (test_cases/revgfnff_q10/q10_nvt.py -> q9_nvt.py -> q5_md.py:
cl_w30 / h3o_w30, 2000 K, 2 ps, csvr 10 fs, harmonic spheric wall, dt 0.25 fs, ensemble + proton assignment, seeds 42-44)
with the arm 'hscc' (-gfnff.react_hbond_window_scale 0.78 + react_corner_consistent). The 'off' arm is the Q10 run
test_cases/revgfnff_q10/nvt_off (binary with the switch absent = HEAD, bitwise equal in 11 react NVE runs of Q11).
usage: python3 q11_nvt.py --curcuma BIN --structs ../revgfnff_q7/structs [--jobs 6] [--out DIR]
"""
import os, runpy, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q5'))
import q5_md  # noqa: E402

q5_md.ARMS['hscc'] = ['-gfnff.react_hbond_window_scale', '0.78', '-gfnff.react_corner_consistent', 'true']

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/nvt_hscc']
    if '--arms' not in sys.argv:
        sys.argv += ['--arms', 'hscc']
    sys.modules['q5_md'] = q5_md
    runpy.run_path(os.path.join(HERE, '..', 'revgfnff_q10', 'q10_nvt.py'), run_name='__main__')
