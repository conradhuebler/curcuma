#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 18, 2026, RWP8 Q12; AI-generated, machine-tested only).
"""Q12 A5 (real transfer stays possible): the Q11 Cl-(H2O) cluster protocol (test_cases/revgfnff_q11/q11_cluster.py:
r2SCAN-3c minimum ../_q0_orca/jobs/A2_min_clh2o/inp.xyz, charge -1, NVT csvr 10 fs, 800 K, 1 ps, dt 0.25 fs, fresh
velocities, seeds 42-44, harmonic spheric wall, topology_mode react, CURCUMA_REACT_EVENTLOG=1) with the Q12 arms of q12_md.py.
usage: python3 q12_cluster.py --curcuma BIN [--arms off,W,Wcc] [--jobs 6] [--out DIR]
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q11'))
import q11_cluster  # noqa: E402  (imports q11_md, which fills q9_md.ARMS with the Q11 arms)
import q12_md  # noqa: E402  (imported after it: replaces them by the Q12 arms in the same q9_md module)

assert q11_cluster.q9_md is q12_md.q9_md and 'W' in q12_md.q9_md.ARMS
if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/cluster']
    if '--arms' not in sys.argv:
        sys.argv += ['--arms', 'off,W,Wcc']
    q11_cluster.main()
