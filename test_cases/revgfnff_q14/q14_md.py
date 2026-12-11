#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q14 criteria K1/K2; AI-generated, machine-run only, not reviewed).
"""Q14 react MD: the Q13 protocols (test_cases/revgfnff_q13/q13_md.py, imported unchanged) with two more arms:
   V1aS = B0 + V1a + react_frag_heavy_split_blend true      (K1)
   B0S  = B0 + react_frag_heavy_split_blend true            (K2 on the Q13 systems)
--v2: the NVT protocol at verbosity 2 instead of 1 (FRAGENS plan-change lines are printed only from verbosity 2 in MD;
no numerical path depends on the verbosity, checked by comparing trajectories with the Q13 verbosity-1 runs).
usage: python3 q14_md.py BIN --arms V1a,V1aS --systems mamide_w25 --seeds 42,43,44 --nvt 800 --v2 --out DIR  (one job)
       python3 q14_md.py BIN --analyze ... (q13 analysis + r(N1-C2) max; for mamide_w25 N1/C2 are the amide N and the methyl C)"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13')); sys.path.insert(0, HERE)
import q13_md as Q  # noqa: E402
SW = ['-gfnff.react_frag_heavy_split_blend', 'true']
Q.ARMS.update({'V1aS': Q.B0 + Q.V1A + SW, 'B0S': Q.B0 + SW})
if '--v2' in sys.argv:
    sys.argv.remove('--v2'); _b = Q.base; Q.base = lambda v: _b('2')
if __name__ == '__main__':
    Q.main()
