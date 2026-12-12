#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q15 criterion P3; AI-generated, machine-run only, not reviewed).
"""P3 react MD: the Q13 NVT protocol (test_cases/revgfnff_q13/q13_md.py, imported unchanged; --v2 as q14_md.py: verbosity 2 so that
the FRAGENS plan-change lines are printed) with the arm V1kS = B0 + V1a + rev_anion_hyb_bond_keep true + react_frag_heavy_split_blend true.
usage: python3 q15_md.py BIN --arms V1kS --systems mamide_w25 --seeds 42 --nvt 800 --v2 --out runs_md   (one job per call)"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13'))
import q13_md as Q  # noqa: E402
SW = ['-gfnff.react_frag_heavy_split_blend', 'true']
BK = ['-gfnff.rev_anion_hyb_bond_keep', 'true']
Q.ARMS.update({'V1kS': Q.B0 + Q.V1A + BK + SW, 'V1k': Q.B0 + Q.V1A + BK})
if '--v2' in sys.argv:
    sys.argv.remove('--v2'); _b = Q.base; Q.base = lambda v: _b('2')
if __name__ == '__main__':
    Q.main()
