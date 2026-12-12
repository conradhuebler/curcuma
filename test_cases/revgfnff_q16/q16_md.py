#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q16 K3; AI-generated, machine-run only, not reviewed).
"""K3 of Q16: the Q13 NVE protocol (../revgfnff_q13/q13_md.py, imported unchanged) with two extra arms:
B0X = B0 + rev_well_tail_match true; B0XV = B0X + V1a + rev_anion_bond_factor (value from --factor, reported only).
usage: python3 q16_md.py BIN --arms B0,B0X --systems amide_w30,mamide_w25 --seeds 42,43,44 --out runs_md [--analyze] [--factor N:1.0,P:1.0]"""
import importlib.util, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('q13md', f'{HERE}/../revgfnff_q13/q13_md.py'); M = importlib.util.module_from_spec(_s)
sys.modules['q13md'] = M; _s.loader.exec_module(M)
fac = 'N:1.0,P:1.0'
if '--factor' in sys.argv:
    i = sys.argv.index('--factor'); fac = sys.argv[i + 1]; del sys.argv[i:i + 2]
M.ARMS['B0X'] = M.B0 + ['-gfnff.rev_well_tail_match', 'true']
M.ARMS['B0XV'] = M.ARMS['B0X'] + M.V1A + ['-gfnff.rev_anion_bond_factor', fac]
M.main()
