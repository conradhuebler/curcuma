#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q17 K3; AI-generated, machine-run only, not reviewed).
"""K3 of Q17: the Q13 NVE protocol (../revgfnff_q13/q13_md.py, imported unchanged) with the arm B0Xh = B0 + rev_well_tail_match_skip_h true.
usage: python3 q17_md.py BIN --arms B0,B0Xh --systems amide_w30,mamide_w25 --seeds 42,43,44 --out runs_md [--analyze]"""
import importlib.util, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('q13md', f'{HERE}/../revgfnff_q13/q13_md.py'); M = importlib.util.module_from_spec(_s)
sys.modules['q13md'] = M; _s.loader.exec_module(M)
M.ARMS['B0Xh'] = M.B0 + ['-gfnff.rev_well_tail_match_skip_h', 'true']
M.main()
