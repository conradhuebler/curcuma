#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q14 criterion K2; AI-generated, machine-run only, not reviewed).
"""K2: the Q12b B3 react NVT protocol (test_cases/revgfnff_q12/q12b_nvt.py -> q10_nvt.py, cl_w30 / h3o_w30, 2000 K, 2 ps)
with the arm WSccueS = WSccue (= B0) + react_frag_heavy_split_blend true. One run per call, as in Q12b:
  systemd-run --user --scope -p MemoryMax=16G python3 q14_nvt_clw.py --curcuma BIN --structs ../revgfnff_q7/structs
      --arms WSccueS --systems cl_w30:-1 --seeds 42 --jobs 1 --out runs_clw/WSccueS_cl_w30_42"""
import os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__))
Q12 = os.path.join(HERE, '..', 'revgfnff_q12')
sys.path.insert(0, Q12); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q5'))
import q5_md  # noqa: E402
W = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H']
CC = ['-gfnff.react_corner_consistent', 'true']
UE = ['-gfnff.react_undo_energy_consistent', 'true']
SW = ['-gfnff.react_frag_heavy_split_blend', 'true']
q5_md.ARMS.update({'WSccue': W + CC + UE, 'WSccueS': W + CC + UE + SW})
os.environ['CURCUMA_REACT_EVENTLOG'] = '1'
if __name__ == '__main__':
    sys.modules['q5_md'] = q5_md
    runpy.run_path(os.path.join(HERE, '..', 'revgfnff_q10', 'q10_nvt.py'), run_name='__main__')
