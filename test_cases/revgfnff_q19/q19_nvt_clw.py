#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q19 part d; AI-generated, machine-run only, not reviewed).
"""Q19 part d: the Q12b B3 react NVT protocol (q10_nvt.py -> q9_nvt.py -> q5_md.py: cl_w30 / h3o_w30, 2000 K, 2 ps, csvr 10 fs,
harmonic spheric wall, dt 0.25 fs, ensemble + proton assignment, CURCUMA_REACT_EVENTLOG=1) with the five Q19 arms
(B0 = Q12b WSccue). One run per call, as q14_nvt_clw.py:
  systemd-run --user --scope -p MemoryMax=16G python3 q19_nvt_clw.py --curcuma BIN --structs ../revgfnff_q7/structs
      --arms B0Xh --systems cl_w30:-1 --seeds 42 --jobs 1 --out runs_d/B0Xh_cl_w30_42"""
import os, runpy, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q12')); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q5'))
import q5_md  # noqa: E402
B0 = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
      '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
V1A = ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']
XH = ['-gfnff.rev_well_tail_match_skip_h', 'true']
SPLIT = ['-gfnff.react_frag_heavy_split_blend', 'true']
q5_md.ARMS.update({'B0': B0, 'B0Xh': B0 + XH, 'V1a': B0 + V1A, 'V1aXh': B0 + V1A + XH, 'V1aXhS': B0 + V1A + XH + SPLIT})
os.environ['CURCUMA_REACT_EVENTLOG'] = '1'
if __name__ == '__main__':
    sys.modules['q5_md'] = q5_md
    runpy.run_path(os.path.join(HERE, '..', 'revgfnff_q10', 'q10_nvt.py'), run_name='__main__')
