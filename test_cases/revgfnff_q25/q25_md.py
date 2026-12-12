#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q25; AI-generated, machine-run only, not reviewed).
"""Q25 part (c): one MD job of arm V1aK = B0 + V1a + rev_anion_hyb_bond_keep with the Q24 part-a protocol (q19_md.py part a).
usage: python3 q25_md.py BIN --seed N --temp T --out DIR"""
import argparse, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q19'))
import q19_md as M  # noqa: E402

KEEP = ['-gfnff.rev_anion_hyb_bond_keep', 'true']
M.Q.ARMS['V1aK'] = M.Q.B0 + M.Q.V1A + KEEP

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--temp', type=int, required=True); ap.add_argument('--out', required=True); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    _b = M.Q.base; M.Q.base = lambda v: _b('2')
    M.Q.job(os.path.abspath(a.curcuma), a.out, 'mamide_w25', 'V1aK', a.seed, a.temp, False)
