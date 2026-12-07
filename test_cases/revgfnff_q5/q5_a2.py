#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 7, 2026, RWP-Q Q5; AI-generated, machine-tested only).
"""Q5: the A2 proton-transfer set (7 scans, 110 frames) of a2_proton_transfer.py with the Q5 opt-ins.

Reuses a2_proton_transfer.py (load_ref, run_all, evaluate, tables) with its own variant list:
  b2_react / b2_csr_react         = the F0.2 react arms (switches off, must equal F0.2 bitwise)
  *_x                             = + react_frag_proton_window_cross (part A)
  b2_ionxh, b2_ionh               = default -sp with rev_well_ionic_xh (part B) / the older rev_well_strength_ionic_h
  b2                              = default -sp (reference for part B)
usage: python3 q5_a2.py --curcuma BIN [--out DIR] [--jobs 8] [--vars a,b,...]
"""
import argparse, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q2b_evb')
import a2_proton_transfer as A

REACT, X = A.REACT, ['-gfnff.react_frag_proton_window_cross', 'true']
ALL = {
    'b2': ['-method', 'revgfnff'],
    'b2_react': ['-method', 'revgfnff'] + REACT,
    'b2_csr_react': ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true'] + REACT,
    'b2_react_x': ['-method', 'revgfnff'] + REACT + X,
    'b2_csr_react_x': ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true'] + REACT + X,
    'b2_ionh': ['-method', 'revgfnff', '-gfnff.rev_well_strength_ionic_h', 'true'],
    'b2_ionxh': ['-method', 'revgfnff', '-gfnff.rev_well_ionic_xh', 'true'],
    'b2_react_ionxh': ['-method', 'revgfnff', '-gfnff.rev_well_ionic_xh', 'true'] + REACT,
}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', required=True)
    ap.add_argument('--q0', default=os.path.normpath(f'{REPO}/../_q0_orca'))
    ap.add_argument('--out', default=f'{HERE}/a2')
    ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--vars', default='b2,b2_react,b2_csr_react,b2_react_x,b2_csr_react_x')
    a = ap.parse_args()
    A.VARS = {k: ALL[k] for k in a.vars.split(',')}
    os.makedirs(f'{a.out}/_tmp', exist_ok=True); A.Q.TMPROOT = f'{a.out}/_tmp'
    ref = A.load_ref(a.q0); cpath = f'{a.out}/sp_cache.json'
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    A.run_all(os.path.abspath(a.curcuma), ref, cache, cpath, a.jobs)
    R = A.evaluate(ref, cache); json.dump(R, open(f'{a.out}/a2_results.json', 'w'), indent=1)
    t = A.tables(R); open(f'{a.out}/a2_tables.txt', 'w').write(t); print(t)

if __name__ == '__main__':
    main()
