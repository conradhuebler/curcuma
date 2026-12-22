#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 K2b: the 975 scorecard structures (test_cases/revgfnff_q2b_evb/f120_run.structures() of the revgfnff main checkout)
x arms {revgfnff, gfnff}: reference binary without the switch against the new binary with -gfnff.frag_charge_counterion
true (md5 of the -dump_gradient file). Every differing run is repeated at verbosity 2 and searched for the rule's log line.
K2a (switch off) is test_cases/revgfnff_q46/q46_k1_bitwise.py unchanged.
usage: python3 q55_k2.py --new BIN --root /path/to/revgfnff/curcuma [--jobs 8]      -> runs/k2b.json"""
import argparse, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

ION = {'F', 'Cl', 'Br', 'I', 'At', 'Li', 'Na', 'K', 'Rb', 'Cs', 'Fr'}
ap = argparse.ArgumentParser(); ap.add_argument('--new', required=True); ap.add_argument('--root', required=True)
ap.add_argument('--ref', default=L.REF); ap.add_argument('--jobs', type=int, default=8)
a = ap.parse_args()
sys.path.insert(0, os.path.join(a.root, 'test_cases', 'revgfnff_q2b_evb'))
import f120_run as F  # noqa: E402
st = F.structures()
ARMS = {'revgfnff': ['-method', 'revgfnff'], 'gfnff': ['-method', 'gfnff']}
SW = ['-gfnff.frag_charge_counterion', 'true']
jobs = [(s, arm, w) for s in st for arm in ARMS for w in ('ref', 'new')]


def one(j):
    s, arm, w = j
    return L.sp(os.path.abspath(a.ref if w == 'ref' else a.new), s[1], s[2], ARMS[arm] + (SW if w == 'new' else []), u=s[3])


with ThreadPoolExecutor(a.jobs) as ex: res = list(ex.map(one, jobs))
by = {}
for (s, arm, w), r in zip(jobs, res): by.setdefault((s[0], arm), {})[w] = r
smap = {s[0]: s for s in st}
equal = 0; failed = []; moved = []
for (sid, arm), d in by.items():
    r, n = d['ref'], d['new']
    if r.get('E') is None or n.get('E') is None: failed.append((sid, arm, r.get('rc'), n.get('rc'))); continue
    if r['md5'] == n['md5']: equal += 1; continue
    at, _ = L.rxyz(smap[sid][1])
    dg = float(np.abs(np.array(r['g']) - np.array(n['g'])).max()) if r['g'] and len(r['g']) == len(n['g']) else None
    moved.append(dict(id=sid, arm=arm, Q=smap[sid][2], spin=smap[sid][3], n=len(at), dE_kcal=(n['E'] - r['E']) * L.EH2KCAL, max_dg=dg,
                      has_ion_element=bool(set(at) & ION)))
for m in moved:   # second run: the rule's log line
    s = smap[m['id']]; log = f"{L.RUNS}/k2b_log_{m['id'].replace('/', '_')}_{m['arm']}.txt"
    L.sp(os.path.abspath(a.new), s[1], s[2], ARMS[m['arm']] + SW, u=s[3], keep_log=log)
    t = open(log).read()
    m['rule_line'] = 'frag_charge_counterion: atomic ions pre-assigned' in t
    os.remove(log)
bad = [m for m in moved if not m['has_ion_element'] or not m['rule_line']]
print(f'runs {len(by)}  equal {equal}  moved {len(moved)}  failed {len(failed)}  moved without ion element or rule line: {len(bad)}')
for m in sorted(moved, key=lambda m: (m['arm'], m['id'])):
    print(f"  {m['arm']:9s} {m['id']:28s} Q {m['Q']:+d} spin {m['spin']} n {m['n']:3d} dE {m['dE_kcal']:+10.3f} kcal/mol  rule line {m['rule_line']}")
for f in failed: print('  FAILED', f)
json.dump(dict(new=a.new, new_md5=L.md5(a.new), ref_md5=L.md5(a.ref), runs=len(by), equal=equal, moved=moved, failed=failed),
          open(f'{L.RUNS}/k2b.json', 'w'), indent=1)
