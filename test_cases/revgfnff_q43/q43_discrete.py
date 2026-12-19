#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43; AI-generated, machine-run only, not reviewed).
"""Split the logged plan-change sum |dE| of verbosity-3 logs into 'discrete' lines (a weight of >= 0.1 enters or leaves in one call:
the window cannot be crossed that far in one MD step, measured max 0.055 for a smooth entry at 2000 K) and 'drift' lines (the rest:
one-call weight change D plus the first/last-call weight of entering/leaving keys). usage: q43_discrete.py LOG..."""
import sys, json
src = open(__file__.replace('q43_discrete.py', 'q43_f3_decomp.py')).read().split('\nres = {}')[0]; ns = {}; exec(src, ns)
out = {}
for path in sys.argv[1:]:
    cs = ns['calls'](path); disc = drift = 0.0; nd = 0
    for i in range(1, len(cs)):
        if cs[i]['plan'] is None or cs[i]['plan'] != cs[i]['plan']: continue
        p, c = cs[i - 1]['v'], cs[i]['v']
        w = max(sum(p[k][0] for k in p if k not in c), sum(c[k][0] for k in c if k not in p))
        if w >= 0.1: disc += abs(cs[i]['plan']); nd += 1
        else: drift += abs(cs[i]['plan'])
    name = path.split('/')[-2]; out[name] = dict(discrete=disc, n_discrete=nd, drift=drift)
    print(f'{name}: discrete {disc:.2f} kcal/mol (n {nd}), drift {drift:.2f} kcal/mol, discrete share {100*disc/max(disc+drift,1e-9):.1f} %')
json.dump(out, open('q43_discrete.json', 'w'), indent=1)
