#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43; AI-generated, machine-run only, not reviewed).
"""Kind of every discrete plan change (q43_discrete.py rule, weight >= 0.1 in or out in one call): compare the base partition of the
dominant variant before and after; 'heavy merge/cut' if the partition of the non-hydrogens changed, else 'H only'; also the
charge carrier before/after. usage: q43_discrete_kind.py LOG..."""
import sys, os
from collections import Counter
src = open(__file__.replace('q43_discrete_kind.py', 'q43_f3_decomp.py')).read().split('\nres = {}')[0]; ns = {}; exec(src, ns)


def part(k):
    g = k.split('|q,')[0].split(',')[1:]; q = list(map(int, k.split('|q,')[1].split(',')))
    groups = {}
    for i, x in enumerate(g): groups.setdefault(int(x), []).append(i + 1)
    return {tuple(v) for v in groups.values()}, [tuple(groups[j + 1]) for j, v in enumerate(q) if v != 0]


for path in sys.argv[1:]:
    syms = [l.split()[0] for l in open(os.path.join(os.path.dirname(path), 'input.xyz')).read().splitlines()[2:] if l.strip()]
    lab = lambda g: ''.join(sorted(syms[a - 1] for a in g))
    cs = ns['calls'](path); kinds = Counter(); pairs = Counter(); sums = Counter()
    for i in range(1, len(cs)):
        if cs[i]['plan'] is None or cs[i]['plan'] != cs[i]['plan']: continue
        p, c = cs[i - 1]['v'], cs[i]['v']
        if max(sum(p[k][0] for k in p if k not in c), sum(c[k][0] for k in c if k not in p)) < 0.1: continue
        (Pp, cp), (Pc, cc) = part(max(p, key=lambda k: p[k][0])), part(max(c, key=lambda k: c[k][0]))
        ch = [g for g in Pp ^ Pc]
        hv = lambda P: {tuple(a for a in g if syms[a - 1] != 'H') for g in P} - {()}
        heavy = hv(Pp) != hv(Pc)   # the partition of the non-hydrogens changed (merge or cut)
        kd = 'heavy merge/cut' if heavy else 'H only'
        kinds[kd] += 1; sums[kd] += abs(cs[i]['plan'])
        pairs[' / '.join(sorted({lab(g) for g in ch if sum(1 for a in g if syms[a - 1] != 'H') > 1})) + f' | carrier {lab(cp[0]) if cp else "-"} -> {lab(cc[0]) if cc else "-"}'] += 1
    print(path.split('/')[-2], dict(kinds), {k: round(v, 1) for k, v in sums.items()}, dict(pairs.most_common(4)))
