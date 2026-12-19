#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q33; AI-generated). Controls of PREREG section 6.
import json, statistics
from q33_lib import *


dt = json.load(open(HERE + '/data_train.json')); dg = json.load(open(HERE + '/data_gmtkn.json'))
rec = lambda d, k: run_struct(d['xyz'][k], d['charge'][k], d.get('spin', {}).get(k, 0), key=k)
E = {k: rec(dt, k)['E'] for k in dt['xyz']}
print('M2 baseline b2 (review: 75.4, 102.0, 31.6, 101.9, 74.7):', ' '.join('%.1f' % (sum(c * E['M2/' + s] for s, c in co.items()) * K)
      for n, co, ref in [(r[0], {k[3:]: v for k, v in r[1].items()}, r[2]) for r in dt['rx'][:5]]))
# BH76 / RSE43 baseline MAD
Eg = {k: rec(dg, k)['E'] for k in dg['xyz']}
for s in ('BH76', 'RSE43', 'BH76RC', 'YBDE18', 'W4-11'):
    rows = [r for r in dg['rx'] if r[3] == s]
    err = [sum(c * Eg[k] for k, c in r[1].items()) * K - r[2] for r in rows]
    print(f'{s} n={len(rows)} b2 MAD {sum(map(abs, err)) / len(err):.2f} ME {sum(err) / len(err):+.2f}')
# verbosity: v0 energy vs v3 energy on 10 structures
keys = list(dt['xyz'])[:10] + list(dg['xyz'])[:10]
dev = []
for k in keys:
    d = dt if k in dt['xyz'] else dg
    dev.append(abs(e_v0(d['xyz'][k], d['charge'][k]) - rec(d, k)['E']) * K)
print(f'verbosity 0 vs 3: max |dE| {max(dev):.2e} kcal/mol over n={len(dev)} (v3 energy printed to 1e-8 Eh)')
# constant-shift check with an existing depth lever: rev_well_strength_ring3 0.12 -> 0.06 on ring bonds
for k in ('P/A2/first', 'P/A1/last', 'P/C/first', 'P/A2/last'):
    r = rec(dt, k); e1 = e_v0(dt['xyz'][k], dt['charge'][k]); e2 = e_v0(dt['xyz'][k], dt['charge'][k], ['-gfnff.rev_well_strength_ring3', '0.06'])
    # ring bonds: C-C bonds in a 3-ring of the bond graph
    adj = {}
    for b in r['bonds']: adj.setdefault(b[0], set()).add(b[1]); adj.setdefault(b[1], set()).add(b[0])
    pred = 0.0; nring = 0; maxst = 0
    for i, j, fc, dist, r0, bs in r['bonds']:
        if adj[i] & adj[j] and r['Z'][i] != 1 and r['Z'][j] != 1:
            # D = |k_b| g; g contains -p_ring3 -> -0.06 change in p_ring3 raises D by 0.06 |k_b| -> E falls by that
            pred -= 0.06 * abs(fc) * K; nring += 1; maxst = max(maxst, dist / r0)
    print(f'ring3 lever {k}: real dE {(e2 - e1) * K:+.4f}, emulated {pred:+.4f} kcal/mol ({nring} ring bonds, max r/r0 {maxst:.3f})')
