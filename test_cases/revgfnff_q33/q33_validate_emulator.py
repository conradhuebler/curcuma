#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q33; AI-generated). Late decision L2: validate the form-6 depth emulator against real runs
# with an existing depth lever: rev_well_strength_ionic 8 -> 16 (non-H bonds, D += 8 dchi^2) and + rev_well_strength_ionic_h true
# (X-H bonds except H-O get D = |k_b| + 8 dchi^2).
import json, statistics
from concurrent.futures import ThreadPoolExecutor
from q33_lib import *
NM = {1: 2.20, 5: 2.04, 6: 2.55, 7: 3.04, 8: 3.44, 9: 3.98, 14: 1.90, 15: 2.19, 16: 2.58, 17: 3.16, 33: 2.18, 34: 2.55, 35: 2.96, 53: 2.66}
dg = json.load(open(HERE + '/data_gmtkn.json')); dt = json.load(open(HERE + '/data_train.json'))
keys = [('g', k) for k in dg['xyz'] if k.split('/')[0] in ('RSE43', 'YBDE18', 'W4-11', 'BH76')] + [('t', k) for k in dt['xyz']]


def one(kk):
    src, k = kk; d = dg if src == 'g' else dt
    rec = run_struct(d['xyz'][k], d['charge'][k], d.get('spin', {}).get(k, 0), key=k)
    if not rec['bonds']: return None
    e0 = e_v0(d['xyz'][k], d['charge'][k]); e1 = e_v0(d['xyz'][k], d['charge'][k], ['-gfnff.rev_well_strength_ionic', '16'])
    e2 = e_v0(d['xyz'][k], d['charge'][k], ['-gfnff.rev_well_strength_ionic_h', 'true'])
    p1 = c1 = p2 = c2 = 0.0; smax = 0.0
    for b in rec['bonds']:
        zi, zj = rec['Z'][b[0]], rec['Z'][b[1]]
        if zi not in NM or zj not in NM: continue
        dd = 8.0 * (NM[zi] - NM[zj]) ** 2 / K
        if zi != 1 and zj != 1:   # lever 1: depth +dd on non-H bonds; D0 irrelevant for tail-matched bonds
            de, S, _ = bond_depth_dE(b, zi, zj, abs(b[2]) + 1.0 / K, abs(b[2]) + 1.0 / K + dd)
            p1 += de; c1 -= dd; smax = max(smax, S or 0.0)
        elif {zi, zj} != {1, 8}:   # lever 2: X-H (not H-O): D = kb -> kb + dd
            de, S, _ = bond_depth_dE(b, zi, zj, abs(b[2]), abs(b[2]) + dd)
            p2 += de; c2 -= dd; smax = max(smax, S or 0.0)
    return k, (e1 - e0) * K, p1 * K, c1 * K, (e2 - e0) * K, p2 * K, c2 * K, smax


with ThreadPoolExecutor(4) as ex:
    res = [r for r in ex.map(one, keys) if r]
json.dump(res, open(HERE + '/q33_emulator_validation.json', 'w'))
for lab, a, b, c in (('ionic 8->16 (non-H)', 1, 2, 3), ('ionic_h (X-H, not H-O)', 4, 5, 6)):
    dev_f = [abs(r[a] - r[b]) for r in res]; dev_c = [abs(r[a] - r[c]) for r in res]
    st = [r for r in res if r[7] > 0]
    dev_fs = [abs(r[a] - r[b]) for r in st]; dev_cs = [abs(r[a] - r[c]) for r in st]
    print(f'{lab}: n={len(res)}; form-6 emulator |dev| median {statistics.median(dev_f):.4f} max {max(dev_f):.3f}; constant shift median '
          f'{statistics.median(dev_c):.4f} max {max(dev_c):.3f} kcal/mol | structures with a bond beyond u=0.20 (n={len(st)}): emulator max '
          f'{max(dev_fs) if st else 0:.3f}, p95 {sorted(dev_fs)[int(0.95 * len(dev_fs))] if st else 0:.3f}; constant max {max(dev_cs) if st else 0:.3f}')
