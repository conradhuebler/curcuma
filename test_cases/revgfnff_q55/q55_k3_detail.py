#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 K3 detail: per-reaction errors of IL16 and of the BH76 reactions that contain a structure moved by the switch,
without and with -gfnff.frag_charge_counterion (reactions and references of scripts/gmtkn55_reactions.py).
usage: python3 q55_k3_detail.py --bin BIN --root /path/to/revgfnff/curcuma        -> runs/k3_detail.json"""
import argparse, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import q55_lib as L

ap = argparse.ArgumentParser(); ap.add_argument('--bin', required=True); ap.add_argument('--root', required=True); a = ap.parse_args()
sys.path.insert(0, os.path.join(a.root, 'scripts'))
import gmtkn55_reactions as GR  # noqa: E402
SW = ['-gfnff.frag_charge_counterion', 'true']
ARMS = {'gfnff': ['-method', 'gfnff'], 'gfnff_ci': ['-method', 'gfnff'] + SW, 'rev': ['-method', 'revgfnff'], 'rev_ci': ['-method', 'revgfnff'] + SW}
rx = GR.load_reactions(['IL16', 'BH76'])[0]
structs = {}
for r in rx:
    for s in r.species:
        d = GR.structure_dir(r.subset); q, u = GR.structure_meta(d, s)
        structs[f'{d}/{s}'] = (str(GR.TESTSET / d / s / 'struc.xyz'), q, u)
jobs = [(k, arm) for k in structs for arm in ARMS]
with ThreadPoolExecutor(10) as ex:
    res = list(ex.map(lambda j: L.sp(os.path.abspath(a.bin), structs[j[0]][0], structs[j[0]][1], ARMS[j[1]], u=structs[j[0]][2]), jobs))
E = {arm: {} for arm in ARMS}
for (k, arm), r in zip(jobs, res): E[arm][k] = r.get('E')
out = {}
for sub in ('IL16', 'BH76'):
    rows = []
    for r in [x for x in rx if x.subset == sub]:
        e = {arm: (GR.evaluate(r, E[arm]) - r.ref) for arm in ARMS}
        rows.append(dict(label=r.label, ref=r.ref, **e))
    out[sub] = rows
    for base, on in (('gfnff', 'gfnff_ci'), ('rev', 'rev_ci')):
        ch = [x for x in rows if abs(x[on] - x[base]) > 1e-9]
        print(f"{sub} {on}: MAD {np.mean([abs(x[base]) for x in rows]):.3f} -> {np.mean([abs(x[on]) for x in rows]):.3f} (n {len(rows)}), changed {len(ch)}; "
              f"changed only: MAD {np.mean([abs(x[base]) for x in ch]):.2f} -> {np.mean([abs(x[on]) for x in ch]):.2f}")
        for x in ch: print(f"    {x['label'][:60]:60s} ref {x['ref']:8.2f}  err {x[base]:+9.2f} -> {x[on]:+9.2f}")
json.dump(out, open(f'{L.RUNS}/k3_detail.json', 'w'), indent=1)
