#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q38 preparation; AI-generated, machine-run only, not reviewed).
"""Q38 emulation on the Q37 structure set (GMTKN55 2462, MOR41 95, S30L-CI 90): which structures and reactions each X-H
tail-match variant would change, and the emulated GMTKN55 WTMAD-2 change against b2 (paired bootstrap as Q37: seed 1, 20000
repetitions, reactions as units, stratified by subset). usage: Q38_BIN=<copy of curcuma_b2> python3 q38_gmtkn.py [--jobs 2]"""
import argparse, json, os, sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q38_lib as L
sys.path.insert(0, os.path.join(L.ROOT, 'scripts')); sys.path.insert(0, os.path.join(L.ROOT, 'test_cases', 'revgfnff_q37'))
import gmtkn55_reactions as G  # noqa: E402
import run_q37 as Q  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument('--jobs', type=int, default=2); a = ap.parse_args()
T = Q.tasks(); print(len(T), 'structures', flush=True)
EB = {k: v['e'] for k, v in json.load(open(os.path.join(L.ROOT, 'test_cases', 'revgfnff_q37', 'energies_B.json'))).items()}


def one(t):
    key, txt, q, u = t
    rec = L.run_struct(txt, q, u)
    return key, rec['E'], (L.xh_terms(txt, rec) if rec['bonds'] else [])


with ThreadPoolExecutor(a.jobs) as ex:
    res = list(ex.map(one, T))
dev = max(abs(e - EB[k]) for k, e, _ in res if e is not None and EB.get(k) is not None)
print(f'control: max |E(this run) - E(Q37 arm B)| = {dev:.2e} Eh over {len(res)} structures', flush=True)
E0 = {k: e for k, e, _ in res}; TT = {k: t for k, _, t in res}
nstretch = sum(1 for k in TT if TT[k]); print('structures with an X-H bond beyond u = 0.20:', nstretch)

rx, _ = G.load_reactions(strict=False)
subs = sorted({r.subset for r in rx}); by = defaultdict(list)
for r in rx: by[r.subset].append(r)
refabs = {s: np.mean([abs(r.ref) for r in by[s]]) for s in subs}; mean_abs = np.mean([refabs[s] for s in subs])
nref = {s: len(by[s]) for s in subs}; fac = {s: nref[s] * mean_abs / refabs[s] for s in subs}; Ntot = sum(nref.values())


def errs(E):
    en = {k[8:]: v for k, v in E.items() if k.startswith('GMTKN55/')}
    return {s: np.array([np.nan if (v := G.evaluate(r, en)) is None else v - r.ref for r in by[s]]) for s in subs}


def wtmad(err): return sum(fac[s] * np.nanmean(np.abs(err[s])) for s in subs) / Ntot


rng = np.random.default_rng(1); NB = 20000
idx = {s: rng.integers(0, nref[s], size=(NB, nref[s])) for s in subs}
eb = errs(E0); w0 = wtmad(eb)
out = {'n_structures': len(T), 'control_max_dev_eh': dev, 'wtmad2_b2': w0, 'variants': {}}
print(f'b2 WTMAD-2 (this run) {w0:.3f} (Q37: 76.92)')
for v in L.VARIANTS:
    dE = {k: sum(L.weight(t, v) * t['dE'] for t in TT[k]) for k in TT}
    Ev = {k: (E0[k] + dE[k] / L.K if E0[k] is not None else None) for k in E0}
    ev = errs(Ev); wv = wtmad(ev)
    ds = np.zeros(NB)
    for s in subs:
        ok = np.isfinite(eb[s]) & np.isfinite(ev[s]); n = ok.sum()
        if n == 0: continue
        ii = idx[s][:, :n] % n
        ds += fac[s] * (np.abs(ev[s][ok])[ii].mean(1) - np.abs(eb[s][ok])[ii].mean(1))
    ds /= Ntot; ci = np.percentile(ds, [2.5, 97.5])
    persub = {s: float(np.nanmean(np.abs(ev[s])) - np.nanmean(np.abs(eb[s]))) for s in subs
              if np.nanmax(np.abs(ev[s] - eb[s])) > 1e-6}
    ch = {k: d for k, d in dE.items() if abs(d) > 1e-6}
    other = {grp: sum(1 for k in ch if k.startswith(grp)) for grp in ('GMTKN55/', 'MOR41/', 'S30LCI/')}
    out['variants'][v] = {'wtmad2': wv, 'd': wv - w0, 'ci95': list(map(float, ci)), 'changed_structures': other,
                          'subset_mad_change': persub, 'largest': sorted(ch.items(), key=lambda x: -abs(x[1]))[:25]}
    print(f'\n### {v}: WTMAD-2 {wv:.3f} change {wv - w0:+.3f} [{ci[0]:+.3f}, {ci[1]:+.3f}] kcal/mol; changed structures {other}')
    for s, d in sorted(persub.items(), key=lambda x: -abs(x[1])): print(f'   {s:10s} MAD change {d:+.3f} kcal/mol ({d * 4.184:+.3f} kJ/mol)')
json.dump(out, open(os.path.join(L.HERE, 'q38_gmtkn.json'), 'w'), indent=1)
