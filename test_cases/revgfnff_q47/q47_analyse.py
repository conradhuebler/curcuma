#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q47; AI-generated, machine-run only, not reviewed).
"""Q47 analysis per PREREG.md. Part (a): metrics of q44_analyse.run for arms N, O, NU; part (c): q13_md.analyse drifts;
part (f): q47_fd.json. Writes q47_results.json and prints the tables."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ns = {'__file__': os.path.join(HERE, '..', 'revgfnff_q44', 'q44_analyse.py')}
src = open(ns['__file__']).read().split('\nseeds = list(range(100, 130))')[0]
exec(src, ns)   # run(), boot() of Q44, unchanged
run, boot = ns['run'], ns['boot']
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13'))
import q13_md as Q  # noqa: E402

out = {}
seeds = list(range(100, 130)); ARMS = ('N', 'O', 'NU', 'PNU')   # PNU: late arm (pre-merge binary), see report
res = {a: {s: run(f'{HERE}/runs_{a}/s{s}') for s in seeds if os.path.exists(f'{HERE}/runs_{a}/s{s}/rc')} for a in ARMS}
out['a_runs'] = {a: {str(s): v for s, v in res[a].items()} for a in ARMS}
KEYS = ('discrete', 'heavy', 'honly', 'raw', 'rebuild_sum', 'n_rebuild', 'n_discrete', 'clo')
print('part (a) cl_w30 2000 K NVT, n per arm:', {a: len(res[a]) for a in ARMS})
for a in ARMS:
    print(f"  {a:3s} " + " ".join(f"{k} {np.mean([r[k] for r in res[a].values()]):.2f}" for k in KEYS)
          + f" collapses {[s for s, r in res[a].items() if r['collapse']]}")
out['a_stats'] = {}
for x, y in (('N', 'O'), ('NU', 'O'), ('NU', 'N'), ('NU', 'PNU')):
    common = [s for s in seeds if s in res[x] and s in res[y]]
    if not common: continue
    for k in KEYS:
        d = np.array([res[x][s][k] - res[y][s][k] for s in common], float); lo, hi = boot(d)
        out['a_stats'][f'{x}-{y} {k}'] = dict(n=len(common), mean=float(d.mean()), lo=lo, hi=hi)
        print(f"  {x}-{y:2s} {k:12s} n={len(common)} mean {d.mean():+8.3f} CI [{lo:+.3f}, {hi:+.3f}]")
coll = {a: sum(r['collapse'] for r in res[a].values()) for a in ARMS}
st = out['a_stats']
out['R1'] = bool(st['N-O clo']['hi'] <= 1.0 and coll['N'] <= coll['O'])
out['R2'] = bool(st['NU-O clo']['hi'] <= 1.0 and coll['NU'] <= coll['O'])
print('R1 (N vs O):', out['R1'], ' R2 (NU vs O):', out['R2'], ' collapses', coll)

# part (c)
nve = {}
CARMS = ('N', 'O', 'NU', 'PN', 'PNU')
for a in CARMS:
    for sysn in ('amide_w30', 'mamide_w25'):
        for s in range(100, 110):
            wd = f'{HERE}/runs_c/{sysn}_{a}_s{s}'
            if os.path.exists(f'{wd}/done.json'):
                nve[(a, sysn, s)] = Q.analyse(json.load(open(f'{wd}/done.json')))
out['c_runs'] = {f'{a} {x} {s}': {k: v for k, v in r.items() if k in ('drift', 'collapse', 'master_rebuilds', 'plan_dEjump_abs', 't_end_fs')}
                 for (a, x, s), r in nve.items()}
print('part (c) NVE 1 ps, drift kcal/mol/ps')
for x in ('amide_w30', 'mamide_w25'):
    for a in CARMS:
        dr = [nve[(a, x, s)].get('drift', float('nan')) for s in range(100, 110) if (a, x, s) in nve]
        if not dr: continue
        dr = [nve[(a, x, s)].get('drift', float('nan')) for s in range(100, 110) if (a, x, s) in nve]
        print(f"  {x:10s} {a:3s} n={len(dr)} median {np.nanmedian(dr):+.3f} |median| {np.nanmedian(np.abs(dr)):.3f} max|d| {np.nanmax(np.abs(dr)):.2f} "
              f"collapses {sum(nve[(a, x, s)]['collapse'] for s in range(100, 110) if (a, x, s) in nve)}  per seed " + " ".join(f"{v:+.2f}" for v in dr))
    for p, q in (('N', 'O'), ('NU', 'N'), ('N', 'PN'), ('NU', 'PNU')):
        ss = [s for s in range(100, 110) if (p, x, s) in nve and (q, x, s) in nve and 'drift' in nve[(p, x, s)] and 'drift' in nve[(q, x, s)]]
        d = np.array([abs(nve[(p, x, s)]['drift']) - abs(nve[(q, x, s)]['drift']) for s in ss])
        if len(d):
            lo, hi = boot(d); out['a_stats'][f'c {x} {p}-{q} absdrift'] = dict(n=len(d), mean=float(d.mean()), lo=lo, hi=hi)
            print(f"  {x:10s} |drift| {p}-{q} n={len(d)} mean {d.mean():+.3f} CI [{lo:+.3f}, {hi:+.3f}] equal rows: "
                  f"{sum(1 for s in ss if nve[(p, x, s)]['drift'] == nve[(q, x, s)]['drift'])}")

# part (f)
if os.path.exists(f'{HERE}/q47_fd.json'):
    fd = json.load(open(f'{HERE}/q47_fd.json')); out['f'] = fd
    print('part (f) undo-call FD error, Eh/A')
    for r in fd:
        print(f"  {r['arm']:8s} seed {r['seed']} rc {r['rc']} n {len(r['fd'])}: " + " ".join(f"{v:.1e}" for _, v in r['fd']))
    s42 = {r['arm']: [v for _, v in r['fd']] for r in fd if r['seed'] == 42}
    no = s42.get('new_off', []); oo = s42.get('old_off', [])
    out['R3'] = bool(len(no) >= 6 and sum(v <= 1e-6 for v in no) >= 5)
    out['R3_negctl'] = bool(oo and max(oo) > 1e-4)
    print('R3:', out['R3'], f"({sum(v <= 1e-6 for v in no)} of {len(no)} <= 1e-6)", ' negative control old_off > 1e-4:', out['R3_negctl'])
json.dump(out, open(f'{HERE}/q47_results.json', 'w'), indent=1, default=float)
