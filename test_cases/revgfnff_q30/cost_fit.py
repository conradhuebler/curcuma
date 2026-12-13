#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q30 prereg): cost model of the hold-out ORCA jobs (H11, H12, H12b, H13) from result.json + out.log.
import os, re, json, glob, sys
import numpy as np
J = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca/jobs'
NBF = {'H': 23, 'C': 52, 'N': 52, 'O': 52, 'F': 52, 'Si': 75, 'P': 75, 'S': 75, 'Cl': 75}  # as counted by ORCA in the H11-H13 DLPNO logs (least squares, exact)
rows = []
for d in sorted(glob.glob(f'{J}/H1[123]*') + glob.glob(f'{J}/X_dlpno_H1[123]*')):
    rj = f'{d}/result.json'
    if not os.path.exists(rj): continue
    r = json.load(open(rj)); name = os.path.basename(d)
    log = open(f'{d}/out.log', errors='replace').read() if os.path.exists(f'{d}/out.log') else ''
    m = re.search(r'Number of basis functions\s+\.\.\.\s+(\d+)', log); nbf = int(m.group(1)) if m else None
    geo = r.get('geometry')
    if not geo:  # dlpno: geometry of the parent job
        p = f"{J}/{name.replace('X_dlpno_', '')}/result.json"; geo = json.load(open(p)).get('geometry') if os.path.exists(p) else None
    els = [a[0] for a in geo] if geo else []
    rows.append(dict(name=name, dlpno=name.startswith('X_dlpno'), set=re.search(r'H1[23]b?|H11', name).group(0), ok=r.get('ok'),
                     core_s=(r.get('wall_s') or 0) * (r.get('nprocs') or 1), nprocs=r.get('nprocs'), nheavy=sum(1 for e in els if e != 'H'),
                     natoms=len(els), nbf=nbf, nbf_calc=sum(NBF[e] for e in els), opt_cycles=r.get('opt_cycles')))
json.dump(rows, open(sys.argv[1], "w"), indent=0)
for s in ('H11', 'H12', 'H12b', 'H13'):
    for dl in (False, True):
        sub = [r for r in rows if r['set'] == s and r['dlpno'] == dl]
        if sub: print(f"{s} {'DLPNO' if dl else 'OptFreq'} n={len(sub)} core_h={sum(r['core_s'] for r in sub)/3600:.2f} max_h={max(r['core_s'] for r in sub)/3600:.2f} nprocs={sorted({r['nprocs'] for r in sub})} ok={sum(1 for r in sub if r['ok'])}")
dl = [r for r in rows if r['dlpno'] and r['core_s'] > 0]
chk = [r for r in dl if r['nbf']]; print('nbf calc == log:', sum(1 for r in chk if r['nbf'] == r['nbf_calc']), '/', len(chk))
for key, nm in (('nbf_calc', 'DLPNO core_s ~ Nbf^p'),):
    x = np.log([r[key] for r in dl]); y = np.log([r['core_s'] for r in dl]); p, a = np.polyfit(x, y, 1); res = y - (a + p * x)
    print(f'{nm}: p = {p:.2f}, a = {a:.3f}, n = {len(dl)}, sd log-res {res.std(ddof=2):.2f} (factor {np.exp(res.std(ddof=2)):.2f}), Nbf range {min(r[key] for r in dl)}-{max(r[key] for r in dl)}')
of = [r for r in rows if not r['dlpno'] and r['core_s'] > 0]
x = np.log([r['nbf_calc'] for r in of]); y = np.log([r['core_s'] for r in of]); p2, a2 = np.polyfit(x, y, 1); res2 = y - (a2 + p2 * x)
print(f'OptFreq core_s ~ Nbf(aTZ)^p: p = {p2:.2f}, a = {a2:.3f}, n = {len(of)}, sd log-res {res2.std(ddof=2):.2f}')
json.dump(dict(dlpno=[p, a, float(res.std(ddof=2))], optfreq=[p2, a2, float(res2.std(ddof=2))]), open(sys.argv[1].replace('.json', '_fit.json'), 'w'))
