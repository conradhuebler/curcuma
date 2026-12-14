#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q Q31 hold-out 4). Appends prio-14 jobs to /home/conrad/src/curcuma_branches/revgfnff/_q0_orca/manifest.json
# (copy of gen/make_inputs_p13.py): 38 anions x (A-, HA): r2SCAN-3c Opt+Freq (H14_<id>_<A|HA>) + DLPNO-CCSD(T) SP (X_dlpno_H14_...), keywords as
# docs/REV_GFNFF_Q30_HOLDOUT4_PREREG_2026-12-13.md section 3. Start geometry = structures/<id>_<A|HA>/xtbopt.xyz. Idempotent.
import os, json, shutil
Q0 = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca'
HERE = os.path.dirname(os.path.abspath(__file__))
R2 = 'r2SCAN-3c TightSCF'; HIRSH = '%output Print[P_Hirshfeld] 1 end'
DLKW = 'DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF'
bak = f'{Q0}/manifest_before_p14.json'
if not os.path.exists(bak): shutil.copyfile(f'{Q0}/manifest.json', bak)
man = json.load(open(f'{Q0}/manifest.json')); jobs = man['jobs']; have = {j['id'] for j in jobs}; pairs = []
for s in json.load(open(f'{HERE}/species.json')):
    pr = {'id': s['id'], 'label': s['label'], 'site': s['site'], 'tag': s['tag']}
    for role, suf, q in (('anion', 'A', s['charge_A']), ('acid', 'HA', s['charge_HA'])):
        tag = f"{s['id']}_{suf}"; src = f'{HERE}/structures/{tag}/xtbopt.xyz'; dst = f'{Q0}/geom/p14_{tag}.xyz'
        L = open(src).read().splitlines(); n = int(L[0]); open(dst, 'w').write(f'{n}\n{tag}\n' + '\n'.join(L[2:2 + n]) + '\n')
        d = s[suf]; sid = f'H14_{tag}'; pr[role + '_job'] = sid
        if sid not in have:
            have.add(sid)
            jobs.append(dict(id=sid, cls='H14_species', prio=14, kind='opt_freq', charge=q, mult=1, kw=R2 + ' Opt Freq Hirshfeld', blocks=[HIRSH],
                geom={'xyz': f'geom/p14_{tag}.xyz'}, est=int(d['core_s_optfreq']), nprocs=1, deps=[], note='Q31 hold-out 4'))
            jobs.append(dict(id=f'X_dlpno_{sid}', cls='X_H14_dlpno', prio=14, kind='sp', charge=q, mult=1, kw=DLKW, blocks=[], deps=[sid],
                geom={'from_job': sid, 'file': 'inp.xyz'}, est=int(d['core_s_dlpno']), nprocs=1, note='DLPNO-CCSD(T) on the r2SCAN-3c minimum (Q31 hold-out 4)'))
    pairs.append(pr)
man['p14_added'] = '2026-12-13'
json.dump(man, open(f'{Q0}/manifest.json', 'w'), indent=1); json.dump({'pairs': pairs}, open(f'{Q0}/p14_species.json', 'w'), indent=1)
print('jobs now', len(jobs), 'pairs', len(pairs))
