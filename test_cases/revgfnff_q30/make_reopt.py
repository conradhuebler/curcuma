#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q31 hold-out 4, copy of gen/make_inputs_p12b.py). For every ok A9_* Opt+Freq job with imaginary modes: appends H14b_<name> = re-optimisation
# from a start displaced along the imaginary normal mode(s) (inp.hess of the saddle, amplitude 0.25 Angstrom (RMS over atoms 0.25/sqrt(N)
# per mode) as in P8/A8b where a symmetry-broken start was used), and its DLPNO job X_dlpno_H14b_<name>. The saddle jobs stay in the manifest.
# p9_species.json: the pair then points to the A9b job (key 'ion_job'/'neutral_job'; the old id is kept as 'ion_job_saddle').
# A job with imaginary modes after the second optimisation is reported, not replaced again. Idempotent.
import os, re, json, shutil, numpy as np
ROOT = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca'
R2 = 'r2SCAN-3c TightSCF'; HIRSH = '%output Print[P_Hirshfeld] 1 end'
DLKW = 'DLPNO-CCSD(T) aug-cc-pVTZ aug-cc-pVTZ/C RIJCOSX AutoAux TightPNO TightSCF'
AMP = 0.25


def read_hess(path):
    L = open(path).read().splitlines(); out = {}
    i = [k for k, l in enumerate(L) if l.strip() == '$vibrational_frequencies'][0]; n = int(L[i + 1]); fr = [float(L[i + 2 + k].split()[1]) for k in range(n)]
    i = [k for k, l in enumerate(L) if l.strip() == '$normal_modes'][0]; dim = int(L[i + 1].split()[0]); M = np.zeros((dim, dim)); k = i + 2
    while k < len(L) and L[k].strip() and not L[k].startswith('$'):
        cols = [int(x) for x in L[k].split()]; k += 1
        for r in range(dim):
            v = L[k + r].split(); M[r, cols] = [float(x) for x in v[1:]]
        k += dim
    return np.array(fr), M


def main():
    man = json.load(open(f'{ROOT}/manifest.json')); jobs = man['jobs']; have = {j['id'] for j in jobs}; byid = {j['id']: j for j in jobs}
    changed = {}
    for j in list(jobs):
        if not (j['id'].startswith('H14_') and j['kind'] == 'opt_freq'): continue
        rp = f'{ROOT}/jobs/{j["id"]}/result.json'
        if not os.path.exists(rp): continue
        r = json.load(open(rp))
        if not r.get('ok') or not r.get('n_imag'): continue
        fr, M = read_hess(f'{ROOT}/jobs/{j["id"]}/inp.hess')
        geo = r['geometry']; X = np.array([g[1:] for g in geo], float); n = len(geo)
        D = np.zeros(3 * n)
        for k in np.where(fr < -1.0)[0]: D += M[:, k] / np.linalg.norm(M[:, k])
        X1 = X + AMP * (D / max(1e-9, np.sqrt((D.reshape(-1, 3) ** 2).sum(1).max()))).reshape(-1, 3)
        name = j['id'][4:]; p = f'geom/p14b_{name}.xyz'
        open(f'{ROOT}/{p}', 'w').write(f'{n}\n{name} displaced along {int((fr < -1).sum())} imaginary mode(s) of {j["id"]}\n' + ''.join(f'{geo[i][0]} {X1[i][0]:.6f} {X1[i][1]:.6f} {X1[i][2]:.6f}\n' for i in range(n)))
        sid = f'H14b_{name}'
        if sid not in have:
            have.add(sid); jobs.append(dict(id=sid, cls='H14_species', prio=14, kind='opt_freq', charge=j['charge'], mult=1, kw=j['kw'], blocks=j['blocks'], geom={'xyz': p}, est=j['est'], nprocs=1, deps=[],
                                            note=f're-optimisation from a start displaced along the imaginary mode(s) of {j["id"]} ({int((fr < -1).sum())} imaginary modes)'))
            have.add(f'X_dlpno_{sid}'); jobs.append(dict(id=f'X_dlpno_{sid}', cls='X_H14_dlpno', prio=14, kind='sp', charge=j['charge'], mult=1, kw=DLKW, blocks=[], geom={'from_job': sid, 'file': 'inp.xyz'},
                                                         est=byid.get(f'X_dlpno_{j["id"]}', {}).get('est', 600), nprocs=1, deps=[sid], note='DLPNO on the re-optimised minimum (P9b)'))
        changed[j['id']] = sid
    json.dump(man, open(f'{ROOT}/manifest.json', 'w'), indent=1)
    sp = json.load(open(f'{ROOT}/p14_species.json'))
    for p in sp['pairs']:
        for k in ('anion_job', 'acid_job'):
            if p[k] in changed: p[k + '_saddle'] = p[k]; p[k] = changed[p[k]]
    json.dump(sp, open(f'{ROOT}/p14_species.json', 'w'), indent=1)
    print('re-optimisation jobs:', changed)


main()
