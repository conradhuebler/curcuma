#!/usr/bin/env python3
# Claude Generated (Dec 7, 2026, RWP-Q F1.2b). Does a function of the anion atom's own quantities remove the spread of the
# proton-affinity (PA) error between anions of one element (F1.2: C 79.4, N 76.6, O 43.0, P 29.8 kcal/mol, b2)?
# Data: the 16 anions of _q0_orca/analyze_p8.py (DLPNO-CCSD(T)/aug-cc-pVTZ on r2SCAN-3c geometries, no new ORCA run).
# Per anion: curcuma -sp (b2, b2 + CSR) on anion and acid; PA error = (E_HA - E_A-)_curcuma - (E_HA - E_A-)_DLPNO, kcal/mol.
# Descriptors of the anion atom (the atom of the family element with the most negative Phase-2 charge, printed for check):
#   q2 (Phase-2 EEQ charge), qa (Phase-1 topology charge), CN (Phase-2 parameter block), Hyb (dxi table), sum of the
#   Phase-2 charges of its geometric first-shell neighbours, own Coulomb hardness term 1/2 A_ii q_i^2 (last Phase-2 system).
#   Sum of bond orders is not printed by curcuma -sp, not used.
# Models (fixed before the evaluation): M0 element constant; M1 + global b*q2; M2 + global b1*q2 + b2*q2^2; M3 = M1 + global
#   c*CN; M4 element constant + element slope in q2 (only elements with >= 3 anions: C, O).
# Evaluation: leave-one-anion-out; the element constant comes only from the other anions of the same element (an element
#   with one anion left has its constant fitted from that one; an element with none left = 'not predictable').
#   Global slopes are fitted jointly with the element constants on the remaining anions (least squares).
# Status: AI-generated, machine-run, not reviewed. usage: python3 f12b_anion_function.py [--curcuma BIN] [--q0 DIR]
import os, re, json, argparse, tempfile, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); KCAL = 627.509474
SETS = {
 'C': [('CN-', 'A1_ion_CN', 'A1h_mol_HCN'), ('CH3-', 'A8_CH3_m', 'A8_CH4'), ('HCC-', 'A8_HCC_m', 'A8_C2H2')],
 'N': [('NH2-', 'A1n_ion_NH2', 'A1h_mol_NH3'), ('CH3NH-', 'A8b_CH3NH_m', 'A1n_mol_CH3NH2')],
 'O': [('OH-', 'A1_ion_OH', 'A1h_mol_H2O'), ('CH3O-', 'A8_CH3O_m', 'A1_mol_CH3OH'), ('HCOO-', 'A8_HCOO_m', 'A8_HCOOH')],
 'S': [('SH-', 'A1_ion_SH', 'A1h_mol_H2S'), ('CH3S-', 'A8_CH3S_m', 'A1_mol_CH3SH')],
 'P': [('PH2-', 'A1n_ion_PH2', 'A1h_mol_PH3'), ('CH3PH-', 'A8b_CH3PH_m', 'A1n_mol_CH3PH2')],
 'F': [('F-', 'A1_ion_F', 'A1h_mol_HF')], 'Cl': [('Cl-', 'A1_ion_Cl', 'A1h_mol_HCl')],
 'Br': [('Br-', 'A1_ion_Br', 'A1h_mol_HBr')], 'I': [('I-', 'A1_ion_I', 'A1h_mol_HI')]}
VARIANTS = {'b2': ['-method', 'revgfnff'], 'b2_csr': ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true']}
RCOV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.63, 'F': 0.64, 'P': 1.11, 'S': 1.03, 'Cl': 0.99, 'Br': 1.14, 'I': 1.33}
ZSYM = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 15: 'P', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I'}


def dl(jid):
    return ('X_dlpnoI_' if jid.endswith(('_I', 'HI', 'CH3I')) else 'X_dlpno_') + jid


def load(q0, j):
    r = json.load(open(f'{q0}/jobs/{j}/result.json')); assert r.get('ok'), j; return r


def parse(s):
    s = re.sub(r'\x1b\[[0-9;]*m', '', s)
    m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s); res = {'E': float(m.group(1)) if m else None}
    blk = s.split('Phase 2 solution charges')[-2].split('Complete A matrix')[-1]
    rows = re.findall(r'Row\s+\d+:([^\n]*)', blk.split('RHS')[0])
    A = np.array([[float(v) for v in r.split()] for r in rows])
    res['q2'] = [float(v) for v in re.findall(r'q\(\s*\d+\)\s*=\s*(\S+)', s.split('Phase 2 solution charges')[-1].split('sum =')[0])]
    n = len(res['q2']); res['Aii'] = list(np.diag(A)[:n])
    res['qa'] = [float(v) for v in re.findall(r'EEQ_PHASE1_CHARGES:\s+\d+,\s+\d+,\s+(\S+)', s)][:n]
    res['cn'] = [float(v) for v in re.findall(r'Atom\s+\d+ \(Z=\s*\d+\): qa=.*?CN=\s*(\S+)', s)][-n:]
    hyb = re.findall(r'^\s+\d+ \|\s+\d+ \|\s+\S+ \| (\S+)\s+\|', s, re.M); res['hyb'] = hyb[-n:]
    return res


def run_sp(binary, args, geom, charge, tmp):
    d = tempfile.mkdtemp(prefix='f12b_', dir=tmp)
    try:
        open(f'{d}/s.xyz', 'w').write(f'{len(geom)}\n\n' + ''.join(f'{g[0]} {g[1]:.10f} {g[2]:.10f} {g[3]:.10f}\n' for g in geom))
        p = subprocess.run([binary, '-sp', 's.xyz', *args, '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '3'],
                           cwd=d, capture_output=True, text=True, timeout=600)
        return parse(p.stdout + p.stderr)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def fit_predict(train, test, model):
    """train/test: lists of dicts (el, err, q, cn). Returns prediction for test or None."""
    els = sorted({t['el'] for t in train})
    if test['el'] not in els: return None
    def feats(t):
        f = [1.0 if t['el'] == e else 0.0 for e in els]
        if model == 'M1': f += [t['q']]
        if model == 'M2': f += [t['q'], t['q'] ** 2]
        if model == 'M3': f += [t['q'], t['cn']]
        if model == 'M4': f += [t['q'] if t['el'] == e else 0.0 for e in els]
        return f
    if model == 'M4':
        if sum(t['el'] == test['el'] for t in train) < 2: return None  # element slope not determinable
        train = [t for t in train if t['el'] == test['el']]; els = [test['el']]
    X = np.array([feats(t) for t in train]); y = np.array([t['err'] for t in train])
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(np.array(feats(test)) @ c), c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', default=f'{HERE}/../../release_m/curcuma')
    ap.add_argument('--q0', default=f'{HERE}/../../../_q0_orca'); a = ap.parse_args()
    tmp = tempfile.mkdtemp(prefix='f12b_')
    jobs = {}
    for el, L in SETS.items():
        for lab, ion, hx in L:
            for jid, ch in ((ion, -1), (hx, 0)):
                jobs[jid] = (load(a.q0, jid)['geometry'], ch, load(a.q0, dl(jid))['energy_eh'])
    todo = [(v, j) for v in VARIANTS for j in jobs]
    with ThreadPoolExecutor(4) as ex:
        R = dict(zip(todo, ex.map(lambda t: run_sp(a.curcuma, VARIANTS[t[0]], jobs[t[1]][0], jobs[t[1]][1], tmp), todo)))
    shutil.rmtree(tmp, ignore_errors=True)
    data = {v: [] for v in VARIANTS}
    print('| el | anion | atom | q2 | qa | CN | Hyb | q(nb) | 1/2 A_ii q^2 [kcal] | err b2 | err b2+CSR |'); print('|' + '---|' * 11)
    for el, L in SETS.items():
        for lab, ion, hx in L:
            g = jobs[ion][0]; r = R[('b2', ion)]; q2 = np.array(r['q2'])
            idx = [i for i, x in enumerate(g) if x[0] == el]; i = min(idx, key=lambda k: q2[k])
            xyz = np.array([x[1:4] for x in g], float)
            nb = [k for k in range(len(g)) if k != i and np.linalg.norm(xyz[k] - xyz[i]) < 1.3 * (RCOV[g[k][0]] + RCOV[el])]
            desc = {'el': el, 'anion': lab, 'atom': i, 'q': float(q2[i]), 'qa': r['qa'][i], 'cn': r['cn'][i], 'hyb': r['hyb'][i],
                    'qnb': float(sum(q2[k] for k in nb)), 'hard': 0.5 * r['Aii'][i] * q2[i] ** 2 * KCAL}
            errs = []
            for v in VARIANTS:
                pa_ref = (jobs[hx][2] - jobs[ion][2]) * KCAL
                e = (R[(v, hx)]['E'] - R[(v, ion)]['E']) * KCAL - pa_ref
                data[v].append(dict(desc, err=e)); errs.append(e)
            print(f"| {el} | {lab} | {i} | {desc['q']:+.3f} | {desc['qa']:+.3f} | {desc['cn']:.2f} | {desc['hyb']} | "
                  f"{desc['qnb']:+.3f} | {desc['hard']:.1f} | {errs[0]:.1f} | {errs[1]:.1f} |")
    out = {'anions': data, 'models': {}}
    for v, D in data.items():
        multi = [t for t in D if sum(u['el'] == t['el'] for u in D) >= 2]
        for e in ('q', 'cn', 'qnb', 'hard', 'qa'):  # within-element correlation (element means removed), descriptive only
            dx = [t[e] - np.mean([u[e] for u in multi if u['el'] == t['el']]) for t in multi]
            dy = [t['err'] - np.mean([u['err'] for u in multi if u['el'] == t['el']]) for t in multi]
            print(f'{v}: within-element r(err, {e}) = {np.corrcoef(dx, dy)[0, 1]:+.2f} (n = {len(multi)}, 5 elements)')
        print(f'\n{v}: | model | n params (all 16) | LOO n predictable | LOO MAD | LOO max | spread in-sample (per element) | max spread | slope(s) |')
        for M in ('M0', 'M1', 'M2', 'M3', 'M4'):
            loo = []
            for k, t in enumerate(D):
                p = fit_predict(D[:k] + D[k + 1:], t, M)
                if p is not None: loo.append((t['el'], t['anion'], t['err'] - p[0]))
            if M == 'M4':
                spr = {}; slopes = {}
                for el in ('C', 'O'):
                    S = [t for t in D if t['el'] == el]; X = np.array([[1, t['q']] for t in S]); y = np.array([t['err'] for t in S])
                    c, *_ = np.linalg.lstsq(X, y, rcond=None); res = y - X @ c; spr[el] = float(res.max() - res.min()); slopes[el] = float(c[1])
                npar = 'C, O only: 4'
            else:
                els = sorted({t['el'] for t in D}); nsl = {'M0': 0, 'M1': 1, 'M2': 2, 'M3': 2}[M]
                X = np.array([[1.0 if t['el'] == e else 0.0 for e in els] + ([t['q']] if M in ('M1', 'M3') else []) +
                              ([t['q'], t['q'] ** 2] if M == 'M2' else []) + ([t['cn']] if M == 'M3' else []) for t in D])
                y = np.array([t['err'] for t in D]); c, *_ = np.linalg.lstsq(X, y, rcond=None); res = y - X @ c
                spr = {el: float(max(res[j] for j in range(len(D)) if D[j]['el'] == el) - min(res[j] for j in range(len(D)) if D[j]['el'] == el))
                       for el in els if sum(t['el'] == el for t in D) >= 2}
                slopes = [float(s) for s in c[len(els):]]; npar = f'{len(els)} + {nsl}'
            r = np.array([x[2] for x in loo])
            out['models'][f'{v}_{M}'] = {'loo': loo, 'loo_mad': float(np.mean(np.abs(r))), 'spread': spr, 'slopes': slopes}
            print(f"| {M} | {npar} | {len(loo)} | {np.mean(np.abs(r)):.1f} | {np.max(np.abs(r)):.1f} | "
                  + ', '.join(f'{k} {s:.1f}' for k, s in spr.items()) + f' | {max(spr.values()):.1f} | {slopes} |')
    json.dump(out, open(f'{HERE}/f12b_anion_function.json', 'w'), indent=1)


main()
