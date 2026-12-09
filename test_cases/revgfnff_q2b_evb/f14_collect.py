#!/usr/bin/env python3
# Claude Generated (Dec 9, 2026, RWP-Q F1.4). Data collection only (no model, no evaluation) for an element-specific charge-state
# function E_Z(q): proton affinities of anions (HA <- A-) and neutral bases (BH+ <- B), DLPNO-CCSD(T)/aug-cc-pVTZ on r2SCAN-3c
# Opt+Freq geometries (jobs of _q0_orca: F1.2/P6/P7/P8 anions and the P9 species of gen/make_inputs_p9.py) against curcuma -sp
# (release_m/curcuma, b2 = -method revgfnff, b2+CSR = additionally -gfnff.rev_charge_state_ref true = built-in table).
# Sign convention (as P8 / task): anion pair PA = E(HA) - E(A-) (about -330 ... -430 kcal/mol, minus the conventional value),
#   cation pair PA = E(B) - E(BH+) (about +100 ... +250, the conventional proton affinity). Electronic energies, no ZPE.
#   err = curcuma PA - DLPNO PA; it contains one constant per variant (E(H+) and the free-atom zero of the model), so only
#   differences between species of one element are meaningful (the sign of that constant differs between anion and cation pairs).
# Per ion: charge-carrying atom (site) and for the delocalised ones every atom with |q2| > 0.2: Phase-2 and Phase-1 (topology)
#   charge and CN from -gfnff.dump_charges, hybridisation class from the verbosity-3 table; the family atom with the most negative
#   (anion) / most positive (cation) Phase-2 charge is listed next to the structural site (task rule; they can differ).
# Output: f14_species_table.json (list of species dicts). Status: AI-generated, machine-run, not reviewed.
# usage: python3 f14_collect.py [--curcuma BIN] [--q0 DIR] [--workers 4] [--only REGEX]
import os, re, sys, json, argparse, tempfile, shutil, subprocess, hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); KCAL = 627.509474
# earlier anion pairs (F1.2 / P6-P8): element: [(label, ion job, acid job)]; site = element atom with the most negative Phase-2 charge,
# for HCC- the carbon without hydrogen (checked below), for the halides the only atom
OLD = {
 'C': [('CN-', 'A1_ion_CN', 'A1h_mol_HCN'), ('CH3-', 'A8_CH3_m', 'A8_CH4'), ('HCC-', 'A8_HCC_m', 'A8_C2H2')],
 'N': [('NH2-', 'A1n_ion_NH2', 'A1h_mol_NH3'), ('CH3NH-', 'A8b_CH3NH_m', 'A1n_mol_CH3NH2')],
 'O': [('OH-', 'A1_ion_OH', 'A1h_mol_H2O'), ('CH3O-', 'A8_CH3O_m', 'A1_mol_CH3OH'), ('HCOO-', 'A8_HCOO_m', 'A8_HCOOH')],
 'S': [('SH-', 'A1_ion_SH', 'A1h_mol_H2S'), ('CH3S-', 'A8_CH3S_m', 'A1_mol_CH3SH')],
 'P': [('PH2-', 'A1n_ion_PH2', 'A1h_mol_PH3'), ('CH3PH-', 'A8b_CH3PH_m', 'A1n_mol_CH3PH2')],
 'F': [('F-', 'A1_ion_F', 'A1h_mol_HF')], 'Cl': [('Cl-', 'A1_ion_Cl', 'A1h_mol_HCl')],
 'Br': [('Br-', 'A1_ion_Br', 'A1h_mol_HBr')], 'I': [('I-', 'A1_ion_I', 'A1h_mol_HI')]}
VARIANTS = {'b2': ['-method', 'revgfnff'], 'b2_csr': ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true']}
RCOV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.63, 'F': 0.64, 'P': 1.11, 'S': 1.03, 'Cl': 0.99, 'Br': 1.14, 'I': 1.33}


def dl(jid):
    return ('X_dlpnoI_' if jid.endswith(('_I', 'HI', 'CH3I')) else 'X_dlpno_') + jid


def load(q0, j):
    p = f'{q0}/jobs/{j}/result.json'
    r = json.load(open(p)) if os.path.exists(p) else None
    return r if r and r.get('ok') else None


def formula(geom):
    from collections import Counter
    c = Counter(g[0] for g in geom)
    order = ['C', 'H'] + sorted(k for k in c if k not in ('C', 'H')) if 'C' in c else sorted(c)
    return ''.join(f'{k}{c[k] if c[k] > 1 else ""}' for k in order if k in c)


def run_sp(binary, args, geom, charge, tmp, dump):
    d = tempfile.mkdtemp(prefix='f14_', dir=tmp)
    try:
        open(f'{d}/s.xyz', 'w').write(f'{len(geom)}\n\n' + ''.join(f'{g[0]} {g[1]:.10f} {g[2]:.10f} {g[3]:.10f}\n' for g in geom))
        cmd = [binary, '-sp', 's.xyz', *args, '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '3'] + (['-gfnff.dump_charges', 'true'] if dump else [])
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=900)
        s = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s)
        res = {'E': float(m.group(1)) if m and p.returncode == 0 else None}
        if dump:
            fs = sorted(f for f in os.listdir(d) if f.startswith('charges_dump'))
            if fs:
                j = json.load(open(f'{d}/{fs[-1]}'))
                res.update(q2=[a['q_phase2'] for a in j['atoms']], q1=[a['q_phase1'] for a in j['atoms']], cn=[a['cn'] for a in j['atoms']])
            n = len(geom)
            hyb = re.findall(r'^\s+\d+ \|\s+\d+ \|\s+\S+ \| (\S+)\s+\|', s, re.M)
            res['hyb'] = hyb[-n:] if len(hyb) >= n else None
        return res
    except Exception as e:
        return {'E': None, 'error': repr(e)}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', default=f'{HERE}/../../release_m/curcuma')
    ap.add_argument('--q0', default=f'{HERE}/../../../_q0_orca')
    ap.add_argument('--workers', type=int, default=4); ap.add_argument('--only', default=None)
    a = ap.parse_args()
    tmp = tempfile.mkdtemp(prefix='f14_')
    pairs = []
    for el, L in OLD.items():
        for lab, ion, hx in L:
            pairs.append({'label': lab, 'element': el, 'role': 'anion', 'charge': -1, 'ion_job': ion, 'neutral_job': hx, 'site': None, 'new': False})
    p9 = json.load(open(f'{a.q0}/p9_species.json'))['pairs']
    pairs += p9
    if a.only: pairs = [p for p in pairs if re.search(a.only, p['label'])]
    spec = {}; status = {}
    for p in pairs:
        for role, jid, ch in (('ion', p['ion_job'], p['charge']), ('neutral', p['neutral_job'], 0)):
            r, x = load(a.q0, jid), load(a.q0, dl(jid))
            st = []
            if r is None: st.append('opt job not ok/missing')
            if x is None: st.append('DLPNO job not ok/missing')
            if r is not None and r.get('n_imag') not in (None, 0): st.append(f'{r["n_imag"]} imaginary modes')
            if x is not None and x.get('scf_not_converged'): st.append('DLPNO SCF not converged')
            status[(p['label'], role)] = st
            if r is not None and x is not None: spec[jid] = (r['geometry'], ch, x['energy_eh'], r['energy_eh'], r.get('n_imag'))
    todo = [(v, j) for v in VARIANTS for j in spec]
    def work(t):
        v, j = t; return run_sp(a.curcuma, VARIANTS[v], spec[j][0], spec[j][1], tmp, dump=(v == 'b2'))
    with ThreadPoolExecutor(a.workers) as ex:
        E = dict(zip(todo, ex.map(work, todo)))
    shutil.rmtree(tmp, ignore_errors=True)
    out = []
    for p in pairs:
        ion, nt = p['ion_job'], p['neutral_job']; rec = {k: p[k] for k in ('label', 'element', 'role', 'charge', 'ion_job', 'neutral_job')}
        rec['new_in_p9'] = p.get('new', False); rec['status'] = status[(p['label'], 'ion')] + [f'neutral: {s}' for s in status[(p['label'], 'neutral')]]
        if ion not in spec or nt not in spec: rec['complete'] = False; out.append(rec); continue
        g = spec[ion][0]; el = p['element']; rec['complete'] = True; rec['formula'] = formula(g)
        sgn = 1 if p['role'] == 'cation' else -1
        # DLPNO: anion pair E(HA) - E(A-); cation pair E(B) - E(BH+)  (both: neutral minus ion)
        pa = (spec[nt][2] - spec[ion][2]) * KCAL; rec['pa_dlpno'] = pa; rec['pa_r2scan3c'] = (spec[nt][3] - spec[ion][3]) * KCAL
        rec['dlpno_energy_ion_eh'] = spec[ion][2]; rec['dlpno_energy_neutral_eh'] = spec[nt][2]
        for v in VARIANTS:
            e1, e2 = E[(v, nt)]['E'], E[(v, ion)]['E']
            rec['pa_' + v] = (e1 - e2) * KCAL if e1 is not None and e2 is not None else None
            rec['err_' + v] = rec['pa_' + v] - pa if rec['pa_' + v] is not None else None
        r = E[('b2', ion)]
        if 'q2' not in r: rec['complete'] = False; rec['status'].append('no charge dump'); out.append(rec); continue
        q2, q1, cn = np.array(r['q2']), np.array(r['q1']), np.array(r['cn']); X = np.array([x[1:4] for x in g], float)
        fam = [i for i, x in enumerate(g) if x[0] == el]
        ext = min(fam, key=lambda k: q2[k]) if p['role'] == 'anion' else max(fam, key=lambda k: q2[k])
        site = p.get('site')
        if site is None:  # earlier anions: the family atom with the most negative q2; HCC-: the carbon without hydrogen
            site = ext
            if p['label'] == 'HCC-':
                site = [i for i in fam if not any(g[k][0] == 'H' and np.linalg.norm(X[k] - X[i]) < 1.3 for k in range(len(g)))][0]
        rec['site_index'] = int(site); rec['site_element'] = g[site][0]; rec['site_rule'] = 'structural (SMILES order)' if p.get('site') is not None else 'earlier anion: most negative family atom'
        rec['family_extreme_index'] = int(ext); rec['family_extreme_q2'] = float(q2[ext])
        for k, arr in (('q2', q2), ('q1', q1), ('cn', cn)): rec[k + '_site'] = float(arr[site])
        rec['hyb_site'] = r['hyb'][site] if r.get('hyb') else None
        rec['n_atoms'] = len(g)
        rec['atoms_abs_q2_gt_0p2'] = [{'index': i, 'element': g[i][0], 'q2': float(q2[i]), 'q1': float(q1[i]), 'cn': float(cn[i])}
                                      for i in range(len(g)) if abs(q2[i]) > 0.2]
        rec['sum_q2_family'] = float(sum(q2[i] for i in fam))
        out.append(rec)
    json.dump({'meta': {'curcuma': a.curcuma, 'md5': subprocess.run(['md5sum', a.curcuma], capture_output=True, text=True).stdout.split()[0],
                        'convention': 'anion pair PA = E(HA)-E(A-); cation pair PA = E(B)-E(BH+); kcal/mol, electronic, no ZPE; err = curcuma - DLPNO'},
               'species': out}, open(f'{HERE}/f14_species_table.json', 'w'), indent=1)
    n_ok = sum(1 for r in out if r.get('complete'))
    print(f'species {len(out)}, complete {n_ok}; incomplete: ' + ', '.join(r['label'] + ' ' + '; '.join(r['status']) for r in out if not r.get('complete')))


main()
