#!/usr/bin/env python3
# Claude Generated (Dec 11, 2026, RWP-Q F1.13). EEQ-BC (bond-capacitor electronegativity equilibration) offline: does replacing the EEQ
# part of the model PA by EEQ-BC carry the within-element PA error of the charge-state pairs? Status: AI-generated, machine-run, not reviewed.
#
# PROVENANCE AND LICENCE OF THE MODEL CODE BELOW (functions cn_erf, qloc_erf_en, eeqbc_solve, eeq2019_solve, parameter readers):
#   numpy re-implementation of the molecular (non-periodic) charge and energy path of the Fortran library multicharge
#   (https://github.com/grimme-lab/multicharge, Apache License 2.0, SPDX Apache-2.0, copyright the multicharge developers), version 0.6.0,
#   local source tree /home/conrad/order671/xtb-6.6.1/_build/_deps/multicharge-src (git 576f499b, Oct 26, 2026):
#     src/multicharge/model/eeqbc.f90 (get_cmat_0d, get_cpair, get_xvec, get_amat_0d), model/eeq.f90 (get_xvec, get_amat_0d),
#     model/type.F90 (solve: linear system and energy E = sum_i q_i (1/2 (J q)_i - x_i), J = A without the constraint row),
#     param.f90 (new_eeqbc2025_model, new_eeq2019_model: kcnrad 0.14, kbc 0.60, cn_exp 2.0, norm_exp 0.75, cutoff 25; eeq2019 cn_exp 7.5, cn_max 8),
#     param/eeqbc2025.f90, param/eeq2019.f90 (element tables, read from the source at run time),
#   and of mctc-lib (Apache-2.0, same tree, _deps/mctc-lib-src): ncoord/erf.f90, ncoord/erf/en.f90, ncoord/type.f90 (log CN cut),
#     data/covrad.f90, data/paulingen.f90, data/vdwrad.f90, io/convert.f90 (CODATA 2018 bohr).
#   Model reference: T. Froitzheim, M. Mueller, A. Hansen, S. Grimme, J. Chem. Phys. 162, 214109 (2025), doi 10.1063/5.0268978 (not read here).
#   The tables are parsed from the Fortran files (md5 of each file in the .json), not copied by hand.
#
# Validation (V1, V2): V1 the library's own unit-test references (test/unit/test_model.f90: EEQ-BC charges MB16-43 01/02, per-atom energies
#   03/04; the same four for eeq2019; tolerance of the library 100 eps); V2 a reference executable built from the same source tree in the
#   session scratchpad (multicharge app, cmake, OpenMP off; --ref-bin), run on all 109 structures with their charge (-c), both models.
# Data (read only): f14_species_table.json (PA b2, b2 + CSR, DLPNO), f110_esp_followup.json (aprime_rows: dT Coulomb = curcuma EEQ
#   functional E_lin + E_hard + E_pair, neutral - ion, b2, release_m md5 a8c2bedf), f15_descriptors.json (q2), f16/f18 (Hirshfeld, mk6 at
#   PBE0/def2-TZVPD), ../../../_q0_orca/jobs/<job>/result.json (r2SCAN-3c geometries, Angstrom). No curcuma run.
# Tests fixed in the task before the evaluation (E1-E3, see the doc section F1.13); decisions taken during the work are printed under DECISIONS.
# usage: python3 f113_eeqbc.py [--perm 20000] [--boot 2000] [--ref-bin PATH] > f113_eeqbc.out
import os, re, json, argparse, hashlib, subprocess, tempfile, shutil
import numpy as np
from math import erf, sqrt, pi

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = os.path.abspath(f'{HERE}/../../../_q0_orca')
MC = '/home/conrad/order671/xtb-6.6.1/_build/_deps/multicharge-src'
MCTC = '/home/conrad/order671/xtb-6.6.1/_build/_deps/mctc-lib-src'
KCAL = 627.509474
# CODATA 2018 as mctc_io_convert: bohr = hbar / (me c alpha)
BOHR_M = 6.62607015e-34 / (2 * pi) / (9.1093837015e-31 * 299792458.0 * 7.2973525693e-3)
AUTOAA = BOHR_M * 1e10; AATOAU = 1.0 / AUTOAA
SYM = ['H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar', 'K', 'Ca', 'Sc', 'Ti', 'V', 'Cr',
       'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y', 'Zr', 'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag',
       'Cd', 'In', 'Sn', 'Sb', 'Te', 'I', 'Xe']
ZOF = {s: i + 1 for i, s in enumerate(SYM)}
DECISIONS = []


# ------------------------------------------------------------------ parameter tables parsed from the Fortran source
def md5(p):
    return hashlib.md5(open(p, 'rb').read()).hexdigest()


def f90_array(path, name):
    """Numbers of 'real(wp), parameter :: name(...) = [prefix *] [ ... ]' (comments stripped); returns (prefix text, array)."""
    s = '\n'.join(l.split('!')[0] for l in open(path).read().split('\n'))
    m = re.search(r'::\s*' + re.escape(name) + r'\s*\((?:[^()]|\([^()]*\))*\)\s*=\s*(.*?)\[(.*?)\]', s, re.S)
    pre = m.group(1).replace('&', '').strip()
    vals = [float(v.replace('d', 'e').replace('D', 'e')) for v in re.findall(r'[-+]?\d*\.\d+(?:[eEdD][-+]?\d+)?(?=_wp)', m.group(2))]
    return pre, np.array(vals)


def load_params():
    pf = f'{MC}/src/multicharge/param/eeqbc2025.f90'; pe = f'{MC}/src/multicharge/param/eeq2019.f90'
    P = {'files': {}}
    for p in (pf, pe, f'{MC}/src/multicharge/model/eeqbc.f90', f'{MC}/src/multicharge/model/eeq.f90', f'{MC}/src/multicharge/model/type.F90',
              f'{MC}/src/multicharge/param.f90', f'{MCTC}/src/mctc/data/covrad.f90', f'{MCTC}/src/mctc/data/paulingen.f90',
              f'{MCTC}/src/mctc/data/vdwrad.f90', f'{MCTC}/src/mctc/ncoord/erf.f90', f'{MCTC}/src/mctc/ncoord/erf/en.f90'):
        P['files'][os.path.relpath(p, os.path.dirname(MC))] = md5(p)
    bc = {}
    for k in ('chi', 'eta', 'rad', 'kcnchi', 'kqchi', 'kqeta', 'cap', 'cov_radii', 'avg_cn'):
        pre, a = f90_array(pf, f'eeqbc_{k}')
        assert len(a) == 103, (k, len(a))
        if pre:
            assert pre == '0.5_wp*', pre; a = 0.5 * a
        bc[k] = a
    eq = {}
    for k in ('chi', 'eta', 'kcnchi', 'rad'):
        pre, a = f90_array(pe, f'eeq_{k}'); assert len(a) == 103 and not pre, (k, pre); eq[k] = a
    pre, c09 = f90_array(f'{MCTC}/src/mctc/data/covrad.f90', 'covalent_rad_2009'); assert pre == 'aatoau *' and len(c09) == 118
    pre, en = f90_array(f'{MCTC}/src/mctc/data/paulingen.f90', 'pauling_en'); assert not pre and len(en) == 118
    pre, vdw = f90_array(f'{MCTC}/src/mctc/data/vdwrad.f90', 'vdwrad'); assert pre == 'aatoau *' and len(vdw) == 103 * 104 // 2
    P['bc'] = bc; P['eeq'] = eq; P['rcov_d3'] = 4.0 / 3.0 * c09 * AATOAU; P['en'] = en; P['vdw'] = vdw * AATOAU
    return P


def vdw_pair(P, z1, z2):
    a, b = min(z1, z2), max(z1, z2)
    return P['vdw'][a + b * (b - 1) // 2 - 1]


# ------------------------------------------------------------------ model (molecular, Bohr, Hartree)
def pair_r(X):
    d = X[:, None, :] - X[None, :, :]; return np.sqrt((d ** 2).sum(-1))


def cn_erf(Z, R, rcov, kcn, norm_exp, cutoff=25.0, en=None):
    """mctc erf CN (ncoord/erf.f90); with en: EN-weighted directed count (erf/en.f90): i gets (en_j - en_i) * count_ij."""
    n = len(Z); cn = np.zeros(n)
    for i in range(n):
        for j in range(n):
            if i == j: continue
            r = R[i, j]
            if r > cutoff: continue
            rc = rcov[Z[i] - 1] + rcov[Z[j] - 1]
            c = 0.5 * (1.0 + erf(-kcn * (r - rc) / rc ** norm_exp))
            cn[i] += c * ((en[Z[j] - 1] - en[Z[i] - 1]) if en is not None else 1.0)
    return cn


def eeqbc_solve(P, Z, X, Q):
    """EEQ-BC (eeqbc.f90, param.f90 new_eeqbc2025_model), molecular case. Returns q, E (Eh), cn, qloc."""
    p = P['bc']; n = len(Z); R = pair_r(X); zi = np.array(Z) - 1
    kcnrad, kbc, cn_exp, norm_exp = 0.14, 0.60, 2.0, 0.75
    en = P['en'] / 3.98
    cn = cn_erf(Z, R, p['cov_radii'], cn_exp, norm_exp)
    qloc = cn_erf(Z, R, p['cov_radii'], cn_exp, norm_exp, en=en) + Q / n
    C = np.zeros((n + 1, n + 1))
    for i in range(n):
        for j in range(i):
            rv = vdw_pair(P, Z[i], Z[j]) * AUTOAA   # as param.f90: get_vdw_rad (Bohr) * autoaa, compared with r in Bohr
            cp = sqrt(p['cap'][zi[i]] * p['cap'][zi[j]]) * 0.5 * (1.0 + erf(-kbc * (R[i, j] - rv) / rv))
            C[i, j] = C[j, i] = -cp; C[i, i] += cp; C[j, j] += cp
    C[n, n] = 1.0
    xt = np.append(-p['chi'][zi] + p['kcnchi'][zi] * cn + p['kqchi'][zi] * qloc, Q)
    x = C @ xt
    A = np.zeros((n + 1, n + 1))
    rad = p['rad'][zi] * (1.0 - kcnrad * cn / p['avg_cn'][zi] ** norm_exp)
    for i in range(n):
        for j in range(i):
            g = 1.0 / (rad[i] ** 2 + rad[j] ** 2)
            A[i, j] = A[j, i] = erf(sqrt(R[i, j] ** 2 * g)) / R[i, j] * C[j, i]
        A[i, i] = (p['eta'][zi[i]] + p['kqeta'][zi[i]] * qloc[i] + sqrt(2.0 / pi) / rad[i]) * C[i, i] + 1.0
    A[n, :n + 1] = 1.0; A[:n + 1, n] = 1.0; A[n, n] = 0.0
    s = np.linalg.solve(A, x); q = s[:n]
    e_at = q * (0.5 * A[:n, :n] @ q - x[:n])
    return q, e_at, cn, qloc


def eeq2019_solve(P, Z, X, Q):
    """EEQ 2019 (eeq.f90, new_eeq2019_model): erf CN, kcn 7.5, D3 covalent radii, log cut at 8."""
    p = P['eeq']; n = len(Z); R = pair_r(X); zi = np.array(Z) - 1
    cn = cn_erf(Z, R, P['rcov_d3'], 7.5, 1.0)
    cmax = 8.0; cn = np.log(1.0 + np.exp(cmax)) - np.log(1.0 + np.exp(cmax - cn))
    x = np.append(-p['chi'][zi] + p['kcnchi'][zi] / np.sqrt(cn + 1e-14) * cn, Q)
    A = np.zeros((n + 1, n + 1))
    for i in range(n):
        for j in range(i):
            g = 1.0 / (p['rad'][zi[i]] ** 2 + p['rad'][zi[j]] ** 2)
            A[i, j] = A[j, i] = erf(sqrt(R[i, j] ** 2 * g)) / R[i, j]
        A[i, i] = p['eta'][zi[i]] + sqrt(2.0 / pi) / p['rad'][zi[i]]
    A[n, :n + 1] = 1.0; A[:n + 1, n] = 1.0; A[n, n] = 0.0
    s = np.linalg.solve(A, x); q = s[:n]
    return q, q * (0.5 * A[:n, :n] @ q - x[:n]), cn


# ------------------------------------------------------------------ V1: unit-test references of the library
def mb16(rec):
    src = open('/home/conrad/order671/xtb-6.6.1/_build/_deps/mstore-src/src/mstore/mb16_43.f90').read()
    b = src.split(f'subroutine mindless{rec}(self)')[1].split('end subroutine')[0]
    sym = re.findall(r'"(\w+)"', b.split('xyz(3, nat)')[0])
    xyz = np.array([float(v) for v in re.findall(r'[-+]?\d+\.\d+(?=_wp)', b.split('xyz(3, nat)')[1])]).reshape(-1, 3)
    assert 'uhf' in b or True
    return [ZOF[s] for s in sym], xyz


def unit_refs():
    t = open(f'{MC}/test/unit/test_model.f90').read(); out = {}
    for name in ('test_eeqbc_q_mb01', 'test_eeqbc_q_mb02', 'test_eeqbc_e_mb03', 'test_eeqbc_e_mb04',
                 'test_eeq_q_mb01', 'test_eeq_q_mb02', 'test_eeq_e_mb03', 'test_eeq_e_mb04'):
        b = t.split(f'subroutine {name}(error)')[1].split('end subroutine')[0]
        b = '\n'.join(l for l in b.split('\n') if not l.lstrip().startswith('!'))
        ref = np.array([float(v.replace('E', 'e')) for v in re.findall(r'[-+]?\d\.\d+E[-+]\d+(?=_wp)', b.split('ref(16) = [')[1].split(']')[0])])
        out[name] = ref
    return out


def validate_v1(P):
    R = unit_refs(); res = {}
    for name, ref in R.items():
        rec = name[-2:]; Z, X = mb16(rec)
        f = eeqbc_solve if 'eeqbc' in name else eeq2019_solve
        q, e = f(P, Z, X, 0.0)[:2]
        v = q if '_q_' in name else e
        res[name] = float(np.max(np.abs(v - ref)))
    return res


# ------------------------------------------------------------------ data
def geom(job):
    g = json.load(open(f'{Q0}/jobs/{job}/result.json'))['geometry']
    return [a[0] for a in g], np.array([a[1:4] for a in g], float)


def load_species():
    f14 = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    f15 = json.load(open(f'{HERE}/f15_descriptors.json'))
    f16 = {s['label']: s for s in json.load(open(f'{HERE}/f16_ref_charges.json'))['species']}
    f18 = {s['label']: s for s in json.load(open(f'{HERE}/f18_ref_charges2.json'))['species']}
    f110 = json.load(open(f'{HERE}/f110_esp_followup.json'))
    assert f110['aprime_meta']['md5'] == 'a8c2bedfe346a9b9dcbf4724a3e1e03c'
    rows = {r['label']: r for r in f110['aprime_rows']}
    lev = 'PBE0/def2-TZVPD'; D = []
    for s in f14:
        lab = s['label']; i = s['site_index']
        D.append({'label': lab, 'el': s['element'], 'role': s['role'], 'Q': s['charge'], 'site': i, 'n_atoms': s['n_atoms'],
                  'ion_job': s['ion_job'], 'neutral_job': s['neutral_job'], 'pa_b2': s['pa_b2'], 'pa_b2_csr': s['pa_b2_csr'],
                  'pa_dlpno': s['pa_dlpno'], 'err_b2': s['err_b2'], 'err_b2_csr': s['err_b2_csr'],
                  'dE_coul': rows[lab]['dT']['Coulomb'], 'q2_site': f15[lab]['q2'][i],
                  'q_hirsh_site': f16[lab]['levels'][lev]['schemes']['hirshfeld']['q'][i],
                  'q_mk6_site': f18[lab]['levels'][lev]['schemes']['mk6']['q'][i]})
        assert abs(D[-1]['q2_site'] - s['q2_site']) < 2e-3
    return D


def run_ref(binp, model, el, X, Q, tmp):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        open(f'{d}/s.xyz', 'w').write(f'{len(el)}\n\n' + ''.join(f'{e} {x:.10f} {y:.10f} {z:.10f}\n' for e, (x, y, z) in zip(el, X)))
        subprocess.run([binp, '-m', model, '-c', str(Q), '-j', 's.xyz'], cwd=d, capture_output=True, text=True, timeout=60, check=True)
        j = json.load(open(f'{d}/multicharge.json')); return np.array(j['charges']), float(j['energy'])
    finally:
        shutil.rmtree(d, ignore_errors=True)


# ------------------------------------------------------------------ statistics (as f110 / f111)
def m0_loo(g, y):
    r = np.full(len(y), np.nan)
    for G in np.unique(g):
        k = np.where(g == G)[0]
        if len(k) < 2: continue
        for i in k: r[i] = y[i] - (y[k].sum() - y[i]) / (len(k) - 1)
    return r


def center(g, v):
    c = np.asarray(v, float).copy()
    for G in np.unique(g): m = g == G; c[m] -= c[m].mean()
    return c


def sd_ratio(T, pm):
    g = np.array([t['el'] for t in T]); pd = np.array([t['pa_dlpno'] for t in T]); ssm = ssd = 0.0
    for e in 'CNOPS':
        k = g == e; ssm += np.sum((pm[k] - pm[k].mean()) ** 2); ssd += np.sum((pd[k] - pd[k].mean()) ** 2)
    return float(np.sqrt(ssm / ssd))


def series(D, key):
    L = {t['label']: t for t in D}
    return {f'{a}->{b}': L[b][key] - L[a][key] for a, b in (('NH2-', 'CH3NH-'), ('NH2-', '(CH3)2N-'), ('OH-', 'CH3O-'))}


def e2_eval(T, var, corr_key, P, rng, boot):
    g = np.array([t['el'] for t in T]); pa = np.array([t[f'pa_{var}'] for t in T]); dl = np.array([t['pa_dlpno'] for t in T])
    c = np.array([t[corr_key] for t in T]); err0 = pa - dl
    m0 = float(np.nanmean(np.abs(m0_loo(g, err0)))); mc = float(np.nanmean(np.abs(m0_loo(g, err0 + c))))
    idx = [np.where(g == G)[0] for G in np.unique(g)]; cnt = 0
    for _ in range(P):
        cp = c.copy()
        for k in idx: cp[k] = c[rng.permutation(k)]
        cnt += np.nanmean(np.abs(m0_loo(g, err0 + cp))) <= mc
    p = (1 + cnt) / (P + 1)
    # post hoc slope b: err0 + b c, in-sample within element; bootstrap within elements; LOO with b refitted without the left-out species
    cc, ec = center(g, c), center(g, err0); b = float(-(cc @ ec) / (cc @ cc))
    bs = []
    for _ in range(boot):
        s = np.concatenate([rng.choice(k, len(k)) for k in idx]); gs = g[s]; c1, e1 = center(gs, c[s]), center(gs, err0[s])
        if c1 @ c1 > 0: bs.append(-(c1 @ e1) / (c1 @ c1))
    loo_b = np.full(len(T), np.nan)
    for i in range(len(T)):
        tr = np.arange(len(T)) != i
        if not np.any(g[tr] == g[i]): continue
        c1, e1 = center(g[tr], c[tr]), center(g[tr], err0[tr]); bb = -(c1 @ e1) / (c1 @ c1); m = tr & (g == g[i])
        loo_b[i] = (err0[i] + bb * c[i]) - (err0[m] + bb * c[m]).mean()
    return {'n': len(T), 'n_loo': int(np.sum(~np.isnan(m0_loo(g, err0)))), 'M0_base': m0, 'M0_corr': mc, 'ratio': mc / m0,
            'sd_base': sd_ratio(T, pa), 'sd_corr': sd_ratio(T, pa + c), 'p': float(p), 'b': b,
            'b_ci95': [float(v) for v in np.percentile(bs, [2.5, 97.5])], 'loo_b': float(np.nanmean(np.abs(loo_b))),
            'r_within': float(np.corrcoef(cc, ec)[0, 1])}


def corr_within(T, a, b):
    g = np.array([t['el'] for t in T]); x = center(g, [t[a] for t in T]); y = center(g, [t[b] for t in T])
    return float(np.corrcoef(x, y)[0, 1])


def spearman(x, y):
    rx = np.argsort(np.argsort(x)); ry = np.argsort(np.argsort(y)); return float(np.corrcoef(rx, ry)[0, 1])


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--perm', type=int, default=20000); ap.add_argument('--boot', type=int, default=2000)
    ap.add_argument('--ref-bin', default=None); a = ap.parse_args()
    P = load_params(); out = {'meta': {'perm': a.perm, 'boot': a.boot, 'source_md5': P['files'], 'bohr_A': AUTOAA}}
    print('F1.13 EEQ-BC offline (numpy re-implementation of multicharge 0.6.0, Apache-2.0); kcal/mol unless noted\n')

    v1 = validate_v1(P); out['V1'] = v1
    print('V1 library unit-test references (MB16-43, neutral, library tolerance 100 eps = 2.2e-14):')
    for k, v in v1.items(): print(f'  {k:22s} max |dev| {v:.1e}')

    D = load_species()
    jobs = {}
    for t in D:
        jobs[t['ion_job']] = t['Q']; jobs[t['neutral_job']] = 0
    S = {}
    for j, Q in jobs.items():
        el, XA = geom(j); Z = [ZOF[e] for e in el]; X = XA * AATOAU
        q, e, cn, ql = eeqbc_solve(P, Z, X, float(Q)); q0, e0, _ = eeq2019_solve(P, Z, X, float(Q))
        S[j] = {'el': el, 'XA': XA, 'Q': Q, 'q_bc': q, 'E_bc': float(e.sum()), 'q_eeq': q0, 'E_eeq': float(e0.sum())}
    print(f'\nstructures: {len(S)} unique (64 pairs), all elements in eeqbc2025 (Z <= 103): '
          f"{sorted({e for s in S.values() for e in s['el']}, key=lambda e: ZOF[e])}")
    if a.ref_bin:
        tmp = tempfile.mkdtemp(prefix='f113_'); dq = {'eeqbc': 0.0, 'eeq': 0.0}; dE = {'eeqbc': 0.0, 'eeq': 0.0}; nch = 0
        for j, s in S.items():
            nch += s['Q'] != 0
            for m, kq, ke in (('eeqbc', 'q_bc', 'E_bc'), ('eeq', 'q_eeq', 'E_eeq')):
                q, e = run_ref(a.ref_bin, m, s['el'], s['XA'], s['Q'], tmp)
                dq[m] = max(dq[m], float(np.max(np.abs(q - s[kq])))); dE[m] = max(dE[m], abs(e - s[ke]))
        shutil.rmtree(tmp, ignore_errors=True)
        out['V2'] = {'n': len(S), 'n_charged': int(nch), 'max_dq': dq, 'max_dE_Eh': dE, 'binary_md5': md5(a.ref_bin)}
        print(f"V2 reference executable (multicharge 0.6.0 built from the same tree, md5 {out['V2']['binary_md5'][:8]}), n = {len(S)} "
              f"({nch} charged): EEQ-BC max |dq| {dq['eeqbc']:.1e}, max |dE| {dE['eeqbc']:.1e} Eh; eeq2019 max |dq| {dq['eeq']:.1e}, "
              f"max |dE| {dE['eeq']:.1e} Eh")

    for t in D:
        si, sn = S[t['ion_job']], S[t['neutral_job']]
        t['q_bc_site'] = float(si['q_bc'][t['site']]); t['q_eeq_site'] = float(si['q_eeq'][t['site']])
        t['dE_bc'] = (sn['E_bc'] - si['E_bc']) * KCAL; t['dE_eeq2019'] = (sn['E_eeq'] - si['E_eeq']) * KCAL
        t['corr'] = t['dE_bc'] - t['dE_coul']; t['corr_e19'] = t['dE_bc'] - t['dE_eeq2019']
        t['pa_bc_b2'] = t['pa_b2'] + t['corr']
        # post-hoc diagnostic (not a test): the identity part 1/2 sum q^2 of the EEQ-BC matrix (A_ii carries + 1) in dE_BC
        t['dE_bc_id'] = 0.5 * (float(sn['q_bc'] @ sn['q_bc']) - float(si['q_bc'] @ si['q_bc'])) * KCAL
    roles = {ro: [t for t in D if t['role'] == ro] for ro in ('anion', 'cation')}

    # ---- E1 charges
    print('\nE1 site-atom charges (e): span (max - min) per element and role; r = within-element Pearson / Spearman vs Hirshfeld')
    print('| role | el | n | span q_bc | span q2 | span Hirsh | span mk6 | mean q_bc | mean q2 | mean Hirsh | r(q_bc,H) | rho(q_bc,H) | r(q2,H) | rho(q2,H) |')
    out['E1'] = []
    for ro, T in roles.items():
        for e in ('C', 'N', 'O', 'P', 'S', 'F', 'Cl', 'Br', 'I'):
            G = [t for t in T if t['el'] == e]
            if not G: continue
            v = {k: np.array([t[k] for t in G]) for k in ('q_bc_site', 'q2_site', 'q_hirsh_site', 'q_mk6_site')}
            row = {'role': ro, 'el': e, 'n': len(G), **{f'span_{k}': float(np.ptp(x)) for k, x in v.items()},
                   **{f'mean_{k}': float(x.mean()) for k, x in v.items()}}
            if len(G) >= 3:
                row.update(r_bc=float(np.corrcoef(v['q_bc_site'], v['q_hirsh_site'])[0, 1]), rho_bc=spearman(v['q_bc_site'], v['q_hirsh_site']),
                           r_q2=float(np.corrcoef(v['q2_site'], v['q_hirsh_site'])[0, 1]), rho_q2=spearman(v['q2_site'], v['q_hirsh_site']))
            out['E1'].append(row)
            f = lambda k: f'{row[k]:+.2f}' if k in row else '-'
            print(f"| {ro} | {e} | {len(G)} | {row['span_q_bc_site']:.2f} | {row['span_q2_site']:.2f} | {row['span_q_hirsh_site']:.2f} | "
                  f"{row['span_q_mk6_site']:.2f} | {row['mean_q_bc_site']:+.2f} | {row['mean_q2_site']:+.2f} | {row['mean_q_hirsh_site']:+.2f} | "
                  f"{f('r_bc')} | {f('rho_bc')} | {f('r_q2')} | {f('rho_q2')} |")
    out['E1_pooled'] = {}
    for ro, T in roles.items():
        T = [t for t in T if t['el'] in 'CNOPS']
        pr = {f'{x}~{y}': corr_within(T, x, y) for x in ('q_bc_site', 'q2_site') for y in ('q_hirsh_site', 'q_mk6_site')}
        sd = {k: float(np.std(center(np.array([t['el'] for t in T]), [t[k] for t in T]), ddof=1))
              for k in ('q_bc_site', 'q2_site', 'q_hirsh_site', 'q_mk6_site')}
        out['E1_pooled'][ro] = {'n': len(T), 'r': pr, 'sd_within': sd}
        print(f"{ro}s C N O P S pooled within element (n = {len(T)}): r(q_bc,Hirsh) {pr['q_bc_site~q_hirsh_site']:+.2f}, r(q2,Hirsh) "
              f"{pr['q2_site~q_hirsh_site']:+.2f}, r(q_bc,mk6) {pr['q_bc_site~q_mk6_site']:+.2f}, r(q2,mk6) {pr['q2_site~q_mk6_site']:+.2f}; "
              f"within-element sd q_bc {sd['q_bc_site']:.3f}, q2 {sd['q2_site']:.3f}, Hirsh {sd['q_hirsh_site']:.3f}, mk6 {sd['q_mk6_site']:.3f}")
    L = {t['label']: t for t in D}
    out['E1_series'] = {}
    for a_, b_ in (('NH2-', 'CH3NH-'), ('NH2-', '(CH3)2N-'), ('OH-', 'CH3O-')):
        d = {k: L[b_][k] - L[a_][k] for k in ('q_bc_site', 'q2_site', 'q_hirsh_site', 'q_mk6_site')}
        out['E1_series'][f'{a_}->{b_}'] = d
        print(f"series {a_} -> {b_}: dq site q_bc {d['q_bc_site']:+.3f}, q2 {d['q2_site']:+.3f}, Hirsh {d['q_hirsh_site']:+.3f}, mk6 "
              f"{d['q_mk6_site']:+.3f}; ratio to Hirshfeld q_bc {d['q_bc_site'] / d['q_hirsh_site']:+.2f}, q2 {d['q2_site'] / d['q_hirsh_site']:+.2f}")

    # ---- E2 energy test
    DECISIONS.append('E2 reference functional: the curcuma Coulomb term of the A\' run (E_lin + E_hard + E_pair at the Phase-2 charges, b2, '
                     'f110 aprime_rows) because PA_curcuma contains exactly that term; eeq2019 of multicharge is a different parametrisation '
                     '(chi, eta, alpha, CN) and is reported as a seen secondary variant, not counted')
    DECISIONS.append('E2 counted tests = anions b2 and cations b2 (permutation threshold 0.025 each); the verdict "carries" is the anion row as '
                     'pre-set (M0, sd ratio and permutation); cations reported with the same three numbers; b2 + CSR and eeq2019 rows seen, not counted. '
                     'b2 + CSR uses the same correction (CSR is a constant per topology and does not change the Coulomb term)')
    print('\nE2 PA_corr = PA_model + (dE_BC - dE_ref), dE = E(neutral) - E(ion) (anion: HA - A-, cation: B - BH+); M0 = LOO-MAD with one constant per '
          f'element and role; p = {a.perm} permutations of the correction within element; b = post-hoc slope, bootstrap {a.boot} within elements')
    print('| role | variant | dE_ref | n (LOO) | M0 base | M0 corr | /M0 | sd ratio base -> corr | p | counted | b [95 %] | LOO-MAD with b | r(corr, err) within |')
    out['E2'] = []
    rng = np.random.default_rng(20261211)
    for ro, T in roles.items():
        for var in ('b2', 'b2_csr'):
            for ck, cname in (('corr', 'curcuma Coulomb'), ('corr_e19', 'eeq2019')):
                r = e2_eval(T, var, ck, a.perm, rng, a.boot)
                counted = var == 'b2' and ck == 'corr'
                r.update(role=ro, variant=var, ref=cname, counted=counted)
                if counted and ro == 'anion':
                    r['carries'] = bool(r['ratio'] <= 0.85 and r['sd_corr'] <= 1.3 and r['p'] < 0.025)
                out['E2'].append(r)
                print(f"| {ro} | {var} | {cname} | {r['n']} ({r['n_loo']}) | {r['M0_base']:.1f} | {r['M0_corr']:.1f} | {r['ratio']:.2f} | "
                      f"{r['sd_base']:.2f} -> {r['sd_corr']:.2f} | {r['p']:.4f} | {'yes' if counted else 'no'} | {r['b']:+.3f} "
                      f"[{r['b_ci95'][0]:+.3f}, {r['b_ci95'][1]:+.3f}] | {r['loo_b']:.1f} | {r['r_within']:+.2f} |")
    for t in D: t['pa_corr_b2'] = t['pa_b2'] + t['corr']; t['pa_corr_e19_b2'] = t['pa_b2'] + t['corr_e19']
    out['E2_series'] = {k: series(D, k) for k in ('pa_b2', 'pa_corr_b2', 'pa_corr_e19_b2', 'pa_dlpno', 'dE_bc', 'dE_bc_id', 'dE_coul', 'dE_eeq2019')}
    for k, v in out['E2_series'].items():
        print(f"series {k:15s}: " + ', '.join(f'{s} {x:+.1f}' for s, x in v.items()))
    # magnitudes
    for ro, T in roles.items():
        g = np.array([t['el'] for t in T])
        sdv = {k: float(np.std(center(g, [t[k] for t in T]), ddof=1)) for k in ('dE_bc', 'dE_bc_id', 'dE_coul', 'dE_eeq2019', 'err_b2', 'corr')}
        out.setdefault('E2_sd_within', {})[ro] = sdv
        print(f"{ro}s within-element sd (n = {len(T)}): dE_BC {sdv['dE_bc']:.1f} (identity part 1/2 sum q^2: {sdv['dE_bc_id']:.1f}), dE_Coulomb(curcuma) {sdv['dE_coul']:.1f}, dE_eeq2019 "
              f"{sdv['dE_eeq2019']:.1f}, correction {sdv['corr']:.1f}, err_b2 {sdv['err_b2']:.1f}")
    print('\nper species: label | el | role | q_bc site | q2 site | Hirsh | dE_BC | dE_Coul | dE_eeq2019 | err_b2 | err_corr')
    for t in D:
        print(f"  {t['label']:16s} {t['el']:2s} {t['role']:6s} {t['q_bc_site']:+.3f} {t['q2_site']:+.3f} {t['q_hirsh_site']:+.3f} "
              f"{t['dE_bc']:+9.1f} {t['dE_coul']:+9.1f} {t['dE_eeq2019']:+9.1f} {t['err_b2']:+8.1f} {t['err_b2'] + t['corr']:+8.1f}")
    print('\nDECISIONS taken during the work (not fixed in the task text):')
    for d in DECISIONS: print('  - ' + d)
    out['decisions'] = DECISIONS; out['species'] = D
    json.dump(out, open(f'{HERE}/f113_eeqbc.json', 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
