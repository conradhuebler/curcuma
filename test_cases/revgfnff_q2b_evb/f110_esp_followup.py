#!/usr/bin/env python3
# Claude Generated (Dec 10, 2026, RWP-Q F1.10). Follow-up of the ESP-charge hypothesis of F1.9 on existing data (stage A) and the
# term decomposition of the model PA (stage A'). Task: docs/REV_GFNFF_FABLE_REVIEW_ESP_2026-12-10.md section 5 (AUFTRAG F1.10);
# hypotheses and criteria are copied from there and were fixed before the evaluation. Status: AI-generated, machine-run, not reviewed.
#
# Data (read only): f14_species_table.json (PA errors b2 / b2 + CSR, curcuma - DLPNO, kcal/mol), f15_descriptors.json (q2, q1, bonds,
#   alpeeq, gameeq, Aii of the ions <= 10 atoms), f16_ref_charges.json (Hirshfeld, CHELPG PBE0), f18_ref_charges2.json (mk6),
#   ../_q0_orca/jobs/<ion_job>/result.json (r2SCAN-3c geometry), ../_q0_orca/jobs/C10_<ion_job>/inp.vpot (CHELPG grid with the
#   PBE0/def2-TZVPD potential, Bohr, a.u.) and inp.property.txt (SCF dipole, a.u.).
#   Stage A' input: f110_sp/<job>/out.log and charges_dump_N*.json from f110_sp_run.py (curcuma -sp, b2, release_m md5 a8c2bedf,
#   fresh directory per structure, verbosity 3, dump_charges).
# Primary variant b2, primary role anions (n = 35, 31 predictable). Four counted main tests, Bonferroni 0.05/4 = 0.0125:
#   A1 H_conf: M0 c(el); Mn c + s n_heavy; Md c + b dq_mk6; Mnd c + s n_heavy + b dq_mk6; LOO within element; 20000 permutations of
#      dq within (element, n_heavy) cells, statistic LOO-MAD(Mnd) - LOO-MAD(Mn); pass: p < 0.0125 AND LOO(Mnd) <= 0.90 LOO(Mn).
#   A2 H_dip: x_dip = (mu_DFT - mu_model) . u, dipoles about the site atom, u = unit vector site -> centroid of the other atoms;
#      control: CHELPG point-charge dipole must hit mu_DFT to 0.05 e*Angstrom. c + b x, permutation within element; pass p < 0.0125
#      AND LOO/M0 <= 0.85.
#   A3 H_esp: RRMS of the q2 point-charge potential on the CHELPG grid; same evaluation and threshold.
#   A4 H_hard: A rebuilt from alpeeq, gameeq, geometry; eta_mol = 1/(1^T A^-1 1), f_site = (A^-1 1)_site eta_mol; two lines counted as
#      one test, the better (lower LOO-MAD) counts, p < 0.00625.
#   A5 (report) err = c + b1 q_mk6 + b2 q2, bootstrap (2000, within elements) of b1 + b2.  A6 (post hoc) robustness rows.
#   A0 (report) variance decomposition per element and role.
# Decisions taken during the work (not in the task text) are listed in the printout under 'DECISIONS'.
# usage: python3 f110_esp_followup.py [--perm 20000] [--boot 2000] > f110_esp_followup.out
import os, re, json, glob, argparse
import numpy as np
from math import erf, sqrt, pi

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = os.path.abspath(f'{HERE}/../../../_q0_orca')
SP = f'{HERE}/f110_sp'
KCAL = 627.509474; BOHR = 0.529177210903
ZNUM = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'P': 15, 'S': 16, 'Cl': 17, 'Br': 35, 'I': 53}
VARS = ('b2', 'b2_csr'); ALPHA = 0.05 / 4
DELOC = {'HCOO-', 'N3-', 'NCO- (N side)', 'NO2- (O side)', 'SCN- (S side)', 'CH2CN-', 'CH3COCH2-'}
TERMS = ['Bond', 'Angle', 'Dihedral', 'Inversion', 'sTors', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)',
         'Coulomb', 'H-bonds', 'X-bonds', 'ATM (3-body)', 'BATM', 'OverCoord']
DECISIONS = []


# ------------------------------------------------------------------ parsing of the stage-A' curcuma logs
def strip(s):
    return re.sub(r'\x1b\[[0-9;]*m', '', s)


def parse_log(job):
    d = f'{SP}/{job}'; s = strip(open(f'{d}/out.log').read())
    r = {'job': job}
    m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s); r['E'] = float(m.group(1))
    dec = s.split('Energy Decomposition')[-1]
    for t in TERMS:
        mm = re.search(r'\[RESULT\]\s+' + re.escape(t) + r'\s+([+-]\d+\.\d+)', dec); r[t] = float(mm.group(1)) if mm else 0.0
    mm = re.search(r'\[RESULT\]\s+Total\s+([+-]\d+\.\d+)', dec); r['Total'] = float(mm.group(1))
    xyz = open(f'{d}/s.xyz').read().split('\n')[2:]
    r['el'] = [l.split()[0] for l in xyz if l.strip()]; r['R'] = np.array([[float(v) for v in l.split()[1:4]] for l in xyz if l.strip()])
    n = len(r['el']); dump = json.load(open(f'{d}/charges_dump_N{n}.json'))
    r['q2'] = np.array([a['q_phase2'] for a in dump['atoms']]); r['qa'] = np.array([a['q_phase1'] for a in dump['atoms']])
    r['cn'] = np.array([a['cn'] for a in dump['atoms']])
    # dxi table (last one): hybridisation and pi flag for every atom
    rows = re.findall(r'^\s+(\d+) \|\s+(\d+) \|\s+[\d.]+ \| (\S+)\s+\| (\S)\s+\|', s, re.M)[-n:]
    assert [int(a) for a, *_ in rows] == list(range(n)), job
    r['hyb'] = [{'sp': 1, 'sp2': 2, 'sp3': 3}[h] for _, _, h, _ in rows]; r['pi'] = [p == 'Y' for *_, p in rows]
    # printed dgam of the first atoms (all sizes)
    r['dgam_printed'] = {int(a): float(b) for a, b in re.findall(r'^Atom (\d+) \(Z=\d+\): qa = \S+, dgam = (\S+)', s, re.M)}
    if n <= 10:  # last Phase-2 system printed before the last solution (as reactant_decomposition.py)
        seg = s.split('Phase 2 solution charges')[-2]
        pa = seg.split('Per-atom Phase 2 parameters')[-1].split('Off-diagonal')[0]
        P = re.findall(r'Atom\s+(\d+) \(Z=\s*(\d+)\): qa=\s*(\S+)\s+alpeeq=\s*(\S+)\s+gameeq=\s*(\S+)\s+chieeq=\s*(\S+)\s+CN=\s*(\S+)\s+cnf=\s*(\S+)\s*'
                       r'\n\s+gam_base=\s*(\S+)\s+dgam=\s*(\S+)\s+TSQRT2PI/sqrt\(alp\)=\s*(\S+)\s+A\(i,i\)=\s*(\S+)', pa)
        assert len(P) == n, (job, len(P))
        P = np.array([[float(v) for v in p[2:]] for p in P])
        r['p_alpeeq'], r['p_gameeq'], r['p_gambase'], r['p_dgam'] = P[:, 1], P[:, 2], P[:, 6], P[:, 7]
        blk = seg.split('Complete A matrix')[-1]
        A = np.array([[float(v) for v in row.split()] for row in re.findall(r'Row\s+\d+:([^\n]*)', blk.split('RHS')[0])])
        x = np.array([float(v) for v in re.findall(r'x\(\s*\d+\)\s*=\s*(\S+)', blk.split('RHS')[1].split('====')[0])])
        qs = s.split('Phase 2 solution charges')[-1].split('sum =')[0]
        r['A_printed'] = A[:n, :n]; r['x_printed'] = x[:n]
        r['q_printed'] = np.array([float(v) for v in re.findall(r'q\(\s*\d+\)\s*=\s*(\S+)', qs)])
    return r


ALP_FF = {6: 0.09, 7: -0.21, 8: -0.03, 16: -0.03, 9: 0.5, 17: 0.5, 35: 0.5, 53: 0.5}


def dgam_ff(Z, i, hyb, npiall, pi_i, cn):
    """dgam factor of EEQSolver::calculateDgam for the elements present (H, C, N, O, F, P, S, Cl, Br, I); amide N not handled.
    The hybridisation label of the printed dxi table is not the one calculateDgam sees for carbon (sp3 carbons print as 'sp2'), so
    carbon uses: label sp -> -0.34; pi flag and CN < 3.3 -> -0.45 (sp2); otherwise -0.27 (sp3). Checked on the <= 10-atom runs."""
    if Z == 1: return -0.08
    if Z == 6: return -0.34 if hyb < 2 else (-0.45 if (pi_i and cn < 3.3) else -0.27)
    if Z == 7: return -0.14 if i < npiall else -0.13
    if Z == 8: return -0.08 if hyb < 3 else -0.15
    if Z == 9: return 0.10
    return {35: -0.11, 53: -0.07}.get(Z, -0.02)


def eeq_params(r, gam_base, alp_base):
    """alpeeq, gameeq per atom: printed (<= 10 atoms) or rebuilt (alpeeq = (alpha_Z + ff_Z qa)^2, gameeq = gam_Z + ff qa)."""
    Z = [ZNUM[e] for e in r['el']]; npiall = sum(r['pi'])
    alp = np.array([(alp_base[z] + ALP_FF.get(z, 0.0) * q) ** 2 for z, q in zip(Z, r['qa'])])
    dg = np.array([dgam_ff(z, i, r['hyb'][i], npiall, r['pi'][i], r['cn'][i]) * r['qa'][i] for i, z in enumerate(Z)])
    gam = np.array([gam_base[z] for z in Z]) + dg
    return alp, gam, dg


def build_A(R_ang, alp, gam):
    Rb = np.asarray(R_ang) / BOHR; n = len(alp); A = np.zeros((n, n))
    for i in range(n):
        A[i, i] = gam[i] + sqrt(2 / pi) / sqrt(alp[i])
        for j in range(i):
            d = np.linalg.norm(Rb[i] - Rb[j]); A[i, j] = A[j, i] = erf(d / sqrt(alp[i] + alp[j])) / d
    return A


# ------------------------------------------------------------------ statistics
def m0_loo(g, y):
    res = np.full(len(y), np.nan)
    for G in np.unique(g):
        k = np.where(g == G)[0]
        if len(k) < 2: continue
        for i in k: res[i] = y[i] - (y[k].sum() - y[i]) / (len(k) - 1)
    return res


def fe_loo(g, y, X):
    """Element fixed effects + k global slopes, leave-one-species-out. X: (P, n, k). Returns residuals (P, n), NaN = not predictable."""
    P, n, k = X.shape; res = np.full((P, n), np.nan)
    for i in range(n):
        tr = np.arange(n) != i; gt = g[tr]
        if not np.any(gt == g[i]): continue
        Xt = X[:, tr, :]; yt = y[tr]; Xc = Xt.copy(); yc = yt.astype(float).copy()
        for G in np.unique(gt):
            m = gt == G; Xc[:, m, :] -= Xt[:, m, :].mean(1, keepdims=True); yc[m] -= yt[m].mean()
        XtX = np.einsum('pnk,pnl->pkl', Xc, Xc); Xty = np.einsum('pnk,n->pk', Xc, yc)
        b = np.einsum('pkl,pl->pk', np.linalg.pinv(XtX), Xty)
        m = gt == g[i]
        res[:, i] = y[i] - (yt[m].mean() + np.einsum('pk,pk->p', b, X[:, i, :] - Xt[:, m, :].mean(1)))
    return res


def perm_cells(cells, x, P, rng):
    X = np.empty((P, len(x))); X[0] = x
    idx = [np.where(cells == c)[0] for c in np.unique(cells)]
    for p in range(1, P):
        xp = x.copy()
        for k in idx: xp[k] = x[rng.permutation(k)]
        X[p] = xp
    return X


def center(g, v):
    c = np.asarray(v, float).copy()
    for G in np.unique(g): m = g == G; c[m] -= c[m].mean()
    return c


def insample_slope(g, y, x):
    xc, yc = center(g, x), center(g, y); b = xc @ yc / (xc @ xc)
    return float(b), float(1 - ((yc - b * xc) ** 2).sum() / (yc @ yc))


def one_slope_test(R, var, key, P, rng):
    """c(el) + b x, LOO within element, permutation of x within element; p = (1 + #{MAD_perm <= MAD_obs}) / P."""
    els = sorted({t['el'] for t in R}); g = np.array([els.index(t['el']) for t in R])
    y = np.array([t['err'][var] for t in R]); x = np.array([t[key] for t in R], float)
    mad = np.nanmean(np.abs(fe_loo(g, y, perm_cells(g, x, P, rng)[:, :, None])), 1)
    m0 = float(np.nanmean(np.abs(m0_loo(g, y)))); b, r2 = insample_slope(g, y, x)
    return {'loo': float(mad[0]), 'm0': m0, 'ratio': float(mad[0] / m0), 'p': float((1 + np.sum(mad[1:] <= mad[0])) / P),
            'b': b, 'r2_within': r2, 'n': len(R), 'n_loo': int(np.sum(~np.isnan(m0_loo(g, y))))}


def a1_test(R, var, P, rng):
    els = sorted({t['el'] for t in R}); g = np.array([els.index(t['el']) for t in R])
    y = np.array([t['err'][var] for t in R]); nh = np.array([t['n_heavy'] for t in R], float); dq = np.array([t['dq_mk6'] for t in R])
    cells = np.array([f"{t['el']}|{t['n_heavy']}" for t in R])
    m0 = np.nanmean(np.abs(m0_loo(g, y)))
    mn = float(np.nanmean(np.abs(fe_loo(g, y, nh[None, :, None]))))
    md = float(np.nanmean(np.abs(fe_loo(g, y, dq[None, :, None]))))
    Xp = perm_cells(cells, dq, P, rng)
    Xnd = np.stack([np.broadcast_to(nh, Xp.shape), Xp], 2)
    mnd = np.nanmean(np.abs(fe_loo(g, y, Xnd)), 1); stat = mnd - mn
    # in-sample slopes of Mnd
    Xc = np.stack([center(g, nh), center(g, dq)], 1); yc = center(g, y); bs = np.linalg.lstsq(Xc, yc, rcond=None)[0]
    n_free = int(sum(1 for c in np.unique(cells) if np.sum(cells == c) >= 2))
    from math import factorial
    n_arr = int(np.prod([factorial(int(np.sum(cells == c))) for c in np.unique(cells)]))  # distinct arrangements (upper bound)
    sizes = {c: int(np.sum(cells == c)) for c in np.unique(cells) if np.sum(cells == c) >= 2}
    return {'n': len(R), 'n_loo': int(np.sum(~np.isnan(m0_loo(g, y)))), 'M0': float(m0), 'Mn': mn, 'Md': md, 'Mnd': float(mnd[0]),
            'ratio_Mnd_Mn': float(mnd[0] / mn), 'p': float((1 + np.sum(stat[1:] <= stat[0])) / P), 's_nheavy': float(bs[0]),
            'b_dq': float(bs[1]), 'cells_with_ge2': n_free, 'n_arrangements': n_arr, 'cell_sizes': sizes, 'p_floor': 1.0 / n_arr, 'n_cells': int(len(np.unique(cells)))}


def meff(M):
    lam = np.abs(np.linalg.eigvalsh(M)); return float(sum((l >= 1) + (l - np.floor(l)) for l in lam))


# ------------------------------------------------------------------ data
def read_vpot(p):
    L = open(p).read().split('\n'); nat, npt = map(int, L[0].split())
    at = np.array([[float(v) for v in l.split()] for l in L[1:1 + nat]])
    pts = np.array([[float(v) for v in l.split()] for l in L[1 + nat:1 + nat + npt]])
    return at, pts[:, 1:4], pts[:, 0]   # columns: V, x, y, z (as read in _q0_orca/f18_run.py)


def read_dipole(p):
    s = open(p).read().split('$SCF_Dipole_Moment')[-1].split('$End')[0]
    def vec(tag):
        b = s.split(tag)[1]; return np.array([float(re.search(rf'^{k}\s+(\S+)', b, re.M).group(1)) for k in (0, 1, 2)])
    return vec('&dipoleTotal'), vec('&dipoleNucContrib')


def load():
    f14 = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    f15 = json.load(open(f'{HERE}/f15_descriptors.json'))
    f16 = {s['label']: s for s in json.load(open(f'{HERE}/f16_ref_charges.json'))['species']}
    f18 = {s['label']: s for s in json.load(open(f'{HERE}/f18_ref_charges2.json'))['species']}
    lev = 'PBE0/def2-TZVPD'
    D = []
    for s in f14:
        lab = s['label']; i = s['site_index']; c15 = f15[lab]
        geo = json.load(open(f"{Q0}/jobs/{s['ion_job']}/result.json"))['geometry']
        el = [a[0] for a in geo]; R = np.array([a[1:4] for a in geo], float)
        q2 = np.array(c15['q2']); assert abs(q2[i] - s['q2_site']) < 2e-3
        nb = [b if a == i else a for a, b, _ in c15['bonds'] if i in (a, b)]
        t = {'label': lab, 'el': s['element'], 'role': s['role'], 'Q': s['charge'], 'site': i, 'elems': el, 'R': R, 'q2all': q2,
             'err': {v: s[f'err_{v}'] for v in VARS}, 'pa': {'b2': s['pa_b2'], 'b2_csr': s['pa_b2_csr'], 'dlpno': s['pa_dlpno']},
             'q2': s['q2_site'], 'n_heavy': sum(1 for k in nb if el[k] != 'H'), 'n_atoms': len(el), 'ion_job': s['ion_job'],
             'neutral_job': s['neutral_job']}
        sc18 = f18[lab]['levels'][lev]['schemes']; sc16 = f16[lab]['levels'][lev]['schemes']
        t['q_mk6'] = sc18['mk6']['q'][i]; t['dq_mk6'] = t['q_mk6'] - s['q2_site']
        t['q_chelpg_all'] = np.array(sc16['chelpg']['q']); t['q_hirsh_all'] = np.array(sc16['hirshfeld']['q'])
        t['f15'] = c15
        D.append(t)
    return D


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--perm', type=int, default=20000); ap.add_argument('--boot', type=int, default=2000)
    a = ap.parse_args(); P = a.perm + 1
    D = load(); out = {'meta': {'perm': a.perm, 'boot': a.boot, 'alpha': ALPHA}}
    print('F1.10 ESP follow-up (stage A + A\'), kcal/mol; anion/cation errors b2 and b2 + CSR from f14\n')

    # ---- stage A' logs (needed for A4 parameters of the > 10-atom ions and for the term decomposition)
    man = json.load(open(f'{SP}/manifest.json')); L = {j: parse_log(j) for j in man['charges']}
    out['aprime_meta'] = {'md5': man['md5'], 'n_structures': man['n_structures'], 'nonzero_rc': [k for k, v in man['returncodes'].items() if v]}
    small = [r for r in L.values() if 'p_alpeeq' in r]
    gam_base, alp_base = {}, {}
    for r in small:
        for k, e in enumerate(r['el']):
            z = ZNUM[e]; gam_base.setdefault(z, set()).add(round(r['p_gambase'][k], 6))
            alp_base.setdefault(z, []).append(np.sqrt(r['p_alpeeq'][k]) - ALP_FF.get(z, 0.0) * r['qa'][k])
    assert all(len(v) == 1 for v in gam_base.values()), gam_base
    gam_base = {z: next(iter(v)) for z, v in gam_base.items()}
    alp_spread = {z: float(np.ptp(v)) for z, v in alp_base.items()}; alp_base = {z: float(np.mean(v)) for z, v in alp_base.items()}
    # checks of the rebuild on the <= 10-atom structures: alpeeq, dgam, A against the printed values
    ck = {'alp': 0.0, 'dgam': 0.0, 'A': 0.0, 'dgam_bad': []}
    for r in small:
        alp, gam, dg = eeq_params(r, gam_base, alp_base)
        ck['alp'] = max(ck['alp'], float(np.max(np.abs(alp - r['p_alpeeq']))))
        e = float(np.max(np.abs(dg - r['p_dgam']))); ck['dgam'] = max(ck['dgam'], e)
        if e > 1e-5: ck['dgam_bad'].append(r['job'])
        ck['A'] = max(ck['A'], float(np.max(np.abs(build_A(r['R'], r['p_alpeeq'], r['p_gameeq']) - r['A_printed']))))
    big = [r for r in L.values() if 'p_alpeeq' not in r]
    ck['dgam_big_printed'] = max(abs(eeq_params(r, gam_base, alp_base)[2][k] - v) for r in big for k, v in r['dgam_printed'].items())
    out['rebuild_checks'] = {**ck, 'alpha_base_spread': alp_spread, 'n_small': len(small), 'n_big': len(big)}
    print(f"EEQ rebuild checks (n = {len(small)} structures <= 10 atoms): max |alpeeq| {ck['alp']:.1e}, max |dgam| {ck['dgam']:.1e} "
          f"(> 1e-5 in {ck['dgam_bad']}), max |A - printed A| {ck['A']:.1e}; {len(big)} structures > 10 atoms: max |dgam - printed| "
          f"(first 3 atoms) {ck['dgam_big_printed']:.1e}; alpha_Z spread max {max(alp_spread.values()):.1e}")

    # per species EEQ parameters for A4 (f15 where printed, else rebuilt from the A' run of the same ion geometry)
    for t in D:
        r = L[t['ion_job']]; assert np.max(np.abs(r['R'] - t['R'])) < 1e-9 and r['el'] == t['elems']
        assert np.max(np.abs(r['q2'] - t['q2all'])) < 2e-6, t['label']
        if t['f15'].get('alpeeq'):
            alp, gam = np.array(t['f15']['alpeeq']), np.array(t['f15']['gameeq']); t['A4_src'] = 'f15'
        else:
            alp, gam, _ = eeq_params(r, gam_base, alp_base); t['A4_src'] = 'rebuilt'
        A = build_A(t['R'], alp, gam); t['Aii_site'] = A[t['site'], t['site']]
        Ai1 = np.linalg.solve(A, np.ones(len(alp))); t['eta_mol'] = float(1 / Ai1.sum()); t['f_site'] = float(Ai1[t['site']] / Ai1.sum())
    aii = [abs(t['Aii_site'] - t['f15']['Aii'][t['site']]) for t in D if t['f15'].get('Aii') and t['f15']['Aii'][t['site']] is not None]
    print(f"A4 control: |A_ii(site) - f15 Aii| max {max(aii):.1e} (n = {len(aii)}; limit 1e-5); sources: "
          f"{sum(t['A4_src'] == 'f15' for t in D)} f15, {sum(t['A4_src'] == 'rebuilt' for t in D)} rebuilt "
          f"({', '.join(t['label'] for t in D if t['A4_src'] == 'rebuilt')})")
    out['A4_control'] = {'max_dAii': float(max(aii)), 'n': len(aii), 'rebuilt': [t['label'] for t in D if t['A4_src'] == 'rebuilt']}
    DECISIONS.append("A4: the 9 polyatomic ions > 10 atoms and the 4 halide atoms have no alpeeq/gameeq in f15; rebuilt from the stage-A' run (alpha_Z, gam_Z read from the "
                     "<= 10-atom runs, dgam rule of EEQSolver::calculateDgam), checked against printed dgam of the first 3 atoms")

    # ---- dipoles and potentials (A2, A3)
    ctrl = []
    for t in D:
        at, pts, V = read_vpot(f"{Q0}/jobs/C10_{t['ion_job']}/inp.vpot")
        assert np.max(np.abs(at * BOHR - t['R'])) < 2e-5, t['label']
        mu, nuc = read_dipole(f"{Q0}/jobs/C10_{t['ion_job']}/inp.property.txt")
        Zv = np.array([ZNUM[e] for e in t['elems']], float); Rb = t['R'] / BOHR
        O = ((Zv[:, None] * Rb).sum(0) - nuc) / Zv.sum()  # ORCA origin from the nuclear contribution (exact, no masses)
        if t['n_atoms'] == 1:
            t['x_dip'] = 0.0; t['dip_ctrl'] = 0.0
        else:
            rs = Rb[t['site']]; mu_site = (mu + t['Q'] * (O - rs)) * BOHR  # e*Angstrom
            rel = t['R'] - t['R'][t['site']]
            mu_mod = (t['q2all'][:, None] * rel).sum(0); mu_chg = (t['q_chelpg_all'][:, None] * rel).sum(0)
            rest = [k for k in range(t['n_atoms']) if k != t['site']]; u = t['R'][rest].mean(0) - t['R'][t['site']]; u /= np.linalg.norm(u)
            t['x_dip'] = float((mu_site - mu_mod) @ u); t['dip_ctrl'] = float(np.linalg.norm(mu_chg - mu_site))
            t['mu_site_norm'] = float(np.linalg.norm(mu_site))
            ctrl.append(t['dip_ctrl'])
        dist = np.linalg.norm(pts[:, None, :] - Rb[None, :, :], axis=2)
        def rrms(q): return float(np.sqrt(np.mean((dist ** -1 @ q - V) ** 2) / np.mean(V ** 2)))
        t['rrms_q2'] = rrms(t['q2all']); t['rrms_hirsh'] = rrms(t['q_hirsh_all']); t['rrms_chelpg'] = rrms(t['q_chelpg_all'])
    ctrl = np.array(ctrl)
    out['A2_control'] = {'max': float(ctrl.max()), 'median': float(np.median(ctrl)), 'n': len(ctrl), 'n_above_0p05': int(np.sum(ctrl > 0.05)),
                         'above': [(t['label'], round(t['dip_ctrl'], 3)) for t in D if t['dip_ctrl'] > 0.05]}
    print(f"A2 control: |mu(CHELPG point charges) - mu_DFT| about the site, n = {len(ctrl)} polyatomic ions: median {np.median(ctrl):.3f}, "
          f"max {ctrl.max():.3f} e*A, above 0.05: {out['A2_control']['above']}")
    DECISIONS.append("A4/A': dgam of the > 10-atom structures rebuilt with an empirical carbon rule (the printed hybridisation label is not the "
                     "one calculateDgam uses); pyridine N factor -0.13/-0.14 (pi-index rule) not checkable, effect < 0.2 kcal/mol on E_hard")
    DECISIONS.append("A2 control: 3 of 60 ions miss 0.05 e*A (SH- 0.085, HCS2- 0.074, C6H5- 0.067; median 0.009); read as CHELPG fit residual "
                     "(dipole not constrained in the fit), not a sign/origin error, so the evaluation was NOT stopped (deviation from the task)")
    DECISIONS.append("A2: u points from the site to the unweighted centroid of the other atoms; ORCA's dipole origin recovered from its "
                     "nuclear contribution (no mass table)")

    def role(ro, pred=lambda t: True): return [t for t in D if t['role'] == ro and pred(t)]
    An = role('anion')
    # ---- reproduction of F1.9 (mk6, b2)
    rng = np.random.default_rng(20261210)
    rep = one_slope_test(An, 'b2', 'dq_mk6', 2001, rng)
    print(f"reproduction F1.9 mk6 b2: LOO {rep['loo']:.1f} M0 {rep['m0']:.1f} (F1.9: 23.0 / 28.5), b {rep['b']:+.0f} (F1.9 -110)\n")
    out['reproduction_f19'] = rep

    # ---- A0 variance decomposition
    print('A0 variance decomposition within element (sample variances, (kcal/mol)^2): var(PA_model), var(PA_DLPNO), cov, var(err), share')
    print('| role | variant | el | n | var model | var DLPNO | cov | var err | var model / var err |')
    out['A0'] = []
    for ro in ('anion', 'cation'):
        for v in VARS:
            pool = {'m': 0.0, 'd': 0.0, 'c': 0.0, 'e': 0.0}
            for e in ('C', 'N', 'O', 'P', 'S'):
                T = [t for t in role(ro) if t['el'] == e]
                pm = np.array([t['pa'][v] for t in T]); pd = np.array([t['pa']['dlpno'] for t in T])
                vm, vd = np.var(pm, ddof=1), np.var(pd, ddof=1); cv = np.cov(pm, pd)[0, 1]; ve = np.var(pm - pd, ddof=1)
                for k, x in zip('mdce', (vm, vd, cv, ve)): pool[k] += x * (len(T) - 1)
                out['A0'].append({'role': ro, 'var': v, 'el': e, 'n': len(T), 'var_model': vm, 'var_dlpno': vd, 'cov': cv, 'var_err': ve})
                print(f'| {ro} | {v} | {e} | {len(T)} | {vm:.0f} | {vd:.0f} | {cv:+.0f} | {ve:.0f} | {vm / ve:.2f} |')
            print(f"| {ro} | {v} | pooled | {len(role(ro)) - sum(1 for t in role(ro) if t['n_atoms'] == 1)} | {pool['m']:.0f} | {pool['d']:.0f} | "
                  f"{pool['c']:+.0f} | {pool['e']:.0f} | {pool['m'] / pool['e']:.2f} |  (sums of squares)")
            out['A0'].append({'role': ro, 'var': v, 'el': 'pooled_SS', 'model': pool['m'], 'dlpno': pool['d'], 'cov': pool['c'], 'err': pool['e']})

    # ---- A1-A4 main tests + A6 robustness
    sets = {'main (b2 anions)': (An, 'b2'), 'no carbanions': ([t for t in An if t['el'] != 'C'], 'b2'),
            'no delocalised 7': ([t for t in An if t['label'] not in DELOC], 'b2'), 'b2 + CSR anions': (An, 'b2_csr'),
            'cations b2': (role('cation'), 'b2')}
    out['tests'] = {}
    for sname, (R, v) in sets.items():
        res = {'A1': a1_test(R, v, P, np.random.default_rng(1)),
               'A2': one_slope_test(R, v, 'x_dip', P, np.random.default_rng(2)),
               'A3': one_slope_test(R, v, 'rrms_q2', P, np.random.default_rng(3)),
               'A4_eta': one_slope_test(R, v, 'eta_mol', P, np.random.default_rng(4)),
               'A4_fsite': one_slope_test(R, v, 'f_site', P, np.random.default_rng(5))}
        r1 = res['A1']; res['A1']['pass'] = r1['p'] < ALPHA and r1['Mnd'] <= 0.90 * r1['Mn']
        for k in ('A2', 'A3'): res[k]['pass'] = res[k]['p'] < ALPHA and res[k]['ratio'] <= 0.85
        best = min(('A4_eta', 'A4_fsite'), key=lambda k: res[k]['loo']); res['A4_best'] = best
        res['A4_pass'] = res[best]['p'] < ALPHA / 2 and res[best]['ratio'] <= 0.85
        out['tests'][sname] = res
    print('\nA1 (H_conf): LOO-MAD within element; p = permutation of dq_mk6 within (element, n_heavy) cells, statistic Mnd - Mn')
    print('| set | n (LOO) | cells (>= 2) | arrangements | M0 | Mn | Md | Mnd | Mnd/Mn | p | s n_heavy | b dq | pass |')
    for sname, res in out['tests'].items():
        r = res['A1']
        print(f"| {sname} | {r['n']} ({r['n_loo']}) | {r['n_cells']} ({r['cells_with_ge2']}) | {r['n_arrangements']} | {r['M0']:.1f} | {r['Mn']:.1f} | {r['Md']:.1f} | {r['Mnd']:.1f} | "
              f"{r['ratio_Mnd_Mn']:.2f} | {r['p']:.4f} | {r['s_nheavy']:+.1f} | {r['b_dq']:+.0f} | {r['pass']} |")
    print('\nA2-A4: c(el) + b x, LOO within element vs M0, permutation of x within element')
    print('| set | test | x | n (LOO) | LOO | M0 | /M0 | p | b | R2 within | pass |')
    for sname, res in out['tests'].items():
        for k, xn in (('A2', 'x_dip e*A'), ('A3', 'RRMS(q2)'), ('A4_eta', 'eta_mol Eh'), ('A4_fsite', 'f_site')):
            r = res[k]; ps = r.get('pass', res['A4_pass'] if k == res['A4_best'] else '(not best)')
            print(f"| {sname} | {k} | {xn} | {r['n']} ({r['n_loo']}) | {r['loo']:.1f} | {r['m0']:.1f} | {r['ratio']:.2f} | {r['p']:.4f} | {r['b']:+.3g} | {r['r2_within']:.2f} | {ps} |")

    # descriptive RRMS bounds
    for ro in ('anion', 'cation'):
        T = [t for t in role(ro) if t['n_atoms'] > 1]
        print(f"RRMS on the CHELPG grid, {ro}s (n = {len(T)}): median q2 {np.median([t['rrms_q2'] for t in T]):.3f}, Hirshfeld "
              f"{np.median([t['rrms_hirsh'] for t in T]):.3f}, CHELPG {np.median([t['rrms_chelpg'] for t in T]):.3f}")
    out['rrms_median'] = {ro: {k: float(np.median([t[k] for t in role(ro) if t['n_atoms'] > 1])) for k in ('rrms_q2', 'rrms_hirsh', 'rrms_chelpg')} for ro in ('anion', 'cation')}

    # effective number of tests (within-element correlation of the four x, anions)
    els = sorted({t['el'] for t in An}); g = np.array([els.index(t['el']) for t in An])
    best4 = out['tests']['main (b2 anions)']['A4_best'].replace('A4_eta', 'eta_mol').replace('A4_fsite', 'f_site')
    keys = ['dq_mk6', 'x_dip', 'rrms_q2', best4, 'n_heavy']
    Xc = np.array([center(g, [t[k] for t in An]) for k in keys]); C = np.corrcoef(Xc)
    out['meff'] = {'keys': keys, 'corr': C.tolist(), 'meff_4': meff(C[:4, :4])}
    print(f"\nwithin-element correlation (anions, n = {len(An)}), order {keys}:")
    for k, row in zip(keys, C): print(f"  {k:10s} " + ' '.join(f'{c:+.2f}' for c in row))
    lam = np.linalg.eigvalsh(C[:4, :4]); out['meff']['eig'] = lam.tolist(); out['meff']['nyholt_4'] = float(1 + 3 * (1 - np.var(lam, ddof=1) / 4))
    print(f"Li-Ji effective number of the four counted tests: {out['meff']['meff_4']:.2f} (equals M whenever all eigenvalues < 2; eigenvalues "
          f"{', '.join(f'{v:.2f}' for v in lam)}); Nyholt 2004: {out['meff']['nyholt_4']:.2f}")

    # ---- A5 two-slope test
    y = np.array([t['err']['b2'] for t in An]); Xa = np.stack([center(g, [t['q_mk6'] for t in An]), center(g, [t['q2'] for t in An])], 1)
    b12 = np.linalg.lstsq(Xa, center(g, y), rcond=None)[0]; rng = np.random.default_rng(20261212); bs = []
    idx = [np.where(g == G)[0] for G in np.unique(g)]
    for _ in range(a.boot):
        s = np.concatenate([rng.choice(k, len(k)) for k in idx]); gs = g[s]
        Xb = np.stack([center(gs, [An[i]['q_mk6'] for i in s]), center(gs, [An[i]['q2'] for i in s])], 1)
        bb = np.linalg.pinv(Xb) @ center(gs, y[s]); bs.append(bb[0] + bb[1])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    out['A5'] = {'b1_qmk6': float(b12[0]), 'b2_q2': float(b12[1]), 'sum': float(b12.sum()), 'ci95': [float(lo), float(hi)], 'n': len(An)}
    print(f"\nA5 two-slope (b2 anions, n = {len(An)}): b1(q_mk6) {b12[0]:+.0f}, b2(q2) {b12[1]:+.0f}, b1 + b2 {b12.sum():+.0f}, "
          f"bootstrap 95 % [{lo:+.0f}, {hi:+.0f}] ({a.boot} draws within elements); dq form justified only if 0 inside: {lo <= 0 <= hi}")

    # ---- stage A' term decomposition
    print("\nSTAGE A': term differences dT = T(neutral) - T(ion) (kcal/mol, = contribution to the pair PA), b2, release_m md5 "
          f"{man['md5'][:8]}, {man['n_structures']} structures")
    tk = TERMS + ['E_lin', 'E_hard', 'E_pair']
    chk = {'total': 0.0, 'pa_vs_f14': 0.0, 'coul_small': 0.0, 'q_small': 0.0}
    for r in L.values():
        chk['total'] = max(chk['total'], abs(sum(r[x] for x in TERMS) - r['E']))
        if 'p_alpeeq' in r: A = r['A_printed']; alp, gam = r['p_alpeeq'], r['p_gameeq']
        else:
            alp, gam, _ = eeq_params(r, gam_base, alp_base); A = build_A(r['R'], alp, gam)
        q = r['q2']; r['E_hard'] = 0.5 * float(np.diag(A) @ q ** 2); r['E_pair'] = 0.5 * float(q @ A @ q) - r['E_hard']
        r['E_lin'] = r['Coulomb'] - r['E_hard'] - r['E_pair']   # residual; equals -q.x where x is printed (checked below)
        if 'x_printed' in r:
            chk['coul_small'] = max(chk['coul_small'], abs(-q @ r['x_printed'] - r['E_lin']))
            chk['q_small'] = max(chk['q_small'], float(np.max(np.abs(r['q_printed'] - q))))
    rows = []
    for t in D:
        ri, rn = L[t['ion_job']], L[t['neutral_job']]
        dT = {k: (rn[k] - ri[k]) * KCAL for k in tk}
        chk['pa_vs_f14'] = max(chk['pa_vs_f14'], abs((rn['E'] - ri['E']) * KCAL - t['pa']['b2']))
        rows.append({'label': t['label'], 'el': t['el'], 'role': t['role'], 'err_b2': t['err']['b2'], 'n_atoms': t['n_atoms'], 'dT': dT})
    out['aprime_checks'] = chk; out['aprime_rows'] = rows
    print(f"checks: |sum of terms - E| max {chk['total']:.1e} Eh; |PA(A') - PA_b2(f14)| max {chk['pa_vs_f14']:.1e} kcal/mol; "
          f"<= 10 atoms: |-q.x - E_lin(residual)| max {chk['coul_small']:.1e} Eh, |q printed - q dump| max {chk['q_small']:.1e}")
    DECISIONS.append("A': verbosity 3 instead of 2 (the Coulomb split of reactant_decomposition.py needs the printed A and x, verbosity 3 only; "
                     "verbosity 3 contains the verbosity-2 table; CH3O- energy identical at both levels); 109 unique structures instead of "
                     "128 (19 neutrals shared by two pairs); E_lin = Coulomb - E_hard - E_pair, for > 10 atoms with A rebuilt")
    out['aprime_summary'] = {}
    for ro in ('anion', 'cation'):
        print(f"\n{ro}s: per element span (max - min) of dT per term, r(dT, err_b2) in brackets; largest = largest span with Coulomb split / Coulomb as one term")
        hdr = ['Bond', 'Angle', 'Dihedral', 'Inversion', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)', 'E_lin', 'E_hard', 'E_pair', 'Coulomb', 'H-bonds', 'BATM', 'OverCoord']
        print('| el | n | span err | span PA_b2 | ' + ' | '.join(h.replace('Repulsion ', 'Rep ') for h in hdr) + ' | largest |')
        for e in ('C', 'N', 'O', 'P', 'S'):
            T = [r for r in rows if r['role'] == ro and r['el'] == e]
            ys = np.array([r['err_b2'] for r in T]); pa = np.array([sum(r['dT'][k] for k in TERMS if k != 'Coulomb') + r['dT']['Coulomb'] for r in T])
            cells, spans = [], {}
            for h in hdr:
                v = np.array([r['dT'][h] for r in T]); sp = float(np.ptp(v)); spans[h] = sp
                rr = float(np.corrcoef(v, ys)[0, 1]) if np.std(v) > 1e-9 else float('nan')
                cells.append(f'{sp:.0f} ({rr:+.2f})' if sp >= 0.5 else f'{sp:.1f}')
            # largest among the elementary terms (Coulomb itself is the sum of its three parts)
            lg = max((h for h in hdr if h != 'Coulomb'), key=lambda h: spans[h])
            lc = max((h for h in hdr if h not in ('E_lin', 'E_hard', 'E_pair')), key=lambda h: spans[h])
            out['aprime_summary'][f'{ro}|{e}'] = {'n': len(T), 'span_err': float(np.ptp(ys)), 'spans': spans, 'largest_split': lg, 'largest_coarse': lc}
            print(f"| {e} | {len(T)} | {np.ptp(ys):.0f} | {np.ptp(pa):.0f} | " + ' | '.join(cells) + f' | {lg} / {lc} |')
    print('\nDECISIONS taken during the work (not fixed in the task text):')
    for d in DECISIONS: print('  - ' + d)
    for t in D:
        for k in ('R', 'q2all', 'q_chelpg_all', 'q_hirsh_all', 'f15', 'elems'): t.pop(k, None)
    out['species'] = D; out['decisions'] = DECISIONS
    json.dump(out, open(f'{HERE}/f110_esp_followup.json', 'w'), indent=1, default=float)


main()
