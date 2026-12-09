#!/usr/bin/env python3
# Claude Generated (Dec 10, 2026, RWP-Q F1.9). Does the ESP-charge error at the site atom, dq = q_scheme(site) - q2(site)
# (q2 = curcuma Phase-2 charge), explain the proton-affinity (PA) error (curcuma - DLPNO, kcal/mol) of the 64 species of
# f14_species_table.json within element and role? Diagnostic only: no model is built, no parameter goes into the code.
# Offline: f14_species_table.json (errors b2, b2 + CSR), f16_ref_charges.json (ORCA CHELPG PBE0), f18_ref_charges2.json
# (mk, mk6, resp, chelpg_own, becke; PBE0/def2-TZVPD density), f15_descriptors.json (curcuma q2 of all atoms). No curcuma/ORCA run.
#
# Hypothesis and criterion fixed by the operator before the evaluation (nothing added afterwards):
#   H2  err = c(element, role) + b_role * dq,   dq = q_scheme(site) - q2(site), one global slope per role
#   schemes: mk, mk6, resp, chelpg_own (replicate, control), becke (counter-check), chelpg (ORCA, F1.7 reference)
#   x variants b2, b2 + CSR -> 12 tests. Primary role: anions (n = 35, 31 predictable; the four halide anions are singletons).
#   Cations are reported with the same machinery, not part of the verdict.
#   Evaluation: leave-one-species-out within element (LOO-MAD) vs M0 (element constant), permutation test of dq within element
#   (2000 permutations, p = (1 + #{MAD_perm <= MAD_obs}) / 2001, lower limit 1/2001), a declared second run with 20000 permutations
#   for all 12 (control, not the verdict), Bonferroni 0.05/12 = 0.0042.
#   Criterion per test (anions): (a) LOO-MAD <= 0.85 M0; (b) p(2000) < 0.0042; (c) b < 0 and 0.3 <= |b|/J_bar <= 1.0
#   (J_bar = species-weighted atomic IE - EA of the anion elements, Q0 table, kcal/mol; the task also quotes 100-400 kcal/mol/e,
#   reported as a second reading). Overall: 'confirmed' if >= 2 of {mk, mk6, resp} meet (a)-(c) in a variant;
#   'CHELPG/ESP artefact' if only fits on identical point sets pass ({chelpg, chelpg_own}: same lattice; {mk6, resp}: same points);
#   'not confirmed' otherwise.
# Additional: effective number of tests (Li & Ji 2005 eigenvalue count on the within-element correlation of the 6 dq vectors,
#   times the same count for the 2 error variants); (i) leave-one-element-out of the best counted form; (ii) mk group-sum
#   dq_group = Q_mk(group) - Q2(group), group = site + atoms with |q2| > 0.2; (iii) in-sample R^2 within elements and the spread of
#   b*dq in kcal/mol; (iv) the 7 anions with the largest |M0 LOO residual| with their dq; repeat of the 12 tests without carbanions.
# Status: AI-generated, machine-run, not reviewed.
# usage: python3 f19_esp_charge_error.py [--perm 2000] [--refine 20000]
import os, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EV = 23.060548
J_EV = {'C': 9.97, 'N': 14.73, 'O': 12.11, 'F': 13.97, 'P': 9.81, 'S': 8.21, 'Cl': 9.28, 'Br': 8.31, 'I': 7.28}  # Q0 atomic table (as f17)
LEV = 'PBE0/def2-TZVPD'
SCHEMES = ('mk', 'mk6', 'resp', 'chelpg_own', 'becke', 'chelpg')
VARS = ('b2', 'b2_csr'); ROLES = ('anion', 'cation'); NTEST = 12; ALPHA = 0.05 / NTEST
M0_EXPECT = {'b2': 28.5, 'b2_csr': 33.7}


def load():
    f14 = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    f16 = {s['label']: s for s in json.load(open(f'{HERE}/f16_ref_charges.json'))['species']}
    f18 = {s['label']: s for s in json.load(open(f'{HERE}/f18_ref_charges2.json'))['species']}
    desc = json.load(open(f'{HERE}/f15_descriptors.json'))
    D = []
    for s in f14:
        lab = s['label']; i = s['site_index']; a, b = f16[lab], f18[lab]
        gi = a['group_indices']; assert b['group_indices'] == gi and b['site_index'] == i == a['site_index']
        q2all = desc[lab]['q2']; assert abs(q2all[i] - s['q2_site']) < 2e-3
        Q2g = float(sum(q2all[k] for k in gi))
        t = {'label': lab, 'el': s['element'], 'role': s['role'], 'err': {v: s[f'err_{v}'] for v in VARS}, 'q2': s['q2_site'],
             'x': {}, 'q': {}}
        for sc in SCHEMES:
            src = a if sc == 'chelpg' else b
            r = src['levels'][LEV]['schemes'][sc]; q = r['q']; assert abs(q[i] - r['site']) < 1e-9
            t['q'][sc] = q[i]; t['x'][sc] = q[i] - s['q2_site']
            if sc == 'mk': t['x']['mk_group'] = float(sum(q[k] for k in gi)) - Q2g
        D.append(t)
    return D


def loo_fe(groups, y, X):
    """Element fixed effects + one slope; LOO residuals (P, n), NaN for singleton elements (as f17)."""
    P, n = X.shape; res = np.full((P, n), np.nan)
    ug = np.unique(groups); idx = [np.where(groups == g)[0] for g in ug]
    Sx = np.stack([X[:, k].sum(1) for k in idx], 1); Sy = np.array([y[k].sum() for k in idx])
    Sxx = np.stack([(X[:, k] ** 2).sum(1) for k in idx], 1); Sxy = np.stack([(X[:, k] * y[k]).sum(1) for k in idx], 1)
    N = np.array([len(k) for k in idx], float)
    Cxx = Sxx - Sx ** 2 / N; Cxy = Sxy - Sx * Sy / N; Txx = Cxx.sum(1); Txy = Cxy.sum(1)
    for gpos, k in enumerate(idx):
        if len(k) < 2: continue
        for i in k:
            n1 = N[gpos] - 1; sx = Sx[:, gpos] - X[:, i]; sy = Sy[gpos] - y[i]
            sxx = Sxx[:, gpos] - X[:, i] ** 2; sxy = Sxy[:, gpos] - X[:, i] * y[i]
            cxx = sxx - sx ** 2 / n1; cxy = sxy - sx * sy / n1
            txx = Txx - Cxx[:, gpos] + cxx; txy = Txy - Cxy[:, gpos] + cxy
            bb = np.where(txx > 1e-14, txy / np.where(txx > 1e-14, txx, 1.0), 0.0)
            res[:, i] = y[i] - (sy / n1 + bb * (X[:, i] - sx / n1))
    return res


def center(groups, v):
    c = v.astype(float).copy()
    for g in np.unique(groups): m = groups == g; c[m] -= v[m].mean()
    return c


def insample(groups, y, x):
    xc = center(groups, x); yc = center(groups, y)
    b = (xc @ yc) / (xc @ xc); ssw = yc @ yc
    return float(b), float(1 - ((yc - b * xc) ** 2).sum() / ssw), float(np.std(b * xc)), float(np.std(yc)), float(np.ptp(b * xc))


def m0_loo(groups, y):
    res = np.full(len(y), np.nan)
    for g in np.unique(groups):
        k = np.where(groups == g)[0]
        if len(k) < 2: continue
        for i in k: res[i] = y[i] - (y[k].sum() - y[i]) / (len(k) - 1)
    return res


def perm_X(groups, x, P, rng):
    X = np.empty((P, len(x))); X[0] = x
    for p in range(1, P):
        xp = x.copy()
        for g in np.unique(groups):
            k = np.where(groups == g)[0]; xp[k] = x[rng.permutation(k)]
        X[p] = xp
    return X


def run(R, var, xk, P, rng):
    els = sorted({t['el'] for t in R}); g = np.array([els.index(t['el']) for t in R])
    y = np.array([t['err'][var] for t in R]); x = np.array([t['x'][xk] for t in R])
    res = loo_fe(g, y, perm_X(g, x, P, rng)); mad = np.nanmean(np.abs(res), 1)
    m0 = m0_loo(g, y); b, r2, sdbx, sdy, ptp = insample(g, y, x)
    return {'loo_mad': float(mad[0]), 'm0': float(np.nanmean(np.abs(m0))), 'n_loo': int(np.sum(~np.isnan(res[0]))), 'n': len(R),
            'p': float((1 + np.sum(mad[1:] <= mad[0])) / P), 'slope': b, 'r2_within': r2, 'sd_bdq': sdbx, 'sd_err_within': sdy,
            'range_bdq': ptp}


def meff(M):
    """Li & Ji (2005): effective number of tests from the eigenvalues of a correlation matrix."""
    lam = np.abs(np.linalg.eigvalsh(M))
    return float(sum((l >= 1) + (l - np.floor(l)) for l in lam))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--perm', type=int, default=2000); ap.add_argument('--refine', type=int, default=20000)
    a = ap.parse_args(); D = load()
    roleD = {ro: [t for t in D if t['role'] == ro] for ro in ROLES}
    Jbar = float(np.mean([J_EV[t['el']] * EV for t in roleD['anion']]))
    out = {'meta': {'n_tests': NTEST, 'bonferroni': ALPHA, 'perm': a.perm, 'refine': a.refine, 'Jbar_anion_kcal': Jbar,
                    'level': LEV, 'schemes': SCHEMES}, 'tests': {}, 'cation': {}, 'no_carbanion': {}}
    rng = np.random.default_rng(20261210); rng2 = np.random.default_rng(20261211)
    print(f'J_bar anion {Jbar:.0f} kcal/mol; window 0.3-1.0 J_bar = {0.3 * Jbar:.0f}..{Jbar:.0f}; alpha {ALPHA:.4f}')
    for var in VARS:
        for sc in SCHEMES:
            r = run(roleD['anion'], var, sc, a.perm + 1, rng)
            r['p_refine'] = run(roleD['anion'], var, sc, a.refine + 1, rng2)['p']
            ratio = abs(r['slope']) / Jbar
            r['crit'] = {'a': r['loo_mad'] <= 0.85 * r['m0'], 'b': r['p'] < ALPHA, 'c': r['slope'] < 0 and 0.3 <= ratio <= 1.0,
                         'c_alt_100_400': r['slope'] < 0 and 100 <= abs(r['slope']) <= 400}
            r['slope_over_J'] = r['slope'] / Jbar; r['pass'] = all(r['crit'][k] for k in 'abc')
            out['tests'][f'{sc}|{var}'] = r
            out['cation'][f'{sc}|{var}'] = run(roleD['cation'], var, sc, a.perm + 1, rng)
            out['no_carbanion'][f'{sc}|{var}'] = run([t for t in roleD['anion'] if t['el'] != 'C'], var, sc, a.perm + 1, rng)
    T = out['tests']
    print('\n| scheme | var | LOO-MAD (n) | M0 | /M0 | p 2000 | p 20000 | b (kcal/mol/e) | b/J | R2w (n) | a b c | pass |')
    for k, r in T.items():
        sc, var = k.split('|')
        print(f"| {sc} | {var} | {r['loo_mad']:.1f} ({r['n_loo']}) | {r['m0']:.1f} | {r['loo_mad'] / r['m0']:.2f} | {r['p']:.4f} | {r['p_refine']:.5f} | "
              f"{r['slope']:+.0f} | {r['slope_over_J']:+.2f} | {r['r2_within']:.2f} ({r['n']}) | {''.join('x' if r['crit'][c] else '-' for c in 'abc')} | {r['pass']} |")
    verdict = {}
    for var in VARS:
        mkp = [sc for sc in ('mk', 'mk6', 'resp') if T[f'{sc}|{var}']['pass']]
        allp = [sc for sc in SCHEMES if T[f'{sc}|{var}']['pass']]
        if len(mkp) >= 2: v = 'confirmed'
        elif allp and (set(allp) <= {'chelpg', 'chelpg_own'} or set(allp) <= {'mk6', 'resp'}): v = 'CHELPG/ESP artefact'
        else: v = 'not confirmed'
        verdict[var] = {'verdict': v, 'passing': allp, 'mk_family_passing': mkp}
    out['verdict'] = verdict; print('\nverdict:', verdict)

    # effective number of tests
    A = roleD['anion']; els = sorted({t['el'] for t in A}); g = np.array([els.index(t['el']) for t in A])
    Xc = np.array([center(g, np.array([t['x'][sc] for t in A])) for sc in SCHEMES]); Cx = np.corrcoef(Xc)
    Yc = np.array([center(g, np.array([t['err'][v] for t in A])) for v in VARS]); Cy = np.corrcoef(Yc)
    out['meff'] = {'corr_dq': Cx.tolist(), 'meff_schemes': meff(Cx), 'corr_err_variants': float(Cy[0, 1]), 'meff_variants': meff(Cy)}
    out['meff']['meff_total'] = out['meff']['meff_schemes'] * out['meff']['meff_variants']
    print('\nwithin-element corr of dq (anions, n = 35):'); [print(f'  {s:10s} ' + ' '.join(f'{c:+.2f}' for c in row)) for s, row in zip(SCHEMES, Cx)]
    print(f"Meff schemes {out['meff']['meff_schemes']:.2f}, r(err b2, err b2_csr) within {Cy[0, 1]:.2f}, Meff variants {out['meff']['meff_variants']:.2f}, total {out['meff']['meff_total']:.2f}")

    print('\ncations (not in the verdict):')
    for k, r in out['cation'].items():
        print(f"  {k}: LOO {r['loo_mad']:.1f} ({r['n_loo']}) M0 {r['m0']:.1f} /M0 {r['loo_mad'] / r['m0']:.2f} p {r['p']:.4f} b {r['slope']:+.0f} R2w {r['r2_within']:.2f}")
    print('\nanions without carbanions:')
    for k, r in out['no_carbanion'].items():
        print(f"  {k}: LOO {r['loo_mad']:.1f} ({r['n_loo']}) M0 {r['m0']:.1f} /M0 {r['loo_mad'] / r['m0']:.2f} p {r['p']:.4f} b {r['slope']:+.0f} R2w {r['r2_within']:.2f} (n {r['n']})")

    # (ii) mk group sum
    out['mk_group'] = {}
    for var in VARS:
        r = run(A, var, 'mk_group', a.perm + 1, rng); out['mk_group'][var] = r
        print(f"\n(ii) mk group dq {var}: LOO {r['loo_mad']:.1f} ({r['n_loo']}) M0 {r['m0']:.1f} /M0 {r['loo_mad'] / r['m0']:.2f} p {r['p']:.4f} b {r['slope']:+.0f} R2w {r['r2_within']:.2f}")
    xs = np.array([t['x']['mk'] for t in A]); xg = np.array([t['x']['mk_group'] for t in A])
    out['mk_group']['r_site_group_within'] = float(np.corrcoef(center(g, xs), center(g, xg))[0, 1])
    print(f"    within-element r(site dq, group dq) mk = {out['mk_group']['r_site_group_within']:.2f}")

    # best counted form among the mk family, by LOO ratio
    bk = min((k for k in T if k.split('|')[0] in ('mk', 'mk6', 'resp')), key=lambda k: T[k]['loo_mad'] / T[k]['m0'])
    sc, var = bk.split('|'); out['loeo'] = {'test': bk}
    for e in els:
        tr = [t for t in A if t['el'] != e]; te = [t for t in A if t['el'] == e]
        X = np.array([[1, t['x'][sc]] for t in tr]); y = np.array([t['err'][var] for t in tr]); c, *_ = np.linalg.lstsq(X, y, rcond=None)
        out['loeo'][e] = {'n': len(te), 'mad_slope': float(np.mean([abs(t['err'][var] - c[0] - c[1] * t['x'][sc]) for t in te])),
                          'mad_const': float(np.mean([abs(t['err'][var] - y.mean()) for t in te]))}
    ms = np.mean([out['loeo'][e]['mad_slope'] for e in els]); mc = np.mean([out['loeo'][e]['mad_const'] for e in els])
    out['loeo']['mean'] = {'slope': float(ms), 'const': float(mc)}
    print(f'\n(i) LOEO {bk}: ' + ', '.join(f"{e} {out['loeo'][e]['mad_slope']:.0f}/{out['loeo'][e]['mad_const']:.0f} ({out['loeo'][e]['n']})" for e in els) + f' | mean {ms:.1f}/{mc:.1f}')

    # (iv) largest anion errors (|M0 LOO residual|, b2 + CSR)
    y = np.array([t['err']['b2_csr'] for t in A]); m0r = m0_loo(g, y); order = [i for i in np.argsort(-np.abs(np.nan_to_num(m0r)))][:7]
    out['largest'] = []
    print('\n(iv) 7 largest |M0 LOO residual| anions (b2 + CSR): label el resid q2 dq_mk dq_chelpg dq_becke')
    for i in order:
        t = A[i]; rec = {'label': t['label'], 'el': t['el'], 'resid_m0': float(m0r[i]), 'q2': t['q2'], 'dq_mk': t['x']['mk'], 'dq_chelpg': t['x']['chelpg'], 'dq_becke': t['x']['becke']}
        out['largest'].append(rec); print(f"  {t['label']} {t['el']} {m0r[i]:+.1f} {t['q2']:+.2f} {t['x']['mk']:+.2f} {t['x']['chelpg']:+.2f} {t['x']['becke']:+.2f}")
    dqabs = np.abs(xs); out['dq_mk_abs_median_all'] = float(np.median(dqabs))
    print(f'    median |dq_mk| over all 35 anions: {np.median(dqabs):.2f}')
    json.dump(out, open(f'{HERE}/f19_esp_charge_error.json', 'w'), indent=1)


main()
