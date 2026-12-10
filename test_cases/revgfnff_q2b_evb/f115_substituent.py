#!/usr/bin/env python3
# Claude Generated (Dec 12, 2026, RWP-Q F1.15 step 1). Offline test: does an empirical substituent term (element constant + slope on
# n_heavy = number of non-H neighbours of the site atom; allowed under the design rule of Dec 9, 2026: per atom and per element pair)
# together with the induced-dipole term dE_pol of F1.14 explain the PA error of the anions?
# Status: AI-generated (🤖), machine-run (⚙️), not reviewed. No curcuma run, no ORCA: inputs are
#   f14_species_table.json (PA error b2 / b2 + CSR, curcuma - DLPNO, kcal/mol; anion PA = E(HA) - E(A-)),
#   f110_esp_followup.json ('species': n_heavy of the site atom, from the f15 bonds and the r2SCAN-3c geometry),
#   f114_polarization.json ('species': dE_pol(q2) = E_pol(neutral) - E_pol(ion), Thole/D4 free-atom alpha, factor 1, no fit).
# Models (fixed in the task before the run; every model carries one constant per element):
#   S0 c_Z (= M0); S1 c_Z + s n_heavy; S2 c_Z + s_Z n_heavy (elements with >= 3 anions and >= 2 distinct n_heavy, else global s);
#   S3 = S1 on err + dE_pol; S4 = S2 on err + dE_pol; S5 c_Z + s n_heavy + beta dE_pol, b_pol = -beta (post hoc, fitted factor).
# Criterion 'carries' (counted tests S1-S4, Bonferroni 0.05/4): LOO-MAD <= 0.85 M0 AND sd ratio <= 1.4 AND p < 0.0125 AND slope sign
#   plausible. Sign: f14 convention (anion PA = E(HA) - E(A-)); err = c + s n_heavy with s > 0 means more heavy neighbours -> model anion
#   too stable -> model f14 PA too high -> correction -s n_heavy goes down (= 'negative correction slope' of the task).
# Decisions fixed by the agent before the first run (printed again under DECISIONS):
#   D1 permutation: S1/S2 permute n_heavy within element; S3/S4 permute dE_pol within element (n_heavy fixed); statistic = LOO-MAD of the model;
#      p = (1 + #{MAD_perm <= MAD_obs}) / (P + 1).
#   D2 S2 in a LOO fold: if the remaining species of the left-out element have < 2 distinct n_heavy, that species is predicted with the S1
#      (global-slope) fit of the same fold (this happens for OH- and SH-, the only n_heavy = 0 species of O and S).
#   D3 sd ratio = sqrt(pooled within-element var(PA_corr) / pooled var(PA_DLPNO)) over C, N, O, P, S (n = 31), PA_corr = PA_model minus the
#      in-sample fitted non-constant part (comparable to the 1.80 of F1.10 A0, which is the S0 value); the LOO form (PA_DLPNO + LOO residual) is printed too.
#   D4 cations: control only, elements with >= 3 cation species (C, N, O, P, S; n = 23), same models, not counted.
# usage: systemd-run --user --scope -p MemoryMax=8G python3 f115_substituent.py [--perm 20000] [--boot 2000] > f115_substituent.out
import os, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KJ = 4.184; ALPHA = 0.05 / 4; VARS = ('b2', 'b2_csr'); MAIN = ('C', 'N', 'O', 'P', 'S')
SERIES = {'N': ['NH2-', 'CH3NH-', '(CH3)2N-'], 'O': ['OH-', 'CH3O-', 'CH3COO-']}
DECISIONS = ['D1 permutation of n_heavy (S1, S2) or dE_pol (S3, S4) within element; statistic LOO-MAD',
             'D2 S2/S4 LOO fold: element slope not determinable when the remaining species of the element have < 2 distinct n_heavy -> S1/S3 fit of that fold',
             'D3 counted sd ratio uses the in-sample fitted correction (S0 reproduces 1.80); LOO form printed alongside',
             'D4 cations: C, N, O, P, S only (>= 3 species each), not counted']


def load():
    f14 = {s['label']: s for s in json.load(open(f'{HERE}/f14_species_table.json'))['species']}
    f110 = {s['label']: s for s in json.load(open(f'{HERE}/f110_esp_followup.json'))['species']}
    f114 = {s['label']: s for s in json.load(open(f'{HERE}/f114_polarization.json'))['species']}
    D = []
    for lab, s in f14.items():
        assert abs(f110[lab]['err']['b2'] - s['err_b2']) < 1e-9 and abs(f114[lab]['err']['b2'] - s['err_b2']) < 1e-9
        D.append({'label': lab, 'el': s['element'], 'role': s['role'], 'n_heavy': int(f110[lab]['n_heavy']), 'dE': f114[lab]['dE']['q2'],
                  'err': {v: s[f'err_{v}'] for v in VARS}, 'pa': {'b2': s['pa_b2'], 'b2_csr': s['pa_b2_csr'], 'dlpno': s['pa_dlpno']}})
    return D


def perm_within(g, x, P, rng):
    X = np.empty((P, len(x))); X[0] = x
    idx = [np.where(g == G)[0] for G in np.unique(g)]
    for p in range(1, P):
        for k in idx: X[p, k] = x[rng.permutation(k)]
    return X


def loo_global(g, Y, X):
    """c_Z + global slopes; Y (P, n), X (P, n, k). LOO within element; returns residuals (P, n), NaN for singletons."""
    P, n, k = X.shape; res = np.full((P, n), np.nan)
    for i in range(n):
        tr = np.arange(n) != i; gt = g[tr]
        if not np.any(gt == g[i]): continue
        Xt, Yt = X[:, tr, :], Y[:, tr]; Xc, Yc = Xt.copy(), Yt.copy()
        for G in np.unique(gt):
            m = gt == G; Xc[:, m, :] -= Xt[:, m, :].mean(1, keepdims=True); Yc[:, m] -= Yt[:, m].mean(1, keepdims=True)
        b = np.einsum('pkl,pl->pk', np.linalg.pinv(np.einsum('pnk,pnl->pkl', Xc, Xc)), np.einsum('pnk,pn->pk', Xc, Yc))
        m = gt == g[i]
        res[:, i] = Y[:, i] - (Yt[:, m].mean(1) + np.einsum('pk,pk->p', b, X[:, i, :] - Xt[:, m, :].mean(1)))
    return res


def loo_per_element(g, Y, x, fallback):
    """c_Z + s_Z x (each element independent); fold with < 2 distinct x in the element -> residual of the fallback (S1/S3 fold fit)."""
    P, n = Y.shape; res = fallback.copy(); nfb = []
    for i in range(n):
        k = np.where((g == g[i]) & (np.arange(n) != i))[0]
        if len(k) == 0: continue
        xk = x[:, k]
        ok = np.ptp(xk, 1) > 1e-12
        if not ok[0]: nfb.append(i)
        xm, ym = xk.mean(1), Y[:, k].mean(1)
        sxx = ((xk - xm[:, None]) ** 2).sum(1); sxy = ((xk - xm[:, None]) * (Y[:, k] - ym[:, None])).sum(1)
        s = np.where(ok, sxy / np.where(ok, sxx, 1.0), 0.0)
        res[:, i] = np.where(ok, Y[:, i] - (ym + s * (x[:, i] - xm)), fallback[:, i])
    return res, nfb


def center(g, v):
    c = np.asarray(v, float).copy()
    for G in np.unique(g): m = g == G; c[m] -= c[m].mean()
    return c


def fit_insample(g, y, cols, per_el=None):
    """Within-element least squares; cols: dict name -> x (global); per_el: x with one slope per element in per_el set."""
    names = list(cols); X = [center(g, cols[k]) for k in names]
    if per_el is not None:
        x, els = per_el
        for G in els:
            m = (g == G).astype(float); X.append(center(g, x * m)); names.append(f's_{G}')
    X = np.stack(X, 1); b = np.linalg.lstsq(X, center(g, y), rcond=None)[0]
    return dict(zip(names, map(float, b))), X @ b


def sd_ratio(g, pa_corr, pa_ref, els):
    ss = lambda v: sum(((v[g == e] - v[g == e].mean()) ** 2).sum() for e in els)
    return float(np.sqrt(ss(pa_corr) / ss(pa_ref)))


def run_role(T, var, P, rng, counted):
    els = sorted({t['el'] for t in T}); g = np.array([els.index(t['el']) for t in T]); main = [els.index(e) for e in MAIN if e in els]
    y = np.array([t['err'][var] for t in T]); nh = np.array([t['n_heavy'] for t in T], float); dE = np.array([t['dE'] for t in T])
    pam = np.array([t['pa'][var] for t in T]); pad = np.array([t['pa']['dlpno'] for t in T])
    elig = [G for G in np.unique(g) if np.sum(g == G) >= 3 and len(np.unique(nh[g == G])) >= 2]
    not_det = [els[G] for G in np.unique(g) if G not in elig]
    one = lambda v: np.broadcast_to(v, (P, len(v))).copy()
    r0 = loo_global(g, y[None], np.zeros((1, len(y), 0)))[0]
    m0 = float(np.nanmean(np.abs(r0))); n_loo = int(np.sum(~np.isnan(r0)))
    NH = perm_within(g, nh, P, rng); DE = perm_within(g, dE, P, rng)
    rows = {}
    # S1 / S2 (perm n_heavy)
    r1 = loo_global(g, one(y), NH[:, :, None]); r2, fb2 = loo_per_element(g, one(y), NH, r1)
    # S3 / S4 (perm dE, n_heavy fixed)
    Y3 = y[None] + DE; NHf = one(nh)
    r3 = loo_global(g, Y3, NHf[:, :, None]); r4, fb4 = loo_per_element(g, Y3, NHf, r3)
    # S5 post hoc (no permutation counted; perm of dE reported)
    r5 = loo_global(g, one(y), np.stack([NHf, DE], 2))
    fits = {'S1': fit_insample(g, y, {'s': nh}), 'S2': fit_insample(g, y, {}, (nh, elig)),
            'S3': fit_insample(g, y + dE, {'s': nh}), 'S4': fit_insample(g, y + dE, {}, (nh, elig)),
            'S5': fit_insample(g, y, {'s': nh, 'beta': dE})}
    # S2/S4 fallback: elements not eligible get the global slope -> with C, N, O, P, S all eligible this is only the halides (singletons)
    for name, R in (('S1', r1), ('S2', r2), ('S3', r3), ('S4', r4), ('S5', r5)):
        mad = np.nanmean(np.abs(R), 1); p = float((1 + np.sum(mad[1:] <= mad[0])) / P)
        cf, pred = fits[name]
        base = pam + (dE if name in ('S3', 'S4') else 0.0)
        pa_corr = base - pred if name != 'S5' else pam - pred
        sd_in = sd_ratio(g, pa_corr, pad, main); sd_loo = sd_ratio(g, pad + R[0], pad, main)
        if name == 'S5': cf['b_pol'] = -cf['beta']
        s_vals = [v for k, v in cf.items() if k == 's' or k.startswith('s_')]
        sign_ok = all(v > 0 for v in s_vals)
        passed = (mad[0] <= 0.85 * m0) and (sd_in <= 1.4) and (p < ALPHA) and sign_ok
        rows[name] = {'loo': float(mad[0]), 'ratio': float(mad[0] / m0), 'p': p, 'sd_in': sd_in, 'sd_loo': sd_loo, 'coef': cf,
                      'coef_named': {(els[int(k[2:])] if k.startswith('s_') else k): v for k, v in cf.items()},
                      'sign_ok': sign_ok, 'pass': bool(passed) if (counted and name != 'S5') else None, 'res_loo': R[0].tolist()}
    rows['S0'] = {'loo': m0, 'ratio': 1.0, 'sd_in': sd_ratio(g, pam, pad, main), 'sd_loo': sd_ratio(g, pad + r0, pad, main), 'res_loo': r0.tolist()}
    return {'n': len(T), 'n_loo': n_loo, 'elements': els, 'eligible_S2': [els[G] for G in elig], 'S2_not_determinable': not_det,
            'S2_fold_fallback': sorted({T[i]['label'] for i in fb2}), 'S4_fold_fallback': sorted({T[i]['label'] for i in fb4}),
            'labels': [t['label'] for t in T], 'models': rows}


def series(T, var, model, cf, elig_names):
    lab = {t['label']: t for t in T}; out = {}
    def corr(t):
        s = cf.get(t['el'], cf.get('s', 0.0)) if model in ('S2', 'S4') else cf.get('s', 0.0)
        v = t['pa'][var] - s * t['n_heavy']
        if model in ('S3', 'S4'): v += t['dE']
        if model == 'S5': v += cf['b_pol'] * t['dE']
        return v
    for k, S in SERIES.items():
        b = lab[S[0]]; out[k] = []
        for x in S[1:]:
            t = lab[x]
            out[k].append({'from': S[0], 'to': x, 'model': (t['pa'][var] - b['pa'][var]) * KJ, 'corr': (corr(t) - corr(b)) * KJ,
                           'dlpno': (t['pa']['dlpno'] - b['pa']['dlpno']) * KJ})
    return out


def boot_holdout(res_m0, res_best, res_null, n=14, B=20000, seed=20261212):
    """Hold-out precision: draw n species (with replacement) from the LOO residuals; MAD half-width and MAD ratio quantiles."""
    rng = np.random.default_rng(seed); ok = ~np.isnan(res_m0) & ~np.isnan(res_best)
    a, b = np.abs(res_m0[ok]), np.abs(res_best[ok]); c = np.abs(res_null[:, ok])
    idx = rng.integers(0, len(a), (B, n)); ma, mb = a[idx].mean(1), b[idx].mean(1)
    pn = rng.integers(0, c.shape[0], B); mc = c[pn[:, None], idx].mean(1)
    q = lambda v: [float(x) for x in np.percentile(v, [2.5, 50, 97.5])]
    return {'power_ratio_le_0p85': float(np.mean(mb / ma <= 0.85)), 'null_ratio_le_0p85': float(np.mean(mc / ma <= 0.85)), 'n': n, 'B': B, 'MAD_M0': q(ma), 'MAD_best': q(mb), 'ratio_best': q(mb / ma), 'ratio_null': q(mc / ma),
            'halfwidth_M0': float((np.percentile(ma, 97.5) - np.percentile(ma, 2.5)) / 2),
            'halfwidth_best': float((np.percentile(mb, 97.5) - np.percentile(mb, 2.5)) / 2)}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--perm', type=int, default=20000); ap.add_argument('--boot', type=int, default=20000)
    a = ap.parse_args(); P = a.perm + 1
    D = load(); out = {'meta': {'perm': a.perm, 'boot': a.boot, 'alpha': ALPHA, 'units': 'kcal/mol unless *_kJ; series in kJ/mol'},
                       'decisions': DECISIONS, 'runs': {}}
    print('F1.15 step 1: substituent term (n_heavy) and induced dipoles (dE_pol, F1.14, factor 1). err = curcuma - DLPNO, f14 convention.')
    print('DECISIONS:'); [print('  ' + d) for d in DECISIONS]
    for ro, var, counted in (('anion', 'b2', True), ('anion', 'b2_csr', False), ('cation', 'b2', False), ('cation', 'b2_csr', False)):
        T = [t for t in D if t['role'] == ro and (ro == 'anion' or t['el'] in MAIN)]
        rng = np.random.default_rng(20261212)
        R = run_role(T, var, P, rng, counted); out['runs'][f'{ro}|{var}'] = R
        m0 = R['models']['S0']['loo']
        print(f"\n{ro} {var}: n = {R['n']} ({R['n_loo']} LOO); {'COUNTED' if counted else 'not counted'}; S2 eligible {R['eligible_S2']}, "
              f"not determinable {R['S2_not_determinable']}; S2 fold fallback {R['S2_fold_fallback']}")
        print('| model | n (LOO) | LOO-MAD kcal | kJ | /M0 | sd ratio in-sample (LOO form) | p | slopes (kcal/mol per n_heavy) | b_pol | pass |')
        for k in ('S0', 'S1', 'S2', 'S3', 'S4', 'S5'):
            r = R['models'][k]; cf = r.get('coef_named', {})
            sl = ', '.join(f'{kk} {v:+.1f}' for kk, v in cf.items() if kk not in ('beta', 'b_pol'))
            print(f"| {k} | {R['n']} ({R['n_loo']}) | {r['loo']:.1f} | {r['loo'] * KJ:.0f} | {r['ratio']:.3f} | {r['sd_in']:.2f} ({r['sd_loo']:.2f}) | "
                  f"{r.get('p', float('nan')):.4f} | {sl} | {cf.get('b_pol', float('nan')):+.2f} | "
                  f"{({True: 'yes', False: 'no', None: '-'})[r.get('pass')] if k != 'S5' else 'post hoc'} |")
    # best of S1-S4 (b2 anions), series, freeze values
    R = out['runs']['anion|b2']; best = min(('S1', 'S2', 'S3', 'S4'), key=lambda k: R['models'][k]['loo'])
    out['best_of_4'] = best
    print(f"\nbest of 4 counted models (b2 anions, by LOO-MAD; 'best of k = 4'): {best}")
    T = [t for t in D if t['role'] == 'anion']
    for mdl in sorted({'S1', best, 'S5'}):
        cf = R['models'][mdl]['coef_named']; s_ = series(T, 'b2', mdl, cf, R['eligible_S2']); out.setdefault('series', {})[mdl] = s_
        print(f'series {mdl} (kJ/mol, n = 1 pair each; model b2 | corrected | DLPNO):')
        for k in s_:
            for r in s_[k]: print(f"  {r['from']} -> {r['to']}: {r['model']:+.0f} | {r['corr']:+.0f} | {r['dlpno']:+.0f}")
    # frozen values from all 35 anions (b2): element constants c_Z = mean_Z(y - slope part)
    frozen = {}
    labs = R['labels']; byl = {t['label']: t for t in D}
    for mdl in ('S0', 'S1', 'S2', 'S3', 'S4', 'S5'):
        cf = R['models'][mdl].get('coef_named', {}); c = {}
        for e in sorted({byl[l]['el'] for l in labs}):
            Te = [byl[l] for l in labs if byl[l]['el'] == e]
            def slope_part(t):
                s = cf.get(e, cf.get('s', 0.0)) if mdl in ('S2', 'S4') else cf.get('s', 0.0)
                v = s * t['n_heavy']
                if mdl == 'S5': v += cf['beta'] * t['dE']
                return v
            c[e] = float(np.mean([t['err']['b2'] + (t['dE'] if mdl in ('S3', 'S4') else 0.0) - slope_part(t) for t in Te]))
        frozen[mdl] = {'c_Z_kcal': c, 'coef': cf,
                       'definition': {'S0': 'err = c_Z', 'S1': 'err = c_Z + s n', 'S2': 'err = c_Z + s_Z n', 'S3': 'err + dE_pol = c_Z + s n',
                                      'S4': 'err + dE_pol = c_Z + s_Z n', 'S5': 'err = c_Z + s n + beta dE_pol (b_pol = -beta)'}[mdl]}
    out['frozen_b2_anions'] = frozen
    # hold-out precision (n = 14), M0 vs S1 and vs best; null = S1 residuals with n_heavy permuted (first 2000 permutations)
    rngn = np.random.default_rng(5); rng2 = np.random.default_rng(20261212)
    TT = [t for t in D if t['role'] == 'anion']; els = sorted({t['el'] for t in TT}); g = np.array([els.index(t['el']) for t in TT])
    y = np.array([t['err']['b2'] for t in TT]); nh = np.array([t['n_heavy'] for t in TT], float)
    NHn = perm_within(g, nh, 2001, rngn)[1:]; rnull = loo_global(g, np.broadcast_to(y, NHn.shape).copy(), NHn[:, :, None])
    out['holdout_precision'] = {}
    for mdl in sorted({'S1', best}):
        bh = boot_holdout(np.array(R['models']['S0']['res_loo']), np.array(R['models'][mdl]['res_loo']), rnull)
        out['holdout_precision'][mdl] = bh
        print(f"hold-out precision n = 14 ({mdl}, bootstrap {bh['B']} draws of LOO residuals): MAD M0 {bh['MAD_M0'][1]:.1f} [{bh['MAD_M0'][0]:.1f}, {bh['MAD_M0'][2]:.1f}] "
              f"(+-{bh['halfwidth_M0']:.1f}); MAD {mdl} {bh['MAD_best'][1]:.1f} [{bh['MAD_best'][0]:.1f}, {bh['MAD_best'][2]:.1f}] (+-{bh['halfwidth_best']:.1f}); "
              f"ratio {mdl}/M0 {bh['ratio_best'][1]:.2f} [{bh['ratio_best'][0]:.2f}, {bh['ratio_best'][2]:.2f}]; null ratio (n_heavy permuted) "
              f"{bh['ratio_null'][1]:.2f} [{bh['ratio_null'][0]:.2f}, {bh['ratio_null'][2]:.2f}]; P(ratio <= 0.85) model {bh['power_ratio_le_0p85']:.2f}, null {bh['null_ratio_le_0p85']:.3f}")
    for r in out['runs'].values():
        for m in r['models'].values(): m['res_loo'] = [None if np.isnan(v) else v for v in m['res_loo']]
    json.dump(out, open(f'{HERE}/f115_substituent.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
