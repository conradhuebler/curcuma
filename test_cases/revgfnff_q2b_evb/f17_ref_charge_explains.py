#!/usr/bin/env python3
# Claude Generated (Dec 10, 2026, RWP-Q F1.7). Do reference partial charges explain the proton-affinity (PA) error
# (curcuma - DLPNO, kcal/mol) of the 64 species of f14_species_table.json? Diagnostic only: no model is built, no parameter
# goes into the code (operator design rule: parameters per atom and per element pair only).
# Offline: f14_species_table.json (errors b2, b2 + CSR), f16_ref_charges.json (reference charges), f15_ez_function.json
# (CN, hybridisation, first-shell pair of the site), f15_descriptors.json (curcuma q2 of all atoms). No curcuma, no ORCA run.
#
# Hypotheses and criterion fixed by the task before the evaluation (nothing added afterwards):
#   H1  err = c(element, role) + b_role * q_ref(site)              one global slope per role, element constants per role
#   H2  err = c(element, role) + b_role * (q_ref(site) - q2(site))  charge error of the model at the site
#   H3  err = c(element, role) + b_role * Q_ref(group)              group = site + atoms with |q2| > 0.2 (curcuma Phase 2)
#   H4  control: H1 with the curcuma Phase-1 charge q1 and with the Phase-2 charge q2 of the site (not in the 72)
#   extra control (not in the 72): H3 with the group charge error Q_ref(group) - Q2(group)
#   reference sets: 6 schemes (hirshfeld chelpg mbis loewdin mulliken iao) x 2 levels (PBE0, wB97X-V /def2-TZVPD) = 12;
#   r2SCAN-3c Hirshfeld (n = 60, halide atoms missing) reported as an addition, not in the 72.
#   72 tests = 12 sets x 3 forms x 2 error variants; one test covers both roles (anion and cation fitted separately).
# Evaluation: leave-one-species-out (LOO) within a role; a species whose element has no other species in its role is not
#   predictable (the four halide anions). Statistic = pooled LOO-MAD over both roles (n = 60). M0 = element constant only.
#   Permutation test: x permuted within (role, element), 2000 permutations, p = (1 + #{MAD_perm <= MAD_obs}) / 2001.
#   R^2 within elements = 1 - SS_res / SS_within (in-sample, after removing element means), per role.
# Criterion 'explained': pooled LOO-MAD <= 0.70 * M0 AND p < 0.05/72 AND sign(b_anion) == sign(b_cation) AND
#   0.1 <= |b| / J_bar <= 10 in both roles (J_bar = species-weighted mean atomic J = IE - EA of the role's elements, Q0 atomic table,
#   kcal/mol; slope read as kcal/mol per e). 'Partly explained': LOO-MAD <= 0.85 * M0 AND p < 0.05/72.
#   Note: the smallest attainable p with 2000 permutations is 1/2001 = 5.0e-4 < 0.05/72 = 6.9e-4.
# Additional: (i) sign of the within-element correlation per scheme and role; (ii) leave-one-element-out for the best test
#   (role constant + global slope, against the role constant alone); (iii) descriptors the model has (element + CN slope,
#   element x hybridisation constant, element + first-shell pair constant) with and without + b q_ref (partial gain).
# Status: AI-generated, machine-run, not reviewed.
# usage: python3 f17_ref_charge_explains.py [--perm 2000]
import os, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EV = 23.060548  # kcal/mol per eV
J_EV = {'C': 9.97, 'N': 14.73, 'O': 12.11, 'F': 13.97, 'P': 9.81, 'S': 8.21, 'Cl': 9.28, 'Br': 8.31, 'I': 7.28}  # Q0 atomic table
SCHEMES = ('hirshfeld', 'chelpg', 'mbis', 'loewdin', 'mulliken', 'iao')
LEVELS = {'PBE0': 'PBE0/def2-TZVPD', 'wB97X-V': 'wB97X-V/def2-TZVPD'}
VARS = ('b2', 'b2_csr'); ROLES = ('anion', 'cation'); NTEST = 72


def load():
    f14 = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    f16 = {s['label']: s for s in json.load(open(f'{HERE}/f16_ref_charges.json'))['species']}
    f15 = {s['label']: s for s in json.load(open(f'{HERE}/f15_ez_function.json'))['species']}
    desc = json.load(open(f'{HERE}/f15_descriptors.json'))
    D = []
    for s in f14:
        lab = s['label']; r = f16[lab]; i = s['site_index']; gi = r['group_indices']
        assert r['site_index'] == i and r['element'] == s['element'] and i in gi
        q2all = desc[lab]['q2']; assert abs(q2all[i] - s['q2_site']) < 2e-3
        t = {'label': lab, 'el': s['element'], 'role': s['role'], 'err': {v: s[f'err_{v}'] for v in VARS},
             'q1': s['q1_site'], 'q2': s['q2_site'], 'Q2g': float(sum(q2all[k] for k in gi)),
             'cn': f15[lab]['cn'], 'hyb': f15[lab]['hyb'], 'pair': f15[lab]['pair'], 'x': {}}
        for lk, lv in list(LEVELS.items()) + [('r2SCAN-3c', 'r2SCAN-3c (Opt+Freq job)')]:
            sch = r['levels'].get(lv, {}).get('schemes', {})
            for sc in SCHEMES:
                if (not sch.get(sc) or sch[sc].get('site') is None) and lk == 'r2SCAN-3c' and sc == 'hirshfeld' and s['n_atoms'] == 1:
                    # halide atom without r2SCAN-3c Hirshfeld output: ion charge; a singleton element in its role, so it
                    # neither enters the within-element slope nor is it predicted (no effect on any number)
                    sch = dict(sch); sch[sc] = {'q': [float(s['charge'])], 'site': float(s['charge']), 'group_sum': float(s['charge'])}
                if not sch.get(sc) or sch[sc].get('site') is None: continue
                q = sch[sc]['q']; gs = float(sum(q[k] for k in gi))
                assert abs(gs - sch[sc]['group_sum']) < 1e-6 and abs(q[i] - sch[sc]['site']) < 1e-9
                key = f'{sc}@{lk}'
                t['x'][f'H1|{key}'] = q[i]; t['x'][f'H2|{key}'] = q[i] - s['q2_site']
                t['x'][f'H3|{key}'] = gs; t['x'][f'H3dq|{key}'] = gs - t['Q2g']
        t['x']['H4|q1'] = s['q1_site']; t['x']['H4|q2'] = s['q2_site']
        D.append(t)
    return D


def loo_fe(groups, y, X):
    """Element fixed effects + one slope; LOO residuals. groups: int array (n,), y: (n,), X: (P, n) for P x-assignments.
    Returns residuals (P, n) with NaN where not predictable (singleton element). Vectorised closed form."""
    P, n = X.shape; res = np.full((P, n), np.nan)
    ug = np.unique(groups); idx = [np.where(groups == g)[0] for g in ug]
    Sx = np.stack([X[:, k].sum(1) for k in idx], 1); Sy = np.array([y[k].sum() for k in idx])
    Sxx = np.stack([(X[:, k] ** 2).sum(1) for k in idx], 1); Sxy = np.stack([(X[:, k] * y[k]).sum(1) for k in idx], 1)
    N = np.array([len(k) for k in idx], float)
    Cxx = Sxx - Sx ** 2 / N; Cxy = Sxy - Sx * Sy / N
    Txx = Cxx.sum(1); Txy = Cxy.sum(1)
    for gpos, k in enumerate(idx):
        if len(k) < 2: continue
        for i in k:
            n1 = N[gpos] - 1; sx = Sx[:, gpos] - X[:, i]; sy = Sy[gpos] - y[i]
            sxx = Sxx[:, gpos] - X[:, i] ** 2; sxy = Sxy[:, gpos] - X[:, i] * y[i]
            cxx = sxx - sx ** 2 / n1; cxy = sxy - sx * sy / n1
            txx = Txx - Cxx[:, gpos] + cxx; txy = Txy - Cxy[:, gpos] + cxy
            b = np.where(txx > 1e-14, txy / np.where(txx > 1e-14, txx, 1.0), 0.0)
            res[:, i] = y[i] - (sy / n1 + b * (X[:, i] - sx / n1))
    return res


def insample_fe(groups, y, x):
    """In-sample fit: slope, within-element R^2."""
    xc = x.copy(); yc = y.copy()
    for g in np.unique(groups):
        m = groups == g; xc[m] -= x[m].mean(); yc[m] -= y[m].mean()
    b = (xc @ yc) / (xc @ xc) if xc @ xc > 1e-14 else 0.0
    ssw = yc @ yc; ssr = ((yc - b * xc) ** 2).sum()
    r = (xc @ yc) / np.sqrt((xc @ xc) * ssw) if xc @ xc > 1e-14 else 0.0
    return float(b), float(1 - ssr / ssw), float(r)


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


def lstsq_loo(R, var, cols):
    """Generic LOO with predictability check (as f15). cols: list of functions t -> float built on the full role set."""
    def F(S): return np.array([[c(t) for c in cols] for t in S])
    y = np.array([t['err'][var] for t in R]); X = F(R); res = {}
    for k, t in enumerate(R):
        m = np.arange(len(R)) != k; Xk = X[m]; ck, *_ = np.linalg.lstsq(Xk, y[m], rcond=None)
        P = np.linalg.pinv(Xk) @ Xk; ft = X[k]
        if np.linalg.norm(ft - ft @ P) > 1e-8 * max(1.0, np.linalg.norm(ft)) or not any(u['el'] == t['el'] for u in np.array(R)[m]): continue
        res[t['label']] = y[k] - ft @ ck
    return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--perm', type=int, default=2000)
    ap.add_argument('--refine', type=int, default=20000); a = ap.parse_args()
    D = load(); rng = np.random.default_rng(20261210); P = a.perm + 1
    roleD = {ro: [t for t in D if t['role'] == ro] for ro in ROLES}
    els = {ro: sorted({t['el'] for t in roleD[ro]}) for ro in ROLES}
    grp = {ro: np.array([els[ro].index(t['el']) for t in roleD[ro]]) for ro in ROLES}
    Jbar = {ro: float(np.mean([J_EV[t['el']] * EV for t in roleD[ro]])) for ro in ROLES}
    out = {'meta': {'n_tests': NTEST, 'bonferroni': 0.05 / NTEST, 'perm': a.perm, 'Jbar_kcal': Jbar,
                    'expected_false_pos_p005': 0.05 * NTEST}, 'm0': {}, 'tests': {}, 'controls': {}}
    m0 = {}
    for var in VARS:
        allr = []
        for ro in ROLES:
            y = np.array([t['err'][var] for t in roleD[ro]]); r = m0_loo(grp[ro], y); allr.append(r)
            out['m0'][f'{var}_{ro}'] = {'loo_mad': float(np.nanmean(np.abs(r))), 'n': int(np.sum(~np.isnan(r)))}
        rr = np.concatenate(allr); m0[var] = float(np.nanmean(np.abs(rr)))
        out['m0'][var] = {'loo_mad': m0[var], 'n': int(np.sum(~np.isnan(rr)))}
    print('M0 LOO-MAD:', {k: round(v['loo_mad'], 1) for k, v in out['m0'].items()})

    keys = sorted({k for t in D for k in t['x']})
    for xk in keys:
        form, ref = xk.split('|')
        counted = form in ('H1', 'H2', 'H3') and not ref.endswith('r2SCAN-3c')
        for var in VARS:
            loo_all = []; perm_all = []; per = {}; ok = True
            for ro in ROLES:
                R = roleD[ro]
                if any(xk not in t['x'] for t in R): ok = False; break
                y = np.array([t['err'][var] for t in R]); x = np.array([t['x'][xk] for t in R])
                X = perm_X(grp[ro], x, P, rng); res = loo_fe(grp[ro], y, X)
                b, r2, r = insample_fe(grp[ro], y, x)
                per[ro] = {'loo_mad': float(np.nanmean(np.abs(res[0]))), 'n': int(np.sum(~np.isnan(res[0]))), 'slope': b,
                           'r2_within': r2, 'r_within': r, 'n_within': len(R), 'slope_over_J': b / Jbar[ro]}
                loo_all.append(res[0]); perm_all.append(res)
            if not ok: continue
            obs = float(np.nanmean(np.abs(np.concatenate(loo_all))))
            pm = np.nanmean(np.abs(np.concatenate(perm_all, 1)), 1)
            p = float((1 + np.sum(pm[1:] <= obs)) / P)
            sb = [per[ro]['slope'] for ro in ROLES]; ratio = [abs(per[ro]['slope_over_J']) for ro in ROLES]
            same = bool(np.sign(sb[0]) == np.sign(sb[1])); mag = all(0.1 <= q <= 10 for q in ratio)
            rel = obs / m0[var]
            verdict = ('explained' if rel <= 0.70 and p < 0.05 / NTEST and same and mag else
                       'partly' if rel <= 0.85 and p < 0.05 / NTEST else 'no')
            rec = {'form': form, 'ref': ref, 'var': var, 'loo_mad': obs, 'rel_m0': rel, 'p': p, 'perm_median': float(np.median(pm[1:])),
                   'n_loo': int(np.sum(~np.isnan(np.concatenate(loo_all)))), 'roles': per, 'same_sign': same, 'magnitude_ok': mag,
                   'verdict': verdict, 'counted': counted}
            (out['tests'] if counted else out['controls'])[f'{xk}|{var}'] = rec
    T = out['tests']; assert len(T) == NTEST, len(T)
    # declared post-hoc resolution check (not part of the verdict rule): with 2000 permutations p is 1/2001 or 2/2001 near the
    # Bonferroni limit 6.9e-4; tests with p < 0.01 get a second, independent permutation run with --refine permutations
    rng2 = np.random.default_rng(20261211)
    for key, v in T.items():
        if v['p'] >= 0.01: continue
        xk = f"{v['form']}|{v['ref']}"; var = v['var']; la = []; pa = []
        for ro in ROLES:
            R = roleD[ro]; y = np.array([t['err'][var] for t in R]); x = np.array([t['x'][xk] for t in R])
            X = perm_X(grp[ro], x, a.refine + 1, rng2); res = loo_fe(grp[ro], y, X); la.append(res[0]); pa.append(res)
        obs = float(np.nanmean(np.abs(np.concatenate(la)))); pm = np.nanmean(np.abs(np.concatenate(pa, 1)), 1)
        v['p_refine'] = float((1 + np.sum(pm[1:] <= obs)) / (a.refine + 1)); v['n_refine'] = a.refine
        print(f"refine {key}: p(2000) {v['p']:.4f} -> p({a.refine}) {v['p_refine']:.5f}")
    best = sorted(T.items(), key=lambda kv: kv[1]['loo_mad'] / m0[kv[1]['var']])
    print(f"\n{len(T)} counted tests; p < 0.05: {sum(v['p'] < 0.05 for v in T.values())} (chance expectation {0.05 * NTEST:.1f}); "
          f"p < 0.05/72: {sum(v['p'] < 0.05 / NTEST for v in T.values())}; verdicts {dict((k, sum(v['verdict'] == k for v in T.values())) for k in ('explained', 'partly', 'no'))}")
    print('| rank | form | ref | var | LOO-MAD (n) | /M0 | p (refine) | b anion (R2w, n) | b cation (R2w, n) | b/J an, cat | verdict |')
    for k, (key, v) in enumerate(best[:10]):
        an, ca = v['roles']['anion'], v['roles']['cation']
        print(f"| {k+1} | {v['form']} | {v['ref']} | {v['var']} | {v['loo_mad']:.1f} ({v['n_loo']}) | {v['rel_m0']:.2f} | {v['p']:.4f} ({v.get('p_refine', float('nan')):.5f}) | "
              f"{an['slope']:+.0f} ({an['r2_within']:.2f}, {an['n_within']}) | {ca['slope']:+.0f} ({ca['r2_within']:.2f}, {ca['n_within']}) | "
              f"{an['slope_over_J']:+.2f}, {ca['slope_over_J']:+.2f} | {v['verdict']} |")
    print('\nControls (not in the 72):')
    for key, v in sorted(out['controls'].items(), key=lambda kv: kv[1]['rel_m0']):
        an, ca = v['roles']['anion'], v['roles']['cation']
        print(f"  {key}: LOO-MAD {v['loo_mad']:.1f} ({v['n_loo']}) /M0 {v['rel_m0']:.2f} p {v['p']:.4f} b {an['slope']:+.0f}/{ca['slope']:+.0f} "
              f"R2w {an['r2_within']:.2f}/{ca['r2_within']:.2f}")
    # per-role summary over the 72
    for var in VARS:
        for ro in ROLES:
            v = [t['roles'][ro]['loo_mad'] / out['m0'][f'{var}_{ro}']['loo_mad'] for t in T.values() if t['var'] == var]
            print(f'{var} {ro}: LOO-MAD / M0 over 36 tests: min {min(v):.2f} median {np.median(v):.2f}')

    # (i) sign consistency across schemes: within-element correlation per form, role, variant
    out['sign'] = {}
    print('\n(i) within-element r (in-sample) of error vs x, per scheme (PBE0 | wB97X-V):')
    for form in ('H1', 'H2', 'H3'):
        for var in VARS:
            for ro in ROLES:
                rs = {f'{sc}@{lv}': T[f'{form}|{sc}@{lv}|{var}']['roles'][ro]['r_within'] for sc in SCHEMES for lv in LEVELS}
                npos = sum(r > 0 for r in rs.values()); out['sign'][f'{form}_{var}_{ro}'] = rs
                print(f"  {form} {var} {ro}: " + ' '.join(f"{sc[:4]} {rs[sc + '@PBE0']:+.2f}|{rs[sc + '@wB97X-V']:+.2f}" for sc in SCHEMES)
                      + f'  positive {npos}/12')

    # (ii) leave-one-element-out for the best counted test: role constant + global slope vs role constant alone
    bk, bv = best[0]; xk = f"{bv['form']}|{bv['ref']}"; var = bv['var']; out['loeo'] = {'test': bk}
    print(f'\n(ii) LOEO for {bk}: per element MAD (slope model / role constant only), n')
    for ro in ROLES:
        R = roleD[ro]
        for e in els[ro]:
            tr = [t for t in R if t['el'] != e]; te = [t for t in R if t['el'] == e]
            X = np.array([[1, t['x'][xk]] for t in tr]); y = np.array([t['err'][var] for t in tr]); c, *_ = np.linalg.lstsq(X, y, rcond=None)
            r1 = [t['err'][var] - c[0] - c[1] * t['x'][xk] for t in te]; r0 = [t['err'][var] - y.mean() for t in te]
            out['loeo'][f'{ro}_{e}'] = {'n': len(te), 'mad_slope': float(np.mean(np.abs(r1))), 'mad_const': float(np.mean(np.abs(r0)))}
        tot1 = np.mean([out['loeo'][f'{ro}_{e}']['mad_slope'] for e in els[ro]]); tot0 = np.mean([out['loeo'][f'{ro}_{e}']['mad_const'] for e in els[ro]])
        print(f'  {ro}: ' + ', '.join(f"{e} {out['loeo'][f'{ro}_{e}']['mad_slope']:.0f}/{out['loeo'][f'{ro}_{e}']['mad_const']:.0f} ({out['loeo'][f'{ro}_{e}']['n']})" for e in els[ro])
              + f' | element mean {tot1:.1f}/{tot0:.1f}')

    # (iii) descriptors the model has, with and without + b q_ref of the best counted reference set and form
    out['partial'] = {}
    print(f'\n(iii) LOO-MAD pooled (n): descriptor alone -> + b x[{xk}]  (both variants)')
    for var in VARS:
        for name in ('elem', 'elem+CN', 'elem x hyb', 'elem+pair'):
            for withx in (False, True):
                res = {}
                for ro in ROLES:
                    R = roleD[ro]; cols = []
                    if name == 'elem x hyb':
                        for e, h in sorted({(t['el'], t['hyb']) for t in R}): cols.append(lambda t, e=e, h=h: float(t['el'] == e and t['hyb'] == h))
                    else:
                        for e in els[ro]: cols.append(lambda t, e=e: float(t['el'] == e))
                    if name == 'elem+CN': cols.append(lambda t: t['cn'])
                    if name == 'elem+pair':
                        from collections import Counter
                        pc = Counter(t['pair'] for t in R)
                        for pr in sorted(p for p, m in pc.items() if m >= 2 and not p.endswith('none')): cols.append(lambda t, pr=pr: float(t['pair'] == pr))
                    if withx: cols.append(lambda t: t['x'][xk])
                    res.update(lstsq_loo(R, var, cols))
                v = np.abs(np.array(list(res.values())))
                out['partial'][f'{var}|{name}|{withx}'] = {'loo_mad': float(v.mean()), 'n': len(v)}
            o0 = out['partial'][f'{var}|{name}|False']; o1 = out['partial'][f'{var}|{name}|True']
            print(f"  {var} {name}: {o0['loo_mad']:.1f} ({o0['n']}) -> {o1['loo_mad']:.1f} ({o1['n']})")
    json.dump(out, open(f'{HERE}/f17_ref_charge_explains.json', 'w'), indent=1)


main()
