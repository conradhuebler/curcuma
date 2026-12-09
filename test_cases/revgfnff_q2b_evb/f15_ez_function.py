#!/usr/bin/env python3
# Claude Generated (Dec 9, 2026, RWP-Q F1.5). E_Z(q) under the clarified design rule (operator, Dec 9, Option A: parameters per atom
# = element x valence state x charge, and per element pair; none per group of >= 3 atoms). Offline evaluation of the 64 species of
# f14_species_table.json (no ORCA). Target: PA error (curcuma - DLPNO, kcal/mol) per species, compared within one role (anion / cation)
# only; every model carries a constant per role (absorbed in the element constants when a role is fitted alone).
# q = Phase-2 charge of the site atom (q2_site of the table: charge-carrying atom of an anion, proton-carrying atom of a cation).
# Models (fixed by the task before the evaluation, nothing added afterwards):
#   M0  constant per element
#   M5  per element: constant + a q + b q^2 (only elements with >= 4 species in the role; the others keep a constant only)
#   M5h M5 with the constant per (element, hybridisation class of the site); a, b per element
#   M6  M5 + element-pair constant (site element, element of the first-shell neighbour with the largest bond order); a pair constant
#       only for pairs shared by >= 2 species of the role, otherwise none (reported as 'not fittable')
#   M7  M6 + one global slope in CN (per role)
# Bond order of a neighbour = 1 + topological pi bond order (pibo of the GFN-FF topology, verbosity-3 bond breakdown of curcuma -sp on
#   the ion). Tie rule (set before the evaluation, the task names none): equal bond order -> the neighbour with the larger Z.
# Evaluation: leave-one-species-out within a role; a left-out species whose feature vector is not in the row space of the training
#   design matrix (a parameter not determinable after leaving it out) is 'not predictable' and counted.
# Controls: (a) permutation of q within each M5 element and role (1000 permutations): LOO gain M0 -> M5 vs permuted assignments;
#   (b) leave-one-element-out with role constant + global a q + b q^2; (c) M5 with q replaced by the Phase-1 charge and by the
#   hardness term h = 1/2 A_ii q^2 (A_ii = diagonal of the last Phase-2 EEQ matrix, Eh; h in kcal/mol).
# Descriptors missing in the table (A_ii, neighbour bond orders) come from one curcuma -sp per ion (b2, verbosity 3), cached in
#   f15_descriptors.json. Status: AI-generated, machine-run, not reviewed.
# usage: python3 f15_ez_function.py [--curcuma BIN] [--q0 DIR] [--perm 1000]
import os, re, json, argparse, tempfile, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); KCAL = 627.509474
ZSYM = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 15: 'P', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I'}
ZNUM = {v: k for k, v in ZSYM.items()}
VARS = ('b2', 'b2_csr'); ROLES = ('anion', 'cation'); MODELS = ('M0', 'M5', 'M5h', 'M6', 'M7')


def run_desc(binary, geom, charge, site, tmp):
    """One curcuma -sp (b2, verbosity 3) on the ion. curcuma prints the per-atom Phase-2 decomposition (alpeeq, gameeq, A(i,i)) only
    for <= 10 atoms; for larger ions the site atom is moved to position 0, where the 'Constant Corrected Parameters' block prints its
    gameeq (alpeeq then follows from a per-element fit, see collect). Indices are mapped back to the original order."""
    order = [site] + [k for k in range(len(geom)) if k != site] if len(geom) > 10 else list(range(len(geom)))
    inv = {new: old for new, old in enumerate(order)}; geom = [geom[k] for k in order]
    r = _run_desc(binary, geom, charge, tmp)
    if len(geom) > 10:
        r['q2'] = [r['q2'][order.index(k)] for k in range(len(geom))]; r['q1'] = [r['q1'][order.index(k)] for k in range(len(geom))]
        r['bonds'] = [(inv[i], inv[j], pb) for i, j, pb in r['bonds']]
    r['order'] = order
    return r


def _run_desc(binary, geom, charge, tmp):
    d = tempfile.mkdtemp(prefix='f15_', dir=tmp)
    try:
        open(f'{d}/s.xyz', 'w').write(f'{len(geom)}\n\n' + ''.join(f'{g[0]} {g[1]:.10f} {g[2]:.10f} {g[3]:.10f}\n' for g in geom))
        p = subprocess.run([binary, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-no_bmt', '-threads', '1',
                            '-verbosity', '3', '-gfnff.dump_charges', 'true'], cwd=d, capture_output=True, text=True, timeout=900)
        s = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        n = len(geom)
        dump = json.load(open(f'{d}/charges_dump_N{n}.json')) if n > 1 else None
    finally:
        shutil.rmtree(d, ignore_errors=True)
    if n == 1:  # free ion: no Phase-2 system, A_ii not needed (one-species elements carry a constant only)
        return {'q2': [float(charge)], 'Aii': None, 'bonds': [], 'rc': p.returncode}
    q2 = [a['q_phase2'] for a in dump['atoms']]; q1 = [a['q_phase1'] for a in dump['atoms']]
    nb = int(re.search(r'Detected (\d+) bonds', s).group(1))
    bonds = [(int(m.group(1)), int(m.group(2)), float(m.group(3))) for m in
             re.finditer(r'COMPLETE BREAKDOWN: (\d+)-(\d+) \(Z\d+-Z\d+\) ===.*?pibo=([-\d.]+)', s, re.S)]
    assert len(q2) == n and len(bonds) == nb, (len(q2), n, len(bonds), nb)
    cb = s.split('=== EEQ Phase 2: Constant Corrected Parameters ===')[-1]
    g0 = float(re.search(r'Atom 0 \(Z=\d+\):.*?gameeq = (\S+)', cb, re.S).group(1))
    if n > 10:  # curcuma prints the A matrix and alpeeq only for <= 10 atoms: A_ii of atom 0 completed in collect
        return {'q2': q2, 'q1': q1, 'Aii': None, 'gameeq0': g0, 'bonds': bonds, 'rc': p.returncode}
    blk = s.split('Phase 2 solution charges')[-2].split('Complete A matrix')[-1].split('RHS')[0]
    A = np.array([[float(v) for v in r.split()] for r in re.findall(r'Row\s+\d+:([^\n]*)', blk)])
    dg = s.split('PHASE 2 EEQ FULL DIAGNOSTICS')[-1]
    alp = [float(v) for v in re.findall(r'alpeeq=\s*(\S+)', dg)][:n]; gam = [float(v) for v in re.findall(r'gameeq=\s*(\S+)', dg)][:n]
    assert len(alp) == n and len(gam) == n
    return {'q2': q2, 'q1': q1, 'Aii': list(np.diag(A)[:n]), 'alpeeq': alp, 'gameeq': gam, 'gameeq0': g0, 'bonds': bonds, 'rc': p.returncode}


def collect(a):
    tab = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    cache_f = f'{HERE}/f15_descriptors.json'
    cache = json.load(open(cache_f)) if os.path.exists(cache_f) else {}
    todo = [s for s in tab if s['label'] not in cache]
    if todo:
        tmp = tempfile.mkdtemp(prefix='f15_')
        geo = {s['label']: json.load(open(f"{a.q0}/jobs/{s['ion_job']}/result.json"))['geometry'] for s in todo}
        with ThreadPoolExecutor(4) as ex:
            res = list(ex.map(lambda s: run_desc(a.curcuma, geo[s['label']], s['charge'], s['site_index'], tmp), todo))
        shutil.rmtree(tmp, ignore_errors=True)
        for s, r in zip(todo, res):
            r['elements'] = [g[0] for g in geo[s['label']]]; cache[s['label']] = r
        json.dump(cache, open(cache_f, 'w'), indent=0)
    # A_ii for ions > 10 atoms: A_ii = gameeq + sqrt(2/pi)/sqrt(alpeeq), alpeeq = (alpha_Z + ff_Z qa)^2 (Phase-1 charge qa);
    # alpha_Z, ff_Z fitted per element on every atom of the <= 10-atom ions (residual printed), gameeq of the site from the run
    TS = 0.797884560802866; afit = {}; chk = []
    for lab, c in cache.items():
        if c.get('alpeeq'):
            for k, e in enumerate(c['elements']):
                afit.setdefault(e, []).append((c['q1'][k], np.sqrt(c['alpeeq'][k])))
                chk.append(abs(c['Aii'][k] - c['gameeq'][k] - TS / np.sqrt(c['alpeeq'][k])))
    acoef = {}
    for e, v in afit.items():
        X = np.array([[1, x] for x, _ in v]); y = np.array([y for _, y in v]); cc, *_ = np.linalg.lstsq(X, y, rcond=None)
        acoef[e] = (cc, float(np.max(np.abs(y - X @ cc))), len(v))
    print(f'A_ii check (<= 10 atoms): max |A_ii - gameeq - TS/sqrt(alpeeq)| = {max(chk):.1e}; sqrt(alpeeq) fit max residual: '
          + ', '.join(f'{e} {r:.1e} (n {m})' for e, (_, r, m) in sorted(acoef.items())))
    D = []; dq = []
    for s in tab:
        c = cache[s['label']]; i = s['site_index']; el = c['elements']
        dq.append(abs(c['q2'][i] - s['q2_site']))
        assert el[i] == s['element'] and dq[-1] < 2e-3, (s['label'], c['q2'][i], s['q2_site'])
        if c['Aii'] is None and len(el) > 10:
            cc = acoef[el[i]][0]; c['Aii'] = [None] * len(el); c['Aii'][i] = c['gameeq0'] + TS / (cc[0] + cc[1] * c['q1'][i])
        if c['Aii'] is None: c['Aii'] = [None]
        nbs = [(1.0 + pb, ZNUM[el[j if k == i else k]], el[j if k == i else k]) for k, j, pb in c['bonds'] if i in (k, j)]
        pair = s['element'] + '-' + (max(nbs)[2] if nbs else 'none')
        D.append({'label': s['label'], 'el': s['element'], 'role': s['role'], 'q': s['q2_site'], 'q1': s['q1_site'],
                  'hard': 0.5 * c['Aii'][i] * s['q2_site'] ** 2 * KCAL if c['Aii'][i] is not None else float('nan'),
                  'Aii': c['Aii'][i] if c['Aii'][i] is not None else float('nan'), 'cn': s['cn_site'], 'hyb': s['hyb_site'],
                  'pair': pair, 'bo_max': max(nbs)[0] if nbs else 0.0, 'err': {v: s[f'err_{v}'] for v in VARS}})
    print(f'site q2 vs f14 table: max |dq| = {max(dq):.1e} (n = {len(dq)})')
    return D


def m5_elements(D):
    return {e for e in {t['el'] for t in D} if sum(t['el'] == e for t in D) >= 4}


def design(train, model, x='q', m5els=None, pairs=None):
    """Column builder fixed on the training set; returns f(t) -> feature vector. m5els/pairs from the full role set."""
    cols = []
    for e in sorted({t['el'] for t in train}):
        if model == 'M5h' and e in m5els:
            for h in sorted({t['hyb'] for t in train if t['el'] == e}):
                cols.append(lambda t, e=e, h=h: float(t['el'] == e and t['hyb'] == h))
        else:
            cols.append(lambda t, e=e: float(t['el'] == e))
    if model != 'M0':
        for e in sorted(m5els):
            cols.append(lambda t, e=e: t[x] if t['el'] == e else 0.0)
            cols.append(lambda t, e=e: t[x] ** 2 if t['el'] == e else 0.0)
    if model in ('M6', 'M7'):
        for pr in sorted(pairs):
            cols.append(lambda t, pr=pr: float(t['pair'] == pr))
    if model == 'M7':
        cols.append(lambda t: t['cn'])
    return lambda t: np.array([c(t) for c in cols])


def fit(train, var, f):
    X = np.array([f(t) for t in train]); y = np.array([t['err'][var] for t in train])
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    return X, c


def predictable(X, ft):
    """ft in the row space of X (a parameter that ft needs is determined by the training rows)."""
    P = np.linalg.pinv(X) @ X
    return np.linalg.norm(ft - ft @ P) <= 1e-8 * max(1.0, np.linalg.norm(ft))


def evaluate(D, var, model, x='q'):
    """D: species of one role. Returns LOO residuals, in-sample residuals, parameter counts per element."""
    m5els = m5_elements(D)
    from collections import Counter
    pc = Counter(t['pair'] for t in D); pairs = {p for p, n in pc.items() if n >= 2 and not p.endswith('none')}
    unfit_pairs = sorted(p for p, n in pc.items() if n < 2)
    f = design(D, model, x, m5els, pairs); X, c = fit(D, var, f)
    ins = {t['label']: t['err'][var] - f(t) @ c for t in D}
    npar = {}
    for e in sorted({t['el'] for t in D}):
        Xe = np.array([f(t) for t in D if t['el'] == e])
        npar[e] = (int(np.linalg.matrix_rank(Xe)), len(Xe))
    loo, notpred = {}, []
    for k, t in enumerate(D):
        tr = D[:k] + D[k + 1:]
        fk = design(tr, model, x, m5els, pairs); Xk, ck = fit(tr, var, fk)
        ft = fk(t)
        # an element without training species gives a zero row (no constant): not predictable either
        if t['el'] not in {u['el'] for u in tr} or not predictable(Xk, ft): notpred.append(t['label']); continue
        loo[t['label']] = t['err'][var] - ft @ ck
    return {'loo': loo, 'ins': ins, 'npar': npar, 'notpred': notpred, 'rank': int(np.linalg.matrix_rank(X)), 'n': len(D),
            'coef': c.tolist(), 'pairs_fitted': sorted(pairs), 'pairs_unfittable': unfit_pairs}


def spreads(D, res):
    out = {}
    for e in sorted({t['el'] for t in D}):
        v = [res[t['label']] for t in D if t['el'] == e and t['label'] in res]
        if len(v) >= 2: out[e] = float(max(v) - min(v))
    return out


def m5_coefs(D, var, x='q'):
    """Per M5 element: c0 + a q + b q^2 fitted on that element alone (identical to the joint M5 fit, columns separate)."""
    out = {}
    for e in sorted(m5_elements(D)):
        S = [t for t in D if t['el'] == e]
        X = np.array([[1, t[x], t[x] ** 2] for t in S]); y = np.array([t['err'][var] for t in S])
        c, *_ = np.linalg.lstsq(X, y, rcond=None); out[e] = [float(v) for v in c]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', default=f'{HERE}/../../release_m/curcuma')
    ap.add_argument('--q0', default=f'{HERE}/../../../_q0_orca')
    ap.add_argument('--perm', type=int, default=1000); a = ap.parse_args()
    D = collect(a); out = {'species': D, 'models': {}, 'controls': {}}
    print('| role | species | el | q2 | q1 | CN | hyb | pair | BO | A_ii | h kcal | err b2 | err CSR |')
    for t in D:
        print(f"| {t['role']} | {t['label']} | {t['el']} | {t['q']:+.3f} | {t['q1']:+.3f} | {t['cn']:.2f} | {t['hyb']} | {t['pair']} | "
              f"{t['bo_max']:.2f} | {t['Aii']:.3f} | {t['hard']:.1f} | {t['err']['b2']:.1f} | {t['err']['b2_csr']:.1f} |")
    rng = np.random.default_rng(20261209)
    for var in VARS:
        for role in ROLES:
            R = [t for t in D if t['role'] == role]; m5els = m5_elements(R)
            print(f'\n== {var} {role} (n = {len(R)}; M5 elements {sorted(m5els)}) ==')
            for M in MODELS:
                r = evaluate(R, var, M); key = f'{var}_{role}_{M}'
                lv = np.array(list(r['loo'].values())); m5l = [abs(r['loo'][t['label']]) for t in R if t['el'] in m5els and t['label'] in r['loo']]
                over = {e: f'{p}/{n}' for e, (p, n) in r['npar'].items() if p > n / 2}
                r.update(loo_mad=float(np.mean(np.abs(lv))), loo_max=float(np.max(np.abs(lv))), loo_n=len(lv),
                         loo_mad_m5els=float(np.mean(m5l)), ins_mad=float(np.mean(np.abs(list(r['ins'].values())))),
                         spread_ins=spreads(R, r['ins']), spread_loo=spreads(R, r['loo']), overfit=over)
                out['models'][key] = r
                print(f"{M}: rank {r['rank']}/n {r['n']} | LOO n {r['loo_n']} MAD {r['loo_mad']:.1f} (M5 els {r['loo_mad_m5els']:.1f}) max {r['loo_max']:.1f} "
                      f"| in-sample MAD {r['ins_mad']:.1f} | not pred {r['notpred']} | overfit(p/n) {over}")
                print('   spread in-sample ' + ', '.join(f'{e} {s:.1f}' for e, s in r['spread_ins'].items()))
                print('   spread LOO       ' + ', '.join(f'{e} {s:.1f}' for e, s in r['spread_loo'].items()))
                if M == 'M6': print(f"   pairs fitted {r['pairs_fitted']}, not fittable (n<2) {r['pairs_unfittable']}")
            # (a) permutation test of q within each M5 element
            base0 = out['models'][f'{var}_{role}_M0']; base5 = out['models'][f'{var}_{role}_M5']
            sel = [t['label'] for t in R if t['el'] in m5els and t['label'] in base0['loo'] and t['label'] in base5['loo']]
            gain = np.mean([abs(base0['loo'][l]) for l in sel]) - np.mean([abs(base5['loo'][l]) for l in sel])
            pg = []
            for _ in range(a.perm):
                P = [dict(t) for t in R]
                for e in m5els:
                    idx = [i for i, t in enumerate(P) if t['el'] == e]; qs = rng.permutation([P[i]['q'] for i in idx])
                    for i, qv in zip(idx, qs): P[i]['q'] = float(qv)
                rp = evaluate(P, var, 'M5')
                pg.append(np.mean([abs(base0['loo'][l]) for l in sel]) - np.mean([abs(rp['loo'].get(l, np.nan)) for l in sel]))
            pg = np.array(pg); pval = (1 + np.sum(pg >= gain)) / (1 + len(pg))
            out['controls'][f'{var}_{role}_perm'] = {'gain': float(gain), 'n': len(sel), 'p': float(pval), 'perm_median': float(np.nanmedian(pg))}
            print(f'(a) perm: LOO gain M0->M5 {gain:.1f} kcal/mol (n = {len(sel)}), permuted median {np.nanmedian(pg):.1f}, p = {pval:.3f}')
            # (b) leave-one-element-out, role constant + global a q + b q^2
            loeo = {}
            for e in sorted({t['el'] for t in R}):
                tr = [t for t in R if t['el'] != e]; te = [t for t in R if t['el'] == e]
                X = np.array([[1, t['q'], t['q'] ** 2] for t in tr]); y = np.array([t['err'][var] for t in tr])
                c, *_ = np.linalg.lstsq(X, y, rcond=None)
                rr = [t['err'][var] - np.array([1, t['q'], t['q'] ** 2]) @ c for t in te]
                loeo[e] = {'n': len(te), 'mad': float(np.mean(np.abs(rr))), 'mean': float(np.mean(rr)), 'spread': float(max(rr) - min(rr))}
            out['controls'][f'{var}_{role}_loeo'] = loeo
            print('(b) LOEO MAD/mean ' + ', '.join(f"{e} {v['mad']:.1f}/{v['mean']:+.1f} (n {v['n']})" for e, v in loeo.items()))
            # (c) M5 with q1 and with the hardness term
            for x in ('q1', 'hard'):
                r = evaluate(R, var, 'M5', x); lv = np.array(list(r['loo'].values()))
                r.update(loo_mad=float(np.mean(np.abs(lv))), loo_max=float(np.max(np.abs(lv))), loo_n=len(lv),
                         spread_ins=spreads(R, r['ins']), spread_loo=spreads(R, r['loo']))
                out['controls'][f'{var}_{role}_M5_{x}'] = r
                print(f"(c) M5[{x}]: LOO n {len(lv)} MAD {r['loo_mad']:.1f} max {r['loo_max']:.1f} | spread LOO "
                      + ', '.join(f'{e} {s:.1f}' for e, s in r['spread_loo'].items()))
            out['models'][f'{var}_{role}_M5']['coef_per_element'] = m5_coefs(R, var)
            print('M5 coefficients (c0, a per e, b per e^2), kcal/mol: ' +
                  '; '.join(f'{e} {c[0]:.0f} {c[1]:+.0f} {c[2]:+.0f}' for e, c in m5_coefs(R, var).items()))
    json.dump(out, open(f'{HERE}/f15_ez_function.json', 'w'), indent=1, default=float)


main()
