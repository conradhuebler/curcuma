#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q F1.17, pre-registration of the second hold-out). Status: AI-generated (🤖), machine-run (⚙️),
# not reviewed. No ORCA. Companion of docs/REV_GFNFF_F117_HOLDOUT2_PREREG_2026-12-13.md.
# Parts:
#   1. frozen values: S0 (err = c_Z) and S1 (err = c_Z + s n_heavy) fitted on two sets, 35 training anions (f115_substituent.json input,
#      f14_species_table.json + f110 n_heavy) and 49 anions (35 + the 14 hold-out-1 anions of f115_holdout_eval.json, err on the r2SCAN-3c
#      geometries); fit = within-element least squares (same as f115_substituent.fit_insample), c_Z = mean_Z(err - s n_heavy).
#      Reported-only control S1_45 = 49 minus the four acceptor carbanions of hold-out 1.
#   2. power (no structures needed): (A) paired bootstrap of the hold-out-1 non-carbon residuals (ratio 0.76) rescaled to a true ratio of 0.76
#      or 1.00; (B) generative simulation in the design of this hold-out: err = truth + eps, eps drawn from the out-of-sample S1 residuals of
#      N, O, P, S (training LOO + hold-out 1), truth = S0_49 + lambda (S1_49 - S0_49); full counted criterion simulated.
#   3. model side for the documentation (start geometries only): Open Babel --gen3d -> xtb 6.7.1 GFN2 --opt tight (gas phase) -> curcuma -sp
#      revgfnff (b2) with /tmp/curcuma_frozen_f113 (md5 a8c2bedf...), n_heavy by the 1.25 x covalent-radii rule, predictions S0/S1 (35, 49, 45).
# usage: systemd-run --user --scope -p MemoryMax=8G python3 f117_holdout2_predict.py [--workers 4] [--skip-run] [--power-only]
#        > f117_holdout2_predict.out
import os, re, json, argparse, subprocess, shutil, hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f'{HERE}/f117_holdout2'
BIN = '/tmp/curcuma_frozen_f113'; MD5 = 'a8c2bedfe346a9b9dcbf4724a3e1e03c'
XTB = '/opt/bin/xtb'
KCAL = 627.509474; KJ = 4.184
ZNUM = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Si': 14, 'P': 15, 'S': 16}
RCOV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'Si': 1.11, 'P': 1.07, 'S': 1.05}
SEED = 20261213
ACCEPTOR_C = ['C(CN)3-', '(CH3)2C(CN)-', 'CH3C(CN)2-', '(CH3)2C(CHO)-']
# priority order (prefix of length n >= 12 keeps >= 3 species per element and >= 4 with n_heavy 2);
# label, element, anion SMILES, neutral SMILES, site (heavy-atom index in both SMILES), registered n_heavy, tags, reason
SPECIES = [
    ('pyrrolidide', 'N', '[N-]1CCCC1', 'N1CCCC1', 0, 2, ['ring'], 'N, n_heavy 2, five-ring, saturated'),
    ('phospholanide', 'P', '[P-]1CCCC1', 'P1CCCC1', 0, 2, ['ring'], 'P, n_heavy 2, five-ring, saturated'),
    ('n-C3H7NH-', 'N', 'CCC[NH-]', 'CCCN', 3, 1, ['alkyl'], 'N, n_heavy 1, n-propyl (chain length vs C2H5NH-)'),
    ('t-C4H9PH-', 'P', 'CC(C)(C)[PH-]', 'CC(C)(C)P', 4, 1, ['alkyl'], 'P, n_heavy 1, tert-butyl (alpha branching)'),
    ('t-C4H9O-', 'O', 'CC(C)(C)[O-]', 'CC(C)(C)O', 4, 1, ['alkyl'], 'O, n_heavy 1, tert-butyl (alpha branching, three beta C)'),
    ('CF3CH2S-', 'S', 'FC(F)(F)C[S-]', 'FC(F)(F)CS', 5, 1, ['fluoro'], 'S, n_heavy 1, beta-CF3 (S analogue of the hold-out-1 outlier CF3CH2O-)'),
    ('piperidide', 'N', '[N-]1CCCCC1', 'N1CCCCC1', 0, 2, ['ring'], 'N, n_heavy 2, six-ring'),
    ('CH3(i-C3H7)P-', 'P', 'C[P-]C(C)C', 'CPC(C)C', 1, 2, ['alkyl'], 'P, n_heavy 2, acyclic, methyl + isopropyl'),
    ('CHF2CH2O-', 'O', 'FC(F)C[O-]', 'FC(F)CO', 4, 1, ['fluoro'], 'O, n_heavy 1, beta-CHF2 (fluorine count 2; CF3CH2O- in hold-out 1 has 3)'),
    ('i-C4H9S-', 'S', 'CC(C)C[S-]', 'CC(C)CS', 4, 1, ['alkyl'], 'S, n_heavy 1, iso-butyl (beta branching)'),
    ('(CH3)3SiO-', 'O', 'C[Si](C)(C)[O-]', 'C[Si](C)(C)O', 4, 1, ['silyl'], 'O, n_heavy 1, silanolate; O-Si pair absent from training'),
    ('c-C3H5S-', 'S', '[S-]C1CC1', 'SC1CC1', 0, 1, ['cyclopropyl'], 'S, n_heavy 1, cyclopropyl'),
    ('CF3CH2NH-', 'N', 'FC(F)(F)C[NH-]', 'FC(F)(F)CN', 5, 1, ['fluoro'], 'N, n_heavy 1, beta-CF3'),
    ('H3SiPH-', 'P', '[SiH3][PH-]', '[SiH3]P', 1, 1, ['silyl'], 'P, n_heavy 1, silyl; P-Si pair absent from training'),
    ('azetidide', 'N', '[N-]1CCC1', 'N1CCC1', 0, 2, ['ring'], 'N, n_heavy 2, four-ring (strain)'),
    ('phosphinanide', 'P', '[P-]1CCCCC1', 'P1CCCCC1', 0, 2, ['ring'], 'P, n_heavy 2, six-ring'),
    ('H3SiNH-', 'N', '[SiH3][NH-]', '[SiH3]N', 1, 1, ['silyl'], 'N, n_heavy 1, silyl; N-Si pair absent from training'),
    ('c-C3H5PH-', 'P', '[PH-]C1CC1', 'PC1CC1', 0, 1, ['cyclopropyl'], 'P, n_heavy 1, cyclopropyl'),
    ('CH3(t-C4H9)N-', 'N', 'C[N-]C(C)(C)C', 'CNC(C)(C)C', 1, 2, ['alkyl'], 'N, n_heavy 2, acyclic, methyl + tert-butyl'),
    ('CH2FCH2O-', 'O', 'FCC[O-]', 'FCCO', 3, 1, ['fluoro'], 'O, n_heavy 1, beta-CH2F (fluorine count 1); risk: ring closure to oxirane + F-'),
]
N_CHOSEN = 20   # fixed in the pre-registration from the power table printed below


# ---------------------------------------------------------------- frozen values
def training_49():
    f14 = {s['label']: s for s in json.load(open(f'{HERE}/f14_species_table.json'))['species']}
    f110 = {s['label']: s for s in json.load(open(f'{HERE}/f110_esp_followup.json'))['species']}
    D = [{'label': l, 'el': s['element'], 'n': int(f110[l]['n_heavy']), 'err': s['err_b2'], 'set': 'train'}
         for l, s in f14.items() if s['role'] == 'anion']
    ho = json.load(open(f'{HERE}/f115_holdout_eval.json'))
    D += [{'label': r['label'], 'el': r['element'], 'n': int(r['n_heavy']), 'err': r['err'], 'set': 'holdout1', 'pred35': r['pred']}
          for r in ho['species'] if not r['excluded']]
    return D


def fit(D, slope=True):
    """Within-element least squares slope (as f115_substituent.fit_insample); c_Z = mean_Z(err - s n)."""
    els = sorted({d['el'] for d in D}); y = np.array([d['err'] for d in D]); n = np.array([d['n'] for d in D], float)
    g = np.array([d['el'] for d in D])
    s = 0.0
    if slope:
        xc = n.copy(); yc = y.copy()
        for e in els: m = g == e; xc[m] -= n[m].mean(); yc[m] -= y[m].mean()
        s = float(np.sum(xc * yc) / np.sum(xc * xc))
    c = {e: float(np.mean(y[g == e] - s * n[g == e])) for e in els}
    nbar = {e: float(n[g == e].mean()) for e in els}
    cnt = {e: int(np.sum(g == e)) for e in els}
    return {'c_Z': c, 's': s, 'mean_n_heavy': nbar, 'n_species': cnt, 'n_total': len(D)}


def frozen_models(D):
    t35 = [d for d in D if d['set'] == 'train']; t45 = [d for d in D if d['label'] not in ACCEPTOR_C]
    M = {'S0_35': fit(t35, False), 'S1_35': fit(t35), 'S0_49': fit(D, False), 'S1_49': fit(D), 'S0_45': fit(t45, False), 'S1_45': fit(t45)}
    return M


def predict(M, el, n):
    return {k: m['c_Z'][el] + m['s'] * n for k, m in M.items()}


# ---------------------------------------------------------------- statistics (also used by the evaluation later)
def ranks(v):
    v = np.asarray(v, float); o = np.argsort(v, kind='mergesort'); r = np.empty(len(v)); i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]: j += 1
        r[o[i:j + 1]] = 0.5 * (i + j) + 1; i = j + 1
    return r


def spearman(a, b):
    ra, rb = ranks(a), ranks(b)
    if np.std(ra) == 0 or np.std(rb) == 0: return float('nan')
    return float(np.corrcoef(ra, rb)[0, 1])


def within_slope(el, n, err, elements=('N', 'P')):
    """Criterion B slope: pooled within-element LS slope of err on n_heavy over the given elements, no frozen constant used."""
    num = den = 0.0
    for e in elements:
        ix = [i for i, z in enumerate(el) if z == e]
        if len(ix) < 2: continue
        x = np.asarray(n, float)[ix]; y = np.asarray(err, float)[ix]
        num += np.sum((x - x.mean()) * (y - y.mean())); den += np.sum((x - x.mean()) ** 2)
    return float(num / den) if den > 0 else float('nan')


def criteria(el, n, err, P0, P1, nbar, c0):
    """Counted criterion (pre-registration section d) for one data set; P0/P1 = S0_49/S1_49 predictions."""
    err = np.asarray(err, float); P0 = np.asarray(P0, float); P1 = np.asarray(P1, float); n = np.asarray(n, float)
    m0 = np.mean(np.abs(err - P0)); m1 = np.mean(np.abs(err - P1)); ratio = m1 / m0
    x = n - np.array([nbar[e] for e in el]); y = err - np.array([c0[e] for e in el])
    sh = float(np.sum(x * y) / np.sum(x * x)) if np.sum(x * x) > 0 else float('nan')
    rho = spearman(P1, err)
    c1, c2, c3 = ratio <= 0.85, sh > 0, rho >= 0.5
    verdict = 'carries' if (c1 and c2 and c3) else ('refuted' if ratio >= 1.12 else 'undecided')
    two = n == 2; one = n == 1
    r2 = np.mean(np.abs(err[two] - P1[two])) / np.mean(np.abs(err[two] - P0[two])) if two.any() else float('nan')
    r1 = np.mean(np.abs(err[one] - P1[one])) / np.mean(np.abs(err[one] - P0[one])) if one.any() else float('nan')
    return {'ratio': float(ratio), 'slope_h': sh, 'spearman': rho, 'c1': bool(c1), 'c2': bool(c2), 'c3': bool(c3), 'verdict': verdict,
            'ratio_n2': float(r2), 'ratio_n1': float(r1), 's_within_NP': within_slope(el, n, err)}


def strat_boot_within(el, n, err, B, rng):
    """Criterion B interval: resample species with replacement inside each (element, n_heavy) cell of N and P."""
    err = np.asarray(err, float); n = np.asarray(n, float); num = np.zeros(B); den = np.zeros(B)
    for e in ('N', 'P'):
        X, Y = [], []
        for k in sorted({n[i] for i in range(len(el)) if el[i] == e}):
            c = np.array([i for i in range(len(el)) if el[i] == e and n[i] == k]); ix = c[rng.integers(0, len(c), (B, len(c)))]
            X.append(n[ix]); Y.append(err[ix])
        if not X: continue
        X = np.concatenate(X, 1); Y = np.concatenate(Y, 1)
        xm = X.mean(1, keepdims=True); ym = Y.mean(1, keepdims=True)
        num += np.sum((X - xm) * (Y - ym), 1); den += np.sum((X - xm) ** 2, 1)
    v = num / den   # den > 0 always: each element keeps both n_heavy levels by construction
    return [float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))]


def perm_matrix(el, n, elements=('N', 'P')):
    """All distinct assignments of the observed n_heavy values within each element of N and P (exact permutation set), as within-element
    centred x rows (A, n_species); other species get 0. Returns (Xc, den); s_w(y) = Xc @ y / den for every assignment; row 0 = observed."""
    import itertools
    n = np.asarray(n, float); blocks = []
    for e in elements:
        ix = [i for i in range(len(el)) if el[i] == e]
        if len(ix) < 2: continue
        vals = n[ix]; k2 = int(np.sum(vals == vals.max())); opts = []
        obs = tuple(sorted(j for j, v in enumerate(vals) if v == vals.max()))
        combos = [obs] + [c for c in itertools.combinations(range(len(ix)), k2) if c != obs]
        for c in combos:
            x = np.full(len(ix), vals.min()); x[list(c)] = vals.max(); opts.append((ix, x - x.mean()))
        blocks.append(opts)
    rows = []
    for prod in itertools.product(*blocks):
        r = np.zeros(len(el))
        for ix, xc in prod: r[ix] = xc
        rows.append(r)
    Xc = np.array(rows); den = float(np.sum(Xc[0] ** 2))
    return Xc, den


def criterion_B(el, n, err, s_ref, PM=None):
    """Second criterion (pre-registration section d, B): within-element slope over N and P (no frozen constant), exact one-sided
    permutation p (n_heavy permuted within element) for s_w > 0, and exact two-sided p for s_w = s_ref (y' = err - s_ref n)."""
    Xc, den = PM if PM is not None else perm_matrix(el, n)
    err = np.asarray(err, float); s_all = Xc @ err / den; s_obs = s_all[0]
    p_pos = float(np.mean(s_all >= s_obs - 1e-12))
    y2 = err - s_ref * np.asarray(n, float); d_all = Xc @ y2 / den
    p_ref = float(np.mean(np.abs(d_all) >= abs(d_all[0]) - 1e-12))
    return {'s_within': float(s_obs), 'p_perm_pos': p_pos, 'p_perm_eq_sref': p_ref, 'n_perm': len(s_all),
            'B_pass': bool(s_obs > 0 and p_pos < 0.05)}


# ---------------------------------------------------------------- power
def residual_pool(D, M):
    """Out-of-sample S1 residuals of N, O, P, S: training LOO (f115_substituent.json, S1) and hold-out 1 (frozen S1_35 prediction)."""
    r = json.load(open(f'{HERE}/f115_substituent.json'))['runs']['anion|b2']
    f14 = {s['label']: s['element'] for s in json.load(open(f'{HERE}/f14_species_table.json'))['species']}
    pool = [v for l, v in zip(r['labels'], r['models']['S1']['res_loo']) if v is not None and f14[l] in ('N', 'O', 'P', 'S')]
    pool_h = [d['err'] - d['pred35']['S1'] for d in D if d['set'] == 'holdout1' and d['el'] != 'C']
    return np.array(pool), np.array(pool_h)


def power_A(D, n_list, B=20000):
    """Paired bootstrap from the 10 hold-out-1 non-carbon species (S0/S1 = frozen 35 predictions); |r1| rescaled to the target ratio;
    null: |r1| rescaled to ratio 1.00. Design-agnostic (draws keep the hold-out-1 element mix)."""
    H = [d for d in D if d['set'] == 'holdout1' and d['el'] != 'C']
    a0 = np.abs([d['err'] - d['pred35']['S0'] for d in H]); a1 = np.abs([d['err'] - d['pred35']['S1'] for d in H])
    base = a1.mean() / a0.mean(); rng = np.random.default_rng(SEED); out = {'pool_ratio': float(base), 'n_pool': len(H)}
    for n in n_list:
        ix = rng.integers(0, len(H), (B, n)); m0 = a0[ix].mean(1); m1 = a1[ix].mean(1)
        r = {}
        for tgt in (0.76, 1.00):
            q = m1 * (tgt / base) / m0
            r[f'{tgt:.2f}'] = {'P_le_0p85': float(np.mean(q <= 0.85)), 'P_ge_1p12': float(np.mean(q >= 1.12)),
                               'q': [float(v) for v in np.percentile(q, [2.5, 50, 97.5])]}
        out[n] = r
    return out


def power_B(M, design, pool, lambdas, S=20000, seed=SEED):
    """Generative simulation in the design: err_i = S0_49_i + lambda (S1_49_i - S0_49_i) + eps_i, eps from the pool (with replacement).
    Returns per lambda: expected ratio (large-sample), P(each verdict), P(c1), P(criterion B: s_within > 0, exact permutation p < 0.05),
    P(s_within consistent with s_49, exact two-sided p >= 0.05), P(ratio_n2 <= 0.85)."""
    el = [d[1] for d in design]; n = np.array([d[5] for d in design], float); s49 = M['S1_49']['s']
    P0 = np.array([M['S0_49']['c_Z'][e] for e in el]); P1 = np.array([M['S1_49']['c_Z'][e] + s49 * k for e, k in zip(el, n)])
    nbar = M['S1_49']['mean_n_heavy']; c0 = M['S0_49']['c_Z']; rng = np.random.default_rng(seed); res = {}; PM = perm_matrix(el, n)
    for lam in lambdas:
        truth = P0 + lam * (P1 - P0); cnt = {'carries': 0, 'refuted': 0, 'undecided': 0}; c1 = 0; cb = 0; cons = 0; r2ok = 0; ratios = []
        both = 0
        big = truth[None, :] + pool[rng.integers(0, len(pool), (4000, len(el)))]
        exp_ratio = float(np.mean(np.abs(big - P1)) / np.mean(np.abs(big - P0)))
        for k in range(S):
            err = truth + pool[rng.integers(0, len(pool), len(el))]
            c = criteria(el, n, err, P0, P1, nbar, c0); cnt[c['verdict']] += 1; c1 += c['c1']; ratios.append(c['ratio'])
            r2ok += c['ratio_n2'] <= 0.85
            b = criterion_B(el, n, err, s49, PM); cb += b['B_pass']; cons += b['p_perm_eq_sref'] >= 0.05
            both += (c['verdict'] == 'carries') and b['B_pass']
        res[f'{lam:.3f}'] = {'expected_ratio': exp_ratio, 'P_carries': cnt['carries'] / S, 'P_refuted': cnt['refuted'] / S,
                             'P_undecided': cnt['undecided'] / S, 'P_c1': c1 / S, 'P_ratio_n2_le_0p85': r2ok / S,
                             'P_criterion_B': cb / S, 'P_carries_and_B': both / S, 'P_sw_consistent_s49': cons / S, 'n_perm': len(PM[0]),
                             'ratio_q': [float(v) for v in np.percentile(ratios, [2.5, 50, 97.5])]}
    return res


def lambda_for(M, design, pool, target, seed=SEED):
    """lambda at which the large-sample ratio in the design equals target (bisection on 20000 x n draws)."""
    el = [d[1] for d in design]; n = np.array([d[5] for d in design], float)
    P0 = np.array([M['S0_49']['c_Z'][e] for e in el]); P1 = np.array([M['S1_49']['c_Z'][e] + M['S1_49']['s'] * k for e, k in zip(el, n)])
    eps = pool[np.random.default_rng(seed).integers(0, len(pool), (20000, len(el)))]
    f = lambda lam: np.mean(np.abs(P0 + lam * (P1 - P0) + eps - P1)) / np.mean(np.abs(P0 + lam * (P1 - P0) + eps - P0))
    lo, hi = 0.0, 3.0
    if f(hi) > target: return float('nan')
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if f(mid) > target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------- model side (start geometries)
def read_xyz(p):
    L = open(p).read().split('\n'); n = int(L[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def bonds(el, R):
    n = len(el)
    return {(i, j) for i in range(n) for j in range(i + 1, n) if np.linalg.norm(R[i] - R[j]) < 1.25 * (RCOV[el[i]] + RCOV[el[j]])}


def key(lab): return re.sub(r'[^A-Za-z0-9]+', '_', lab).strip('_')


def prep(tag, smi, charge):
    d = f'{OUT}/{tag}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(f'{d}/xtb'); os.makedirs(f'{d}/sp')
    subprocess.run(['obabel', f'-:{smi}', '-oxyz', '-O', f'{d}/start.xyz', '--gen3d'], check=True, capture_output=True)
    with open(f'{d}/xtb/xtb.log', 'w') as fo:
        r1 = subprocess.run([XTB, '../start.xyz', '--gfn', '2', '--opt', 'tight', '--chrg', str(charge), '-P', '1'], cwd=f'{d}/xtb',
                            stdout=fo, stderr=subprocess.STDOUT, env={**os.environ, 'OMP_NUM_THREADS': '1'})
    shutil.copy(f'{d}/xtb/xtbopt.xyz', f'{d}/sp/s.xyz')
    with open(f'{d}/sp/out.log', 'w') as fo:
        r2 = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-no_bmt', '-threads', '1',
                             '-verbosity', '1'], cwd=f'{d}/sp', stdout=fo, stderr=subprocess.STDOUT, timeout=900)
    return tag, r1.returncode, r2.returncode


def read_E(tag):
    s = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{OUT}/{tag}/sp/out.log').read())
    return float(re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s).group(1))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=4); ap.add_argument('--skip-run', action='store_true')
    ap.add_argument('--power-only', action='store_true'); a = ap.parse_args()
    D = training_49(); M = frozen_models(D)
    out = {'frozen': M, 'acceptor_carbanions_removed_in_S1_45': ACCEPTOR_C, 'seed': SEED}
    print('F1.17 hold-out 2 pre-registration, model side. kcal/mol (kJ/mol = x 4.184). err = curcuma - DLPNO, anion PA = E(HA) - E(A-).')
    print(f"sets: 35 = training anions, 49 = 35 + {sum(d['set'] == 'holdout1' for d in D)} hold-out-1 anions, 45 = 49 - 4 acceptor carbanions")
    print('| model | s | c_C | c_N | c_O | c_P | c_S | mean n_heavy N / O / P / S | n per element N/O/P/S |')
    for k, m in M.items():
        c = m['c_Z']; nb = m['mean_n_heavy']; nc = m['n_species']
        print(f"| {k} | {m['s']:+.3f} | {c['C']:.2f} | {c['N']:.2f} | {c['O']:.2f} | {c['P']:.2f} | {c['S']:.2f} | "
              f"{nb['N']:.3f} / {nb['O']:.3f} / {nb['P']:.3f} / {nb['S']:.3f} | {nc['N']}/{nc['O']}/{nc['P']}/{nc['S']} |")
    # check: S1_35 / S0_35 reproduce f115_substituent.json frozen values
    fr = json.load(open(f'{HERE}/f115_substituent.json'))['frozen_b2_anions']
    dev = max(abs(M['S1_35']['s'] - fr['S1']['coef']['s']), *[abs(M['S1_35']['c_Z'][e] - fr['S1']['c_Z_kcal'][e]) for e in M['S1_35']['c_Z']],
              *[abs(M['S0_35']['c_Z'][e] - fr['S0']['c_Z_kcal'][e]) for e in M['S0_35']['c_Z']])
    print(f'check: max |S0_35, S1_35 - f115_substituent.json frozen| = {dev:.2e} kcal/mol'); out['check_vs_f115_frozen'] = dev
    # hold-out-1 summary of the confound (re-computed from f115_holdout_eval.json, no new data)
    H = [d for d in D if d['set'] == 'holdout1']
    for nm, sub in (('all 14', H), ('10 without C', [d for d in H if d['el'] != 'C'])):
        m0 = np.mean([abs(d['err'] - d['pred35']['S0']) for d in sub]); m1 = np.mean([abs(d['err'] - d['pred35']['S1']) for d in sub])
        print(f'hold-out 1 ({nm}): MAD S0 {m0:.1f}, S1 {m1:.1f}, ratio {m1 / m0:.3f}')
    # power
    pool_t, pool_h = residual_pool(D, M); pool = np.concatenate([pool_t, pool_h])
    print(f'residual pool (S1 out-of-sample, N/O/P/S): training LOO n = {len(pool_t)}, hold-out 1 n = {len(pool_h)}; MAD {np.mean(np.abs(pool)):.1f}, '
          f'mean {np.mean(pool):+.1f}')
    nl = [12, 14, 16, 18, 20]
    pA = power_A(D, nl); out['power_A'] = pA
    print(f"(A) paired bootstrap of hold-out-1 non-C pairs (pool n = {pA['n_pool']}, pool ratio {pA['pool_ratio']:.3f}), 20000 draws:")
    print('| n | P(ratio<=0.85 | true 0.76) | P(>=1.12 | 0.76) | P(ratio<=0.85 | true 1.00) | P(>=1.12 | 1.00) | ratio 95 % at 0.76 |')
    for n in nl:
        r = pA[n]; print(f"| {n} | {r['0.76']['P_le_0p85']:.3f} | {r['0.76']['P_ge_1p12']:.3f} | {r['1.00']['P_le_0p85']:.3f} | {r['1.00']['P_ge_1p12']:.3f} | "
                         f"[{r['0.76']['q'][0]:.2f}, {r['0.76']['q'][2]:.2f}] |")
    print('(B) generative simulation in the design (prefix of the priority list), truth = S0_49 + lambda (S1_49 - S0_49), 20000 draws; '
          'lambda chosen so that the large-sample ratio in the design is 0.76 or 1.00, plus lambda 0 and 1:')
    print('| n | n_heavy 2 | lambda | expected ratio | P(carries) | P(refuted) | P(undecided) | P(c1) | P(crit. B) | P(carries and B) | '
          'P(s_w consistent with s_49) | P(ratio n_heavy 2 <= 0.85) | ratio 95 % |')
    out['power_B'] = {}
    for n in nl:
        des = SPECIES[:n]; lam76 = lambda_for(M, des, pool, 0.76); lam100 = lambda_for(M, des, pool, 1.00)
        lams = [l for l in (0.0, lam100, lam76, 1.0) if not np.isnan(l)]   # nan: ratio 0.76 not reachable for lambda <= 3
        pb = power_B(M, des, pool, lams); out['power_B'][n] = {'lambda_0.76': lam76, 'lambda_1.00': lam100, 'n_heavy2': sum(d[5] == 2 for d in des), 'res': pb}
        for lam, r in pb.items():
            print(f"| {n} | {sum(d[5] == 2 for d in des)} | {lam} | {r['expected_ratio']:.3f} | {r['P_carries']:.3f} | {r['P_refuted']:.3f} | "
                  f"{r['P_undecided']:.3f} | {r['P_c1']:.3f} | {r['P_criterion_B']:.3f} | {r['P_carries_and_B']:.3f} | {r['P_sw_consistent_s49']:.3f} | "
                  f"{r['P_ratio_n2_le_0p85']:.3f} | [{r['ratio_q'][0]:.2f}, {r['ratio_q'][2]:.2f}] |")
    if a.power_only:
        json.dump(out, open(f'{HERE}/f117_holdout2_predict.json', 'w'), indent=1); return
    # model side
    md5 = hashlib.md5(open(BIN, 'rb').read()).hexdigest(); assert md5 == MD5, md5
    sel = SPECIES[:N_CHOSEN]; jobs = []
    for lab, e, sa, sn, site, nh, tags, why in sel: jobs += [(f'{key(lab)}_A', sa, -1), (f'{key(lab)}_HA', sn, 0)]
    if not a.skip_run:
        os.makedirs(OUT, exist_ok=True)
        with ThreadPoolExecutor(min(a.workers, 4)) as ex: rc = list(ex.map(lambda t: prep(*t), jobs))
        print(f'{len(jobs)} structures, nonzero return codes: {[r for r in rc if r[1] or r[2]]}')
    out.update(binary=BIN, md5=md5, xtb='6.7.1 GFN2 --opt tight, gas phase', species=[])
    print('| # | species | el | n_heavy (reg.) | conn. kept A / HA | PA_model b2 (xtb geom.) | S0_35 | S1_35 | S0_49 | S1_49 | S1_45 (reported) | tags |')
    for i, (lab, e, sa, sn, site, nh_reg, tags, why) in enumerate(sel, 1):
        k = key(lab); EA = read_E(f'{k}_A'); EH = read_E(f'{k}_HA'); conn = []
        for tag in (f'{k}_A', f'{k}_HA'):
            e0, R0 = read_xyz(f'{OUT}/{tag}/start.xyz'); e1, R1 = read_xyz(f'{OUT}/{tag}/sp/s.xyz'); conn.append(e0 == e1 and bonds(e0, R0) == bonds(e1, R1))
        elA, RA = read_xyz(f'{OUT}/{k}_A/sp/s.xyz'); assert elA[site] == e, (lab, elA[site])
        nh = sum(1 for p, q in bonds(elA, RA) if site in (p, q) and elA[q if p == site else p] != 'H')
        pr = predict(M, e, nh); pa = (EH - EA) * KCAL
        out['species'].append({'label': lab, 'element': e, 'site': site, 'n_heavy': nh, 'n_heavy_registered': nh_reg, 'tags': tags, 'reason': why,
                               'smiles_anion': sa, 'smiles_neutral': sn, 'connectivity_kept': conn, 'E_anion_eh': EA, 'E_neutral_eh': EH,
                               'pa_model_b2_xtbgeom': pa, 'pred_err': pr})
        print(f"| {i} | {lab} | {e} | {nh} ({nh_reg}) | {conn[0]} / {conn[1]} | {pa:.1f} | {pr['S0_35']:.1f} | {pr['S1_35']:.1f} | {pr['S0_49']:.1f} | "
              f"{pr['S1_49']:.1f} | {pr['S1_45']:.1f} | {','.join(tags)} |")
    json.dump(out, open(f'{HERE}/f117_holdout2_predict.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
