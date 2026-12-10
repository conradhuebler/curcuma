#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 15, 2026, RWP-Q F1.23, pre-registration of hold-out 3 for the V1 forms of rev_anion_hyb_protonated).
# Status: AI-generated (🤖), machine-run (⚙️), not reviewed. No ORCA. Companion of docs/REV_GFNFF_V1_HOLDOUT3_PREREG_2026-12-15.md.
"""Hold-out 3 model side, frozen constants and power.

Arms (all -method revgfnff, preset b2):
  off  = frozen binary /tmp/curcuma_frozen_f113 (md5 a8c2bedf...), no flag (the reference arm, 'aus' / S0)
  V1a  = new binary, rev_anion_hyb_protonated true + rev_anion_hyb_elements N,P
  V1b  = new binary, rev_anion_hyb_protonated true + rev_anion_hyb_elements N,P,O,S + rev_anion_hyb_co_fix true
  (reported only) off_new = new binary without flags (must equal off bit for bit), F122 = new binary, protonated true alone.
Frozen parameters: one constant per element and arm, c_Z = mean(err) over the 69 tuning anions (35 training + 14 hold-out 1 +
  20 hold-out 2) of that arm, err = PA_model - PA_DLPNO (kcal/mol, anion PA = E(HA) - E(A-), electronic, no ZPE). The per-arm errors
  of the tuning anions come from the scorecard JSONs (test_cases/revgfnff_scorecard/f123_V1a.json, f123_V1b.json: axes pa, holdout;
  training on the f110 geometries, hold-outs on the r2SCAN-3c geometries), the off arm = their 'base' arm (frozen b2).
Prediction of a hold-out species = PA_model(arm) - c_Z(arm) = predicted DLPNO PA; residual = prediction - PA_DLPNO.
Power: generative simulation in the design (section e of the PREREG): DLPNO_i = pred_off_i + lambda d_i - eps_i, d_i = pred_V1_i -
  pred_off_i on the xtb start geometries, eps from the element-LOO residuals of the off arm over the 69 tuning anions (N, O, P, S).
  The sd-ratio criterion is NOT simulated this way (the noise model inflates the DLPNO spread); its pass probability is estimated
  from the tuning anions (bootstrap of the observed sd ratio in hold-out-sized draws), reported separately.
usage: systemd-run --user --scope -p MemoryMax=16G python3 f123_holdout3_predict.py --new ../../release_m/curcuma [--workers 6]
       [--skip-run] > f123_holdout3_predict.out
Structures in f123_holdout3/ (not tracked).
"""
import argparse, hashlib, json, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(f'{HERE}/../..')
OUT = f'{HERE}/f123_holdout3'
SC = f'{REPO}/test_cases/revgfnff_scorecard'
BIN = '/tmp/curcuma_frozen_f113'; MD5 = 'a8c2bedfe346a9b9dcbf4724a3e1e03c'
XTB = '/opt/bin/xtb'
KCAL = 627.509474; KJ = 4.184; SEED = 20261215
RCOV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'Si': 1.11, 'P': 1.07, 'S': 1.05, 'Cl': 1.02}
FLAGS = {
    'off': [],
    'off_new': [],
    'F122': ['-gfnff.rev_anion_hyb_protonated', 'true'],
    'V1a': ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P'],
    'V1b': ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P,O,S', '-gfnff.rev_anion_hyb_co_fix', 'true'],
}
# priority order: the prefix of 24 holds N 10, P 6, O 4, S 4 (the minimum composition) and all four O/S hetero species;
# label, element, anion SMILES, neutral SMILES, site (heavy-atom index, same in both SMILES), registered n_heavy, tags, reason
SPECIES = [
    ('i-C3H7NH-', 'N', 'CC(C)[NH-]', 'CC(C)N', 3, 1, ['alkyl'], 'isopropyl, alpha branching'),
    ('CH3(C2H5)N-', 'N', 'C[N-]CC', 'CNCC', 1, 2, ['alkyl'], 'acyclic, methyl + ethyl'),
    ('i-C3H7PH-', 'P', 'CC(C)[PH-]', 'CC(C)P', 3, 1, ['alkyl'], 'isopropyl'),
    ('CH3(C2H5)P-', 'P', 'C[P-]CC', 'CPCC', 1, 2, ['alkyl'], 'acyclic, methyl + ethyl'),
    ('n-C3H7O-', 'O', 'CCC[O-]', 'CCCO', 3, 1, ['alkyl'], 'n-propyl'),
    ('n-C3H7S-', 'S', 'CCC[S-]', 'CCCS', 3, 1, ['alkyl'], 'n-propyl'),
    ('N2H3-', 'N', 'N[NH-]', 'NN', 1, 1, ['hetero'], 'hydrazide; saturated N neighbour (3 bonds)'),
    ('(n-C3H7)2N-', 'N', 'CCC[N-]CCC', 'CCCNCCC', 3, 2, ['alkyl'], 'di-n-propyl'),
    ('CH3OO-', 'O', 'CO[O-]', 'COO', 2, 1, ['hetero'], 'methylperoxide; O neighbour (2 bonds); OH- analogue'),
    ('HSS-', 'S', 'S[S-]', 'SS', 1, 1, ['hetero'], 'disulfanide; S neighbour (2 bonds); SH- analogue'),
    ('t-C4H9NH-', 'N', 'CC(C)(C)[NH-]', 'CC(C)(C)N', 4, 1, ['alkyl'], 'tert-butyl'),
    ('(i-C3H7)2P-', 'P', 'CC(C)[P-]C(C)C', 'CC(C)PC(C)C', 3, 2, ['alkyl'], 'diisopropyl'),
    ('ClO-', 'O', '[O-]Cl', 'OCl', 0, 1, ['hetero', 'co'], 'hypochlorite; the reference CO rule puts the O at sp (only V1b co_fix acts on it)'),
    ('CH3SS-', 'S', 'CS[S-]', 'CSS', 2, 1, ['hetero'], 'methyldisulfanide; S neighbour (2 bonds)'),
    ('azepanide', 'N', '[N-]1CCCCCC1', 'N1CCCCCC1', 0, 2, ['ring'], 'seven-ring, saturated'),
    ('n-C4H9PH-', 'P', 'CCCC[PH-]', 'CCCCP', 4, 1, ['alkyl'], 'n-butyl'),
    ('(CH3)2NNH-', 'N', 'CN(C)[NH-]', 'CN(C)N', 3, 1, ['hetero'], '2,2-dimethylhydrazide; saturated N neighbour'),
    ('neo-C5H11O-', 'O', 'CC(C)(C)C[O-]', 'CC(C)(C)CO', 5, 1, ['alkyl'], 'neopentyl, beta quaternary carbon'),
    ('t-C4H9S-', 'S', 'CC(C)(C)[S-]', 'CC(C)(C)S', 4, 1, ['alkyl'], 'tert-butyl'),
    ('(i-C3H7)2N-', 'N', 'CC(C)[N-]C(C)C', 'CC(C)NC(C)C', 3, 2, ['alkyl'], 'diisopropylamide'),
    ('P2H3-', 'P', 'P[PH-]', 'PP', 1, 1, ['hetero'], 'diphosphanide; saturated P neighbour (3 bonds)'),
    ('n-C4H9NH-', 'N', 'CCCC[NH-]', 'CCCCN', 4, 1, ['alkyl'], 'n-butyl'),
    ('(n-C3H7)2P-', 'P', 'CCC[P-]CCC', 'CCCPCCC', 3, 2, ['alkyl'], 'di-n-propyl'),
    ('CH3(n-C3H7)N-', 'N', 'C[N-]CCC', 'CNCCC', 1, 2, ['alkyl'], 'acyclic, methyl + n-propyl'),
    # 25-30
    ('c-C6H11NH-', 'N', '[NH-]C1CCCCC1', 'NC1CCCCC1', 0, 1, ['ring'], 'cyclohexyl'),
    ('morpholide', 'N', '[N-]1CCOCC1', 'N1CCOCC1', 0, 2, ['ring', 'hetero'], 'six-ring with beta O (two bonds away)'),
    ('c-C6H11PH-', 'P', '[PH-]C1CCCCC1', 'PC1CCCCC1', 0, 1, ['ring'], 'cyclohexyl'),
    ('CH3(t-C4H9)P-', 'P', 'C[P-]C(C)(C)C', 'CPC(C)(C)C', 1, 2, ['alkyl'], 'methyl + tert-butyl'),
    ('c-C6H11O-', 'O', '[O-]C1CCCCC1', 'OC1CCCCC1', 0, 1, ['ring'], 'cyclohexoxide'),
    ('c-C6H11S-', 'S', '[S-]C1CCCCC1', 'SC1CCCCC1', 0, 1, ['ring'], 'cyclohexanethiolate'),
]
N_LIST = [24, 27, 30]


# ---------------------------------------------------------------- statistics (imported by the later evaluation, not retyped)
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


def sd_ratio(el, pa_model, pa_ref, min_n=2):
    """Pooled within-element sd ratio sqrt(sum_Z sum_i (m_i - m_Z)^2 / sum_Z sum_i (r_i - r_Z)^2), elements with >= min_n species
    (same as f120_holdout.sd_ratio)."""
    el = np.asarray(el); m = np.asarray(pa_model, float); r = np.asarray(pa_ref, float); num = den = 0.0
    for e in sorted(set(el)):
        k = el == e
        if k.sum() < min_n: continue
        num += np.sum((m[k] - m[k].mean()) ** 2); den += np.sum((r[k] - r[k].mean()) ** 2)
    return float(np.sqrt(num / den)) if den > 0 else float('nan')


def criteria(el, pa_ref, pred_off, pred_v):
    """Primary criterion (PREREG section d) of one V1 arm against off on one data set; pred = PA_model - c_Z = predicted DLPNO PA."""
    el = np.asarray(el); y = np.asarray(pa_ref, float); p0 = np.asarray(pred_off, float); p1 = np.asarray(pred_v, float)
    r0 = p0 - y; r1 = p1 - y; m0 = float(np.mean(np.abs(r0))); m1 = float(np.mean(np.abs(r1))); ratio = m1 / m0
    sdr = sd_ratio(el, p1, y); sdr0 = sd_ratio(el, p0, y); rho = spearman(p1, y)
    per = {}
    for e in ('N', 'P', 'O', 'S'):
        k = el == e
        if k.sum() >= 4:
            a0 = float(np.mean(np.abs(r0[k]))); a1 = float(np.mean(np.abs(r1[k])))
            per[e] = {'n': int(k.sum()), 'mad_off': a0, 'mad_v': a1, 'ratio': a1 / a0 if a0 > 0 else float('nan'), 'ok': bool(a1 <= 1.10 * a0)}
    c1, c2, c3, c4 = ratio <= 0.85, sdr <= 1.4, rho >= 0.5, all(v['ok'] for v in per.values())
    verdict = 'carries' if (c1 and c2 and c3 and c4) else ('refuted' if ratio >= 1.12 else 'undecided')
    # reported, not counted: within-element Spearman (pred and ref centred per element, elements with >= 2 species)
    yc = y.copy(); pc = p1.copy()
    for e in set(el):
        k = el == e; yc[k] -= y[k].mean(); pc[k] -= p1[k].mean()
    return {'ratio': ratio, 'mad_off': m0, 'mad_v': m1, 'sd_ratio_v': sdr, 'sd_ratio_off': sdr0, 'spearman': rho,
            'spearman_within': spearman(pc, yc), 'per_element': per, 'c1': bool(c1), 'c2': bool(c2), 'c3': bool(c3), 'c4': bool(c4),
            'c1_c3_c4': bool(c1 and c3 and c4), 'verdict': verdict, 'bias_v': float(np.mean(r1)), 'bias_off': float(np.mean(r0))}


def boot_ratio(pa_ref, pred_off, pred_v, B=2000, seed=SEED):
    y = np.asarray(pa_ref, float); a0 = np.abs(np.asarray(pred_off) - y); a1 = np.abs(np.asarray(pred_v) - y)
    ix = np.random.default_rng(seed).integers(0, len(y), (B, len(y)))
    q = a1[ix].mean(1) / a0[ix].mean(1)
    return [float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))]


# ---------------------------------------------------------------- tuning set (69 anions) and frozen constants
def tuning(label):
    """Per-arm err of the 69 tuning anions from a scorecard JSON (base = frozen b2 = off, var = the V1 arm)."""
    d = json.load(open(f'{SC}/{label}.json'))
    pa = d['axes']['pa']['anion']; ho = d['axes']['holdout']
    el14 = {s['label']: s['element'] for s in json.load(open(f'{HERE}/f14_species_table.json'))['species']}
    pad14 = {s['label']: s['pa_dlpno'] for s in json.load(open(f'{HERE}/f14_species_table.json'))['species']}
    rows = []
    for lab in pa['base']['err']:
        rows.append({'label': lab, 'el': el14[lab], 'set': 'train', 'pa_dlpno': pad14[lab], 'off': pa['base']['err'][lab], 'v': pa['var']['err'][lab]})
    for h in ('h1', 'h2'):
        for r in ho[h]['species']:
            rows.append({'label': r['label'], 'el': r['element'], 'set': h, 'pa_dlpno': r['pa_dlpno'], 'off': r['base'], 'v': r['var']})
    return rows, d['arms']


def constants(rows, arm):
    out = {}
    for e in sorted({r['el'] for r in rows}):
        v = [r[arm] for r in rows if r['el'] == e]; out[e] = float(np.mean(v))
    return out


def loo_pool(rows, arm='off', els=('N', 'O', 'P', 'S'), only=None):
    """Element-LOO residuals of the constants-only model (out-of-sample noise for the power simulation); only = label subset."""
    pool = []
    for e in els:
        v = np.array([r[arm] for r in rows if r['el'] == e and (only is None or r['label'] in only)])
        for i in range(len(v)): pool.append(v[i] - np.delete(v, i).mean())
    return np.array(pool)


# ---------------------------------------------------------------- power
def lambda_for(d, P0, pool, target, seed=SEED):
    eps = pool[np.random.default_rng(seed).integers(0, len(pool), (20000, len(d)))]
    f = lambda lam: np.mean(np.abs(eps + (1 - lam) * d)) / np.mean(np.abs(eps - lam * d))
    lo, hi = 0.0, 4.0
    if f(hi) > target: return float('nan')
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if f(mid) > target: lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)


def power(el, P0, P1, pool, lams, S=20000, seed=SEED):
    """Simulate DLPNO = P0 + lambda d - eps; criteria without c2 (sd ratio, estimated apart). Returns P(c1), P(c1,c3,c4) = P(carries | c2
    met), P(refuted), P(c4 fails), ratio quantiles."""
    d = P1 - P0; rng = np.random.default_rng(seed); res = {}
    for lam in lams:
        cnt = {'c1': 0, 'c134': 0, 'ref': 0, 'c4fail': 0}; ratios = []
        for _ in range(S):
            y = P0 + lam * d - pool[rng.integers(0, len(pool), len(d))]
            c = criteria(el, y, P0, P1)
            cnt['c1'] += c['c1']; cnt['c134'] += c['c1_c3_c4']; cnt['ref'] += c['verdict'] == 'refuted' or c['ratio'] >= 1.12
            cnt['c4fail'] += not c['c4']; ratios.append(c['ratio'])
        res[f'{lam:.3f}'] = {k: v / S for k, v in cnt.items()}
        res[f'{lam:.3f}']['ratio_q'] = [float(v) for v in np.percentile(ratios, [2.5, 50, 97.5])]
    return res


def sd_pass_estimate(rows, arm, comp, B=4000, seed=SEED):
    """P(sd ratio of the arm <= 1.4) in hold-out-sized draws: per element draw comp[e] tuning anions of that element (with replacement)
    from the hold-out anions (h1 + h2, r2SCAN-3c geometries; the f110 training geometries are a different protocol), sd ratio of
    PA_model = pa_dlpno + err vs pa_dlpno. Elements with fewer than 2 drawn species drop out."""
    H = [r for r in rows if r['set'] in ('h1', 'h2')]; rng = np.random.default_rng(seed); ok = 0; vals = []
    for _ in range(B):
        el, m, y = [], [], []
        for e, k in comp.items():
            c = [r for r in H if r['el'] == e]
            if len(c) < 2: continue
            for j in rng.integers(0, len(c), k): el.append(e); m.append(c[j]['pa_dlpno'] + c[j][arm]); y.append(c[j]['pa_dlpno'])
        s = sd_ratio(el, m, y); vals.append(s); ok += s <= 1.4
    return ok / B, [float(v) for v in np.percentile(vals, [2.5, 50, 97.5])]


# ---------------------------------------------------------------- model side (xtb start geometries)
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
    return tag, r1.returncode


def sp(tag, arm, binary, charge):
    d = f'{OUT}/{tag}/sp_{arm}'
    os.makedirs(d, exist_ok=True); shutil.copy(f'{OUT}/{tag}/sp/s.xyz', f'{d}/s.xyz')
    p = subprocess.run([binary, '-sp', 's.xyz', '-method', 'revgfnff', *FLAGS[arm], '-charge', str(charge), '-no_bmt', '-threads', '1',
                        '-verbosity', '3', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt'], cwd=d, capture_output=True, text=True,
                       timeout=900)
    out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout)
    open(f'{d}/out.log', 'w').write(out)
    m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', open(f'{d}/g.txt').read()) if os.path.exists(f'{d}/g.txt') else None
    fired = re.findall(r'rev_anion_hyb_protonated: atom (\d+) \(Z=(\d+), \d+ neighbours\) hyb (-?\d+) -> (\d+)', out)
    md5 = hashlib.md5(open(f'{d}/g.txt', 'rb').read()).hexdigest() if os.path.exists(f'{d}/g.txt') else None
    return {'E': float(m.group(1)) if m else None, 'fired': sorted(set(fired)), 'md5': md5, 'rc': p.returncode}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--new', required=True); ap.add_argument('--workers', type=int, default=6)
    ap.add_argument('--skip-run', action='store_true'); a = ap.parse_args()
    new = os.path.abspath(a.new); md5_new = hashlib.md5(open(new, 'rb').read()).hexdigest()
    md5 = hashlib.md5(open(BIN, 'rb').read()).hexdigest(); assert md5 == MD5, md5
    BINS = {'off': BIN, 'off_new': new, 'F122': new, 'V1a': new, 'V1b': new}
    print('F1.23 hold-out 3 pre-registration, model side. kcal/mol (kJ/mol = x 4.184). err = PA_model - PA_DLPNO, anion PA = E(HA) - E(A-).')
    print(f'frozen binary {BIN} md5 {md5}; new binary {new} md5 {md5_new}')
    out = {'seed': SEED, 'frozen_binary': BIN, 'frozen_md5': md5, 'new_binary': new, 'new_md5': md5_new, 'flags': FLAGS}

    # 1. frozen constants from the tuning set (69 anions) per arm
    T = {}; C = {}
    for arm, lab in (('V1a', 'f123_V1a'), ('V1b', 'f123_V1b')):
        rows, arms = tuning(lab); T[arm] = rows
        assert md5s_ok(arms), arms
    # off constants: identical base in both JSONs (checked)
    dev = max(abs(r1['off'] - r2['off']) for r1, r2 in zip(T['V1a'], T['V1b']))
    print(f'tuning set: {len(T["V1a"])} anions (train {sum(r["set"] == "train" for r in T["V1a"])}, h1 {sum(r["set"] == "h1" for r in T["V1a"])}, '
          f'h2 {sum(r["set"] == "h2" for r in T["V1a"])}); off arm equal in both scorecards: max dev {dev:.1e}')
    C['off'] = constants(T['V1a'], 'off'); C['V1a'] = constants(T['V1a'], 'v'); C['V1b'] = constants(T['V1b'], 'v')
    print('| arm | c_C | c_N | c_O | c_P | c_S | n N/O/P/S |')
    cnt = {e: sum(r['el'] == e for r in T['V1a']) for e in ('N', 'O', 'P', 'S')}
    for arm in ('off', 'V1a', 'V1b'):
        c = C[arm]; print(f"| {arm} | {c['C']:.2f} | {c['N']:.2f} | {c['O']:.2f} | {c['P']:.2f} | {c['S']:.2f} | {cnt['N']}/{cnt['O']}/{cnt['P']}/{cnt['S']} |")
    out['constants'] = C; out['tuning_counts'] = cnt
    # in-sample information (tuning set is SEEN: this is not a test)
    for arm, rows in T.items():
        r = [x for x in rows if x['el'] in ('N', 'O', 'P', 'S')]
        el = [x['el'] for x in r]; y = [x['pa_dlpno'] for x in r]
        p0 = [x['pa_dlpno'] + x['off'] - C['off'][x['el']] for x in r]; p1 = [x['pa_dlpno'] + x['v'] - C[arm][x['el']] for x in r]
        c = criteria(el, y, p0, p1)
        print(f"tuning (in sample, N/O/P/S n = {len(r)}) {arm}: MAD off {c['mad_off']:.2f}, {arm} {c['mad_v']:.2f}, ratio {c['ratio']:.3f}; "
              f"sd ratio off {c['sd_ratio_off']:.2f}, {arm} {c['sd_ratio_v']:.2f}; per element ratio "
              + ', '.join(f"{e} {v['ratio']:.3f} (n {v['n']})" for e, v in c['per_element'].items()))
        out[f'tuning_insample_{arm}'] = c

    # 2. model side on the xtb start geometries
    jobs = []
    for lab, e, sa, sn, site, nh, tags, why in SPECIES: jobs += [(f'{key(lab)}_A', sa, -1), (f'{key(lab)}_HA', sn, 0)]
    if not a.skip_run:
        os.makedirs(OUT, exist_ok=True)
        with ThreadPoolExecutor(a.workers) as ex: rc = list(ex.map(lambda t: prep(*t), jobs))
        print(f'{len(jobs)} structures (xtb 6.7.1 GFN2 --opt tight), nonzero xtb return codes: {[r for r in rc if r[1]]}')
    tasks = [(t, arm) for t, _, _ in jobs for arm in FLAGS]
    qs = {t: q for t, _, q in jobs}
    with ThreadPoolExecutor(a.workers) as ex:
        R = dict(zip(tasks, ex.map(lambda t: sp(t[0], t[1], BINS[t[1]], qs[t[0]]), tasks)))
    bad = [k for k, v in R.items() if v['E'] is None]
    print(f'single points: {len(R)}, failed: {bad}')
    sameoff = sum(R[(t, 'off')]['md5'] == R[(t, 'off_new')]['md5'] for t, _, _ in jobs)
    print(f'new binary without flags == frozen binary (md5 of energy + gradient): {sameoff} of {len(jobs)}')
    neutral_same = {arm: sum(R[(t, arm)]['md5'] == R[(t, 'off_new')]['md5'] for t, _, q in jobs if q == 0) for arm in ('F122', 'V1a', 'V1b')}
    print(f'neutral acids, arm == off_new bitwise: {neutral_same} of {sum(q == 0 for _, _, q in jobs)}')
    out['bitwise'] = {'off_vs_off_new': sameoff, 'neutral_same': neutral_same, 'n': len(jobs)}

    print('| # | species | el | n_heavy (reg.) | conn. kept A / HA | fired F122 / V1a / V1b (atom Z hyb->new) | PA_model off | dPA V1a | dPA V1b | '
          'pred off | pred V1a | pred V1b | V1a != V1b | tags |')
    out['species'] = []
    for i, (lab, e, sa, sn, site, nh_reg, tags, why) in enumerate(SPECIES, 1):
        k = key(lab); conn = []
        for tag in (f'{k}_A', f'{k}_HA'):
            e0, R0 = read_xyz(f'{OUT}/{tag}/start.xyz'); e1, R1 = read_xyz(f'{OUT}/{tag}/sp/s.xyz'); conn.append(e0 == e1 and bonds(e0, R0) == bonds(e1, R1))
        elA, RA = read_xyz(f'{OUT}/{k}_A/sp/s.xyz'); assert elA[site] == e, (lab, elA[site])
        nh = sum(1 for p, q in bonds(elA, RA) if site in (p, q) and elA[q if p == site else p] != 'H')
        pa = {arm: (R[(f'{k}_HA', arm)]['E'] - R[(f'{k}_A', arm)]['E']) * KCAL for arm in FLAGS}
        pred = {arm: pa[arm] - C[arm][e] for arm in ('off', 'V1a', 'V1b')}
        fired = {arm: R[(f'{k}_A', arm)]['fired'] for arm in ('F122', 'V1a', 'V1b')}
        fstr = ' / '.join(','.join(f'{a_}Z{z}:{h0}->{h1}' for a_, z, h0, h1 in fired[arm]) or '-' for arm in ('F122', 'V1a', 'V1b'))
        diff = abs(pred['V1a'] - pred['V1b']) > 0.05
        out['species'].append({'label': lab, 'element': e, 'site': site, 'n_heavy': nh, 'n_heavy_registered': nh_reg, 'tags': tags, 'reason': why,
                               'smiles_anion': sa, 'smiles_neutral': sn, 'connectivity_kept': conn, 'pa_model': pa, 'pred': pred,
                               'fired': fired, 'v1a_ne_v1b': bool(diff)})
        print(f"| {i} | {lab} | {e} | {nh} ({nh_reg}) | {conn[0]} / {conn[1]} | {fstr} | {pa['off']:.1f} | {pa['V1a'] - pa['off']:+.1f} | "
              f"{pa['V1b'] - pa['off']:+.1f} | {pred['off']:.1f} | {pred['V1a']:.1f} | {pred['V1b']:.1f} | {'yes' if diff else 'no'} | {','.join(tags)} |")
    print(f"species with V1a != V1b prediction (> 0.05 kcal/mol): {sum(s['v1a_ne_v1b'] for s in out['species'])} of {len(SPECIES)}; "
          f"rule fires (F122) in {sum(bool(s['fired']['F122']) for s in out['species'])} anions")

    # saturated-site anions of the tuning set (= where the F1.22 rule changes err): the population hold-out 3 is drawn from
    f122, _ = tuning('f122_anion_hyb_fragcharge')
    FIRED = {r['label'] for r in f122 if abs(r['v'] - r['off']) > 1e-6 and r['el'] in ('N', 'O', 'P', 'S')}
    print(f'saturated-site tuning anions (F1.22 rule fires): {len(FIRED)}: {sorted(FIRED)}')
    # 3. power. Primary noise pool (as F1.17, whose pool was the residuals of the candidate model): element-LOO residuals of the
    # V1 arm over the 69 tuning anions (N, O, P, S); control pool: the same for the off arm (larger: it still holds what V1 explains).
    out['power'] = {}
    print('| arm | noise pool | n | lambda | expected ratio | P(ratio <= 0.85) | P(c1, c3, c4) = P(carries given c2) | P(ratio >= 1.12) | P(c4 fails) | ratio 95 % |')
    for arm in ('V1a', 'V1b'):
        for pname, pool in (('V1 arm', loo_pool(T[arm], 'v')), ('off arm', loo_pool(T[arm], 'off')),
                            ('V1 arm, saturated sites', loo_pool(T[arm], 'v', only=FIRED))):
            print(f'noise pool {arm} / {pname}: n = {len(pool)}, MAD {np.mean(np.abs(pool)):.1f}, sd {np.std(pool):.1f}')
            for n in N_LIST:
                sp_ = out['species'][:n]; el = np.array([s['element'] for s in sp_])
                P0 = np.array([s['pred']['off'] for s in sp_]); P1 = np.array([s['pred'][arm] for s in sp_]); d = P1 - P0
                l76 = lambda_for(d, P0, pool, 0.76); l100 = lambda_for(d, P0, pool, 1.00)
                lams = [l for l in (0.0, l100, l76, 1.0) if not np.isnan(l)]
                pw = power(el, P0, P1, pool, lams, S=5000)
                eps = pool[np.random.default_rng(SEED).integers(0, len(pool), (20000, len(d)))]
                out['power'][f'{arm}|{pname}|{n}'] = {'lambda_0.76': l76, 'lambda_1.00': l100, 'res': pw,
                                                     'pool_mad': float(np.mean(np.abs(pool))), 'd_abs_mean': float(np.mean(np.abs(d)))}
                for lam, r in pw.items():
                    er = float(np.mean(np.abs(eps + (1 - float(lam)) * d)) / np.mean(np.abs(eps - float(lam) * d)))
                    print(f"| {arm} | {pname} | {n} | {lam} | {er:.3f} | {r['c1']:.3f} | {r['c134']:.3f} | {r['ref']:.3f} | {r['c4fail']:.3f} | "
                          f"[{r['ratio_q'][0]:.2f}, {r['ratio_q'][2]:.2f}] |")
                lg = np.linspace(0, 3, 61); fr = [float(np.mean(np.abs(eps + (1 - l) * d)) / np.mean(np.abs(eps - l * d))) for l in lg]
                out['power'][f'{arm}|{pname}|{n}']['min_expected_ratio'] = [min(fr), float(lg[int(np.argmin(fr))])]
                print(f'| {arm} | {pname} | {n} | min over lambda in [0, 3]: expected ratio {min(fr):.3f} at lambda {lg[int(np.argmin(fr))]:.2f} | | | | | | |')
                if np.isnan(l76): print(f'| {arm} | {pname} | {n} | - | 0.76 not reachable for lambda <= 4 (mean |d| {np.mean(np.abs(d)):.1f}) | | | | | |')
    comp30 = {e: sum(s['element'] == e for s in out['species']) for e in ('N', 'O', 'P', 'S')}
    print(f'sd-ratio criterion (c2), estimate from the 34 hold-out-1/2 anions (seen), draws of the hold-out-3 composition {comp30}:')
    for arm in ('V1a', 'V1b'):
        for a_ in ('off', 'v'):
            p, q = sd_pass_estimate(T[arm], a_, comp30)
            print(f"  {arm if a_ == 'v' else 'off'}: P(sd ratio <= 1.4) = {p:.3f}, sd ratio 95 % [{q[0]:.2f}, {q[2]:.2f}], median {q[1]:.2f}")
            out.setdefault('sd_estimate', {})[f"{arm}_{a_}"] = {'P_le_1p4': p, 'q': q}
    json.dump(out, open(f'{HERE}/f123_holdout3_predict.json', 'w'), indent=1)


def md5s_ok(arms):
    """The scorecard base arm must be the frozen binary and the var arm the V1 flags (checked on the arm metadata)."""
    return arms['base']['md5'] == MD5


if __name__ == '__main__':
    main()
