#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 14, 2026, RWP-Q F1.20; AI-generated, machine-run only, not reviewed).
"""F1.20 out-of-sample check (criterion B) of -gfnff.rev_anion_hyb_protonated on hold-out 1 (F1.15, 14 anions) and, when its
references exist, hold-out 2 (F1.17, 20 O/N/S/P anions). Model side: new binary, -method revgfnff, switch off and on, on the
r2SCAN-3c geometries of the ORCA jobs (H11/H11b resp. H12/H12b, exclusion rules of f115_holdout_eval / f117_holdout2_eval
reused by importing their functions, not retyped); err = PA_model - PA_DLPNO, kcal/mol.
Rules fixed BEFORE the first evaluation (no parameter is fitted on a hold-out):
 H1 hold-out 1: prediction per arm = c_Z of that arm on the 35 training anions (on: f120_eval.json c_Z_on_35; off: the frozen S0
    of f115_substituent.json, i.e. c_Z_frozen_35). Hold-out 2: c_Z of that arm on the 49 anions (35 training + 14 hold-out 1),
    as S0_49 of the F1.17 pre-registration.
 H2 criterion (same as (A) of the task): MAD_on / MAD_off <= 0.85 AND sd ratio (pooled within element, elements with >= 2
    species, PA_model vs PA_DLPNO) of the on arm <= 1.4. Bootstrap 95 % of the MAD ratio, 2000 draws, seed 20261214, reported.
 H3 off arm must reproduce the frozen evaluation (hold-out 1: err of f115_holdout_eval.json to 1e-7 kcal/mol); otherwise abort.
 H4 hold-out 2 runs only when f117_holdout2_eval.json exists (the ORCA references and their evaluation are another agent's task);
    otherwise this script prints 'hold-out 2: references not available' and stops after hold-out 1.
usage: python3 f120_holdout.py --new BIN [--workers 4] > f120_holdout.out   (writes f120_holdout.json; runs in f120_sp/holdout/)
"""
import argparse, hashlib, importlib.util, json, os, re, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca'
KCAL = 627.509474; KJ = 4.184; SEED = 20261214
RUNS = f'{HERE}/f120_sp/holdout'
FLAG = '-gfnff.rev_anion_hyb_protonated'


def jobres(jid):
    p = f'{Q0}/jobs/{jid}/result.json'
    return json.load(open(p)) if os.path.exists(p) else None


def chosen(prefix, k, suf):
    b = f'{prefix}b_{k}_{suf}'
    return b if jobres(b) is not None else f'{prefix}_{k}_{suf}'


def run(binary, tag, geo, charge, on):
    d = f'{RUNS}/{tag}_{"on" if on else "off"}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(d)
    open(f'{d}/s.xyz', 'w').write(f'{len(geo)}\n{tag} r2SCAN-3c\n' + ''.join(f'{g[0]} {g[1]:.10f} {g[2]:.10f} {g[3]:.10f}\n' for g in geo))
    p = subprocess.run([binary, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '1',
                        '-gfnff.cache_topology', 'false', FLAG, 'true' if on else 'false'], cwd=d, capture_output=True, text=True, timeout=900)
    m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', re.sub(r'\x1b\[[0-9;]*m', '', p.stdout))
    return float(m.group(1)) if m else None


def sd_ratio(el, pam, pad):
    ss = lambda v: sum(((v[el == e] - v[el == e].mean()) ** 2).sum() for e in set(el) if np.sum(el == e) >= 2)
    return float(np.sqrt(ss(pam) / ss(pad)))


def evaluate(name, ev, cz, P):
    """ev: list of dicts label, element, err_off, err_on, pa_dlpno; cz: {'off': {Z: c}, 'on': {Z: c}}."""
    el = np.array([r['element'] for r in ev]); pad = np.array([r['pa_dlpno'] for r in ev])
    res = {a: np.array([r[f'err_{a}'] - cz[a][r['element']] for r in ev]) for a in ('off', 'on')}
    mad = {a: float(np.mean(np.abs(res[a]))) for a in res}; ratio = mad['on'] / mad['off']
    sd = {a: sd_ratio(el, pad + np.array([r[f'err_{a}'] for r in ev]), pad) for a in res}
    rng = np.random.default_rng(SEED); bt = []
    for _ in range(2000):
        ix = rng.integers(0, len(ev), len(ev)); bt.append(np.mean(np.abs(res['on'][ix])) / np.mean(np.abs(res['off'][ix])))
    ci = [float(np.percentile(bt, 2.5)), float(np.percentile(bt, 97.5))]
    ok = ratio <= 0.85 and sd['on'] <= 1.4
    P(f'\n{name}: n = {len(ev)} anions (kcal/mol; kJ/mol = x 4.184)')
    P('| species | el | err off | err on | change | res off | res on |')
    for k, r in enumerate(ev):
        P(f"| {r['label']} | {r['element']} | {r['err_off']:+.1f} | {r['err_on']:+.1f} | {r['err_on'] - r['err_off']:+.1f} | {res['off'][k]:+.1f} | {res['on'][k]:+.1f} |")
    P(f"MAD off {mad['off']:.2f} ({mad['off'] * KJ:.0f} kJ/mol), on {mad['on']:.2f} ({mad['on'] * KJ:.0f}); ratio {ratio:.3f} [bootstrap 95 % {ci[0]:.3f}, {ci[1]:.3f}]; "
      f"sd ratio off {sd['off']:.2f}, on {sd['on']:.2f}; criterion (ratio <= 0.85 and sd <= 1.4): {'PASSED' if ok else 'FAILED'}")
    n_changed = sum(abs(r['err_on'] - r['err_off']) > 1e-6 for r in ev)
    P(f'species whose PA changes with the switch: {n_changed} of {len(ev)}')
    return {'n': len(ev), 'mad': mad, 'ratio': ratio, 'ratio_ci95': ci, 'sd': sd, 'passed': bool(ok), 'n_changed': int(n_changed),
            'species': [{k: v for k, v in r.items()} for r in ev]}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--new', required=True); ap.add_argument('--workers', type=int, default=4); a = ap.parse_args()
    binary = os.path.abspath(a.new); md5 = hashlib.md5(open(binary, 'rb').read()).hexdigest()
    os.makedirs(RUNS, exist_ok=True); out = {'binary': binary, 'md5': md5, 'rules': __doc__}; lines = []; P = lambda s: (lines.append(s), print(s, flush=True))
    P(f'F1.20 hold-outs, binary {binary} md5 {md5}')
    tr = json.load(open(f'{HERE}/f120_eval.json'))['A']
    # ---------------- hold-out 1
    h1 = json.load(open(f'{HERE}/f115_holdout_eval.json'))
    todo, recs = [], []
    for r in h1['species']:
        if r['excluded']: continue
        k = r['key']; g = {s: jobres(chosen('H11', k, s))['geometry'] for s in ('A', 'HA')}
        recs.append(r); todo += [(f'h1_{k}_{s}', g[s], -1 if s == 'A' else 0, on) for s in ('A', 'HA') for on in (False, True)]
    with ThreadPoolExecutor(a.workers) as ex: E = dict(zip([t[0] + str(t[3]) for t in todo], ex.map(lambda t: run(binary, *t), todo)))
    ev = []
    for r in recs:
        k = r['key']; e = {on: (E[f'h1_{k}_HA{on}'] - E[f'h1_{k}_A{on}']) * KCAL - r['pa_dlpno'] for on in (False, True)}
        assert abs(e[False] - r['err']) < 1e-7, (r['label'], e[False], r['err'])   # H3
        ev.append({'label': r['label'], 'element': r['element'], 'err_off': e[False], 'err_on': e[True], 'pa_dlpno': r['pa_dlpno']})
    P('hold-out 1: off arm reproduces f115_holdout_eval err to 1e-7 kcal/mol (n = 14)')
    out['holdout1'] = evaluate('hold-out 1 (F1.15), c_Z from the 35 training anions per arm', ev,
                               {'off': tr['c_Z_frozen_35'], 'on': tr['c_Z_on_35']}, P)
    # ---------------- hold-out 2
    if not os.path.exists(f'{HERE}/f117_holdout2_eval.json'):
        P('\nhold-out 2: references not available (f117_holdout2_eval.json missing); run this script again once it exists')
        out['holdout2'] = None
    else:
        spec = importlib.util.spec_from_file_location('f117p', f'{HERE}/f117_holdout2_predict.py'); PP = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(PP)
        h2 = json.load(open(f'{HERE}/f117_holdout2_eval.json'))
        todo, recs2 = [], []
        for r in h2['species']:
            if r['excluded']: continue
            k = r['key']; g = {s: jobres(chosen('H12', k, s))['geometry'] for s in ('A', 'HA')}
            recs2.append(r); todo += [(f'h2_{k}_{s}', g[s], -1 if s == 'A' else 0, on) for s in ('A', 'HA') for on in (False, True)]
        with ThreadPoolExecutor(a.workers) as ex: E2 = dict(zip([t[0] + str(t[3]) for t in todo], ex.map(lambda t: run(binary, *t), todo)))
        ev2 = []
        for r in recs2:
            k = r['key']; e = {on: (E2[f'h2_{k}_HA{on}'] - E2[f'h2_{k}_A{on}']) * KCAL - r['pa_dlpno'] for on in (False, True)}
            if abs(e[False] - r['err']) > 1e-7: P(f"  WARNING off arm differs from f117_holdout2_eval for {r['label']}: {e[False]:.8f} vs {r['err']:.8f}")
            ev2.append({'label': r['label'], 'element': r['element'], 'err_off': e[False], 'err_on': e[True], 'pa_dlpno': r['pa_dlpno']})
        # c_Z on 49 anions per arm (H1): 35 training (f120_eval) + 14 hold-out 1 (this run)
        cz = {}
        for arm in ('off', 'on'):
            ys = {}
            for lab, v in tr['err'].items():
                el = next(s['element'] for s in json.load(open(f'{HERE}/f14_species_table.json'))['species'] if s['label'] == lab)
                ys.setdefault(el, []).append(v['frozen' if arm == 'off' else 'on'])
            for r in ev: ys.setdefault(r['element'], []).append(r[f'err_{arm}'])
            cz[arm] = {e: float(np.mean(v)) for e, v in ys.items()}
        out['holdout2'] = evaluate('hold-out 2 (F1.17), c_Z from 49 anions per arm', ev2, cz, P)
        out['holdout2']['c_Z_49'] = cz
    json.dump(out, open(f'{HERE}/f120_holdout.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
