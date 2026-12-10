#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 15, 2026, RWP-Q F1.23; AI-generated, machine-run only, not reviewed).
"""F1.23 V1 on the known data (TUNING set: V1 was derived from F1.20, which had seen all of it; nothing here is a hold-out).

Reads the scorecard JSONs test_cases/revgfnff_scorecard/f123_V1a.json, f123_V1b.json, f123_V1b_lit.json and f122_anion_hyb_fragcharge.json
(F1.22 rule = rev_anion_hyb_protonated alone); base = frozen b2 in all of them (checked equal). Per arm and element:
  train  element-LOO MAD of the 35 training anions (constant per element; loo_global of f115_substituent, as the scorecard)
  h1/h2  MAD of err - c_Z per element (c_Z of the arm from 35 resp. 35 + 14 anions, as the scorecard)
  all69  element-LOO MAD over the 69 tuning anions (35 + 14 + 20; the fit set of the hold-out-3 constants)
and the substituent series of the PA axis. kcal/mol (kJ/mol = x 4.184).
usage: python3 f123_tuning.py > f123_tuning.out   (writes f123_tuning.json)
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SC = os.path.normpath(f'{HERE}/../revgfnff_scorecard')
sys.path.insert(0, HERE)
ARMS = {'F122': 'f122_anion_hyb_fragcharge', 'V1a': 'f123_V1a', 'V1b': 'f123_V1b', 'V1b_lit': 'f123_V1b_lit'}
EL = ('C', 'N', 'O', 'P', 'S')


def loo_el(rows, key):
    out = {}
    for e in EL:
        v = np.array([r[key] for r in rows if r['el'] == e])
        if len(v) < 2: continue
        out[e] = (float(np.mean([abs(v[i] - np.delete(v, i).mean()) for i in range(len(v))])), len(v))
    allr = [x for e in out for x in [out[e][0] * out[e][1]]]
    out['all'] = (sum(allr) / sum(out[e][1] for e in out), sum(out[e][1] for e in out))
    return out


def main():
    el14 = {s['label']: s['element'] for s in json.load(open(f'{HERE}/f14_species_table.json'))['species']}
    res = {}; base_ref = None
    print('F1.23 tuning-set summary (seen data; V1 derived from F1.20 on these anions). kcal/mol.')
    for arm, lab in ARMS.items():
        d = json.load(open(f'{SC}/{lab}.json')); pa = d['axes']['pa']['anion']; ho = d['axes']['holdout']
        rows = [{'label': l, 'el': el14[l], 'set': 'train', 'off': pa['base']['err'][l], 'v': pa['var']['err'][l]} for l in pa['base']['err']]
        for h in ('h1', 'h2'):
            rows += [{'label': r['label'], 'el': r['element'], 'set': h, 'off': r['base'], 'v': r['var']} for r in ho[h]['species']]
        b = [r['off'] for r in rows]
        if base_ref is None: base_ref = b
        assert max(abs(x - y) for x, y in zip(b, base_ref)) < 1e-9, arm
        tr = [r for r in rows if r['set'] == 'train']
        o = {'train_loo': {'off': loo_el(tr, 'off'), 'v': loo_el(tr, 'v')}, 'all69_loo': {'off': loo_el(rows, 'off'), 'v': loo_el(rows, 'v')},
             'scorecard': {'loo': [pa['base']['loo'], pa['var']['loo']], 'sd': [pa['base']['sd'], pa['var']['sd']],
                           'h1': [ho['h1']['mad']['base'], ho['h1']['mad']['var'], ho['h1']['ratio'], ho['h1']['sd']['var']],
                           'h2': [ho['h2']['mad']['base'], ho['h2']['mad']['var'], ho['h2']['ratio'], ho['h2']['sd']['var']],
                           'series_N': pa['var']['series_N'], 'series_O': pa['var']['series_O']}}
        for h in ('h1', 'h2'):
            cz = ho[h]['c_Z']; per = {}
            for e in EL:
                s = [r for r in ho[h]['species'] if r['element'] == e]
                if s: per[e] = (float(np.mean([abs(r['base'] - cz['base'][e]) for r in s])), float(np.mean([abs(r['var'] - cz['var'][e]) for r in s])), len(s))
            o[f'{h}_per_element'] = per
        o['changed'] = {r['label']: r['v'] - r['off'] for r in rows if abs(r['v'] - r['off']) > 1e-6}
        res[arm] = o
    print('| arm | LOO 35 (ratio) | sd 35 | HO1 MAD (ratio, sd) | HO2 MAD (ratio, sd) | N series gap | O series gap |')
    for arm, o in res.items():
        s = o['scorecard']
        print(f"| {arm} | {s['loo'][1]:.2f} ({s['loo'][1] / s['loo'][0]:.3f}) | {s['sd'][1]:.2f} | {s['h1'][1]:.2f} ({s['h1'][2]:.3f}, {s['h1'][3]:.2f}) | "
              f"{s['h2'][1]:.2f} ({s['h2'][2]:.3f}, {s['h2'][3]:.2f}) | {s['series_N']['gap']:.1f} | {s['series_O']['gap']:.1f} |")
    s = res['V1a']['scorecard']
    print(f"| off (b2) | {s['loo'][0]:.2f} | {s['sd'][0]:.2f} | {s['h1'][0]:.2f} | {s['h2'][0]:.2f} | 114.7 | 42.6 |")
    print('per element, element-LOO MAD off -> arm (n): training 35 | all 69')
    for e in EL + ('all',):
        line = f'  {e:3s}'
        for arm, o in res.items():
            a, b = o['train_loo']['off'].get(e), o['train_loo']['v'].get(e); c, dd = o['all69_loo']['off'].get(e), o['all69_loo']['v'].get(e)
            line += f" | {arm}: {a[0]:.1f}->{b[0]:.1f} ({a[1]}) ; {c[0]:.1f}->{dd[0]:.1f} ({c[1]})" if a and c else f' | {arm}: -'
        print(line)
    print('per element hold-outs, MAD off -> arm (n):')
    for h in ('h1', 'h2'):
        for arm, o in res.items():
            print(f'  {h} {arm}: ' + ', '.join(f"{e} {v[0]:.1f}->{v[1]:.1f} ({v[2]})" for e, v in o[f'{h}_per_element'].items()))
    print('changed tuning anions, arm - off err (selected): ' + '; '.join(
        f"{arm}: " + ', '.join(f'{k} {v:+.1f}' for k, v in o['changed'].items() if k in ('OH-', 'SH-', 'CH3O-', 'CH3S-', 'HOO-', 'CH3-', '(CH3)2N-'))
        for arm, o in res.items()))
    json.dump(res, open(f'{HERE}/f123_tuning.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
