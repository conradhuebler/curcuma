#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q15 part 1; AI-generated, machine-run only, not reviewed).
"""Q15 part 1 evaluation, metrics and criterion exactly as pre-registered in docs/REV_GFNFF_Q15_QUALITY_AND_BOND_KEEP_2026-12-21.md (section 0):
M1 rise = E(1.25) - min E(f <= 1.25); M2 f_infl (largest dE/dr, central differences + parabola) and E(1.60) - min E; M3 RMS after shifting
both curves to their own minimum (all 15 frames / f <= 1.25); M4 rise(arm)/rise(DLPNO), V1a ratio rise(B0+V1a)/rise(B0) vs rise(DLPNO)/rise(B0).
Acceptable: 1/1.5 <= rise/rise_DLPNO <= 1.5; a failure is 'inherited' if gfnff fails the same species in the same direction, else 'new'.
React arms use mode 'fwd' (counted). usage: python3 q15_eval.py [--models q15_models.json] > q15_eval.out   (writes q15_eval.json)"""
import argparse, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K = 627.5094740631
F = np.round(np.arange(0.90, 1.6001, 0.05), 2)
I125 = int(np.argmin(np.abs(F - 1.25)))
I115 = int(np.argmin(np.abs(F - 1.15)))   # post hoc (added after the first look at the data): last frame before the GFN-FF topology cut of S-C/P-C
ORDER = ['ch3nh_m', 'ch3nh2', 'ch3ph_m', 'ch3ph2', 'ch3o_m', 'ch3oh', 'ch3s_m', 'ch3sh', 'me2n_m', 'me2nh', 'n2h3_m', 'n2h4', 'vinylamide_m', 'vinylamine']
ARMS = ['gfn2', 'gfnff', 'b2', 'b2_V1a', 'b2_V1k', 'B0', 'B0_V1a', 'B0_V1a_S', 'B0_V1k', 'B0_V1k_S']


def metrics(E, re_):
    E = np.array(E) * K; e0 = E[:I125 + 1].min(); r = F * re_
    g = np.diff(E) / np.diff(r); rm = 0.5 * (r[1:] + r[:-1]); k = int(np.argmax(g))
    if 0 < k < len(g) - 1:
        y0, y1, y2 = g[k - 1], g[k], g[k + 1]; den = y0 - 2 * y1 + y2; dx = 0.5 * (y0 - y2) / den if den != 0 else 0.0
        rinf = rm[k] + dx * (rm[1] - rm[0])
    else:
        rinf = rm[k]
    return {'rise': float(E[I125] - e0), 'rise115': float(E[I115] - E[:I115 + 1].min()), 'f_infl': float(rinf / re_), 'e160': float(E[-1] - e0), 'fmin': float(F[int(np.argmin(E))]),
            'shift': (E - E.min()).tolist()}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--models', default='q15_models.json'); a = ap.parse_args()
    ref = json.load(open(f'{HERE}/q15_ref.json')); mod = json.load(open(f'{HERE}/{a.models}'))
    out = {}; P = print
    P('Q15 part 1, rigid stretch, gas phase; kcal/mol; rise = E(1.25 Re) - min E(f <= 1.25); n = 1 curve per cell; react arms carried fwd')
    for sp in ORDER:
        R = ref['species'][sp]; re_ = R['re']
        if any(e is None for e in R['E']): P(sp, 'reference incomplete'); continue
        m = {'DLPNO': metrics(R['E'], re_)}; t1 = max(t for t in R['T1'] if t is not None) if any(R['T1']) else None
        m['DLPNO']['T1max'] = t1; m['DLPNO']['T1_flag'] = [float(F[k]) for k, t in enumerate(R['T1']) if t is not None and t > 0.03]
        for arm in ARMS:
            for mode in ('fwd', 'fresh'):
                r = mod.get(sp, {}).get(f'{arm}|{mode}')
                if r and None not in r['E']:
                    key = arm if (mode == 'fwd' or arm in ('gfn2', 'gfnff', 'b2', 'b2_V1a', 'b2_V1k')) else f'{arm}|fresh'
                    m[key] = metrics(r['E'], re_)
        ref_rise = m['DLPNO']['rise']; ref_sh = np.array(m['DLPNO']['shift'])
        for k, v in m.items():
            if k == 'DLPNO': continue
            v['ratio'] = v['rise'] / ref_rise; sh = np.array(v['shift']); v['ratio115'] = v['rise115'] / m['DLPNO']['rise115']
            v['rms_all'] = float(np.sqrt(np.mean((sh - ref_sh) ** 2))); v['rms_125'] = float(np.sqrt(np.mean((sh[:I125 + 1] - ref_sh[:I125 + 1]) ** 2)))
            v['ok'] = bool(1 / 1.5 <= v['ratio'] <= 1.5)
        g = m.get('gfnff')
        for k, v in m.items():
            if k == 'DLPNO' or v['ok']: continue
            d = 'high' if v['ratio'] > 1.5 else 'low'
            gd = None if g is None or g['ok'] else ('high' if g['ratio'] > 1.5 else 'low')
            v['fail'] = 'inherited' if gd == d else 'new'
        out[sp] = {'re': re_, 'charge': R['charge'], 'bond': R['sym_i'] + '-' + R['sym_j'], 'm': m}
        P(f'\n{sp} ({R["sym_i"]}-{R["sym_j"]}, Re {re_:.4f} A, q {R["charge"]:+d}); DLPNO rise {ref_rise:.2f}, f_infl {m["DLPNO"]["f_infl"]:.3f}, '
          f'E(1.60) {m["DLPNO"]["e160"]:.2f}, f_min {m["DLPNO"]["fmin"]:.2f}, T1 max {t1}, T1 > 0.03 at f {m["DLPNO"]["T1_flag"]}')
        P(f'  {"arm":15s} {"rise":>7s} {"ratio":>6s} {"f_infl":>6s} {"E1.60":>7s} {"fmin":>5s} {"rms":>6s} {"rms125":>6s} verdict')
        for k, v in m.items():
            if k == 'DLPNO': continue
            P(f'  {k:15s} {v["rise"]:7.2f} {v["ratio"]:6.3f} {v["f_infl"]:6.3f} {v["e160"]:7.2f} {v["fmin"]:5.2f} {v["rms_all"]:6.2f} {v["rms_125"]:6.2f} '
              f'{"ok" if v["ok"] else v.get("fail")}  [post hoc r115 {v["ratio115"]:.3f}]')
    # summaries
    P('\nSummary per arm (counted modes): n acceptable / n species; new failures; median |ln(rise/rise_DLPNO)|')
    summ = {}
    for arm in ARMS:
        cells = [(sp, out[sp]['m'][arm]) for sp in out if arm in out[sp]['m']]
        if not cells: continue
        new = [sp for sp, v in cells if not v['ok'] and v.get('fail') == 'new']
        lr = [abs(np.log(v['ratio'])) for _, v in cells if v['ratio'] > 0]
        summ[arm] = {'n': len(cells), 'ok': sum(v['ok'] for _, v in cells), 'new': new, 'median_abs_ln': float(np.median(lr)) if lr else None,
                     'n_neg_rise': sum(1 for _, v in cells if v['ratio'] <= 0)}
        P(f'  {arm:10s} {summ[arm]["ok"]:2d}/{len(cells):2d}  new: {",".join(new) or "-"}  median|ln r| {summ[arm]["median_abs_ln"]:.3f}'
          + (f'  (rise <= 0 in {summ[arm]["n_neg_rise"]})' if summ[arm]['n_neg_rise'] else ''))
    P('\nPOST HOC (not pre-registered): rise to f = 1.15 (below every topology cut), ratio to DLPNO; n acceptable within factor 1.5 per arm')
    for arm in ARMS:
        cells = [(sp, out[sp]['m'][arm]) for sp in out if arm in out[sp]['m']]
        ok = [sp for sp, v in cells if 1 / 1.5 <= v['ratio115'] <= 1.5]
        P(f'  {arm:10s} {len(ok):2d}/{len(cells):2d}  median ratio115 {np.median([v["ratio115"] for _, v in cells]):.3f}  out: ' + ','.join(f'{sp}({v["ratio115"]:.2f})' for sp, v in cells if sp not in ok))
    P('\nV1a and V1k effect on the rise: q = rise(B0+V)/rise(B0) against q_ref = rise(DLPNO)/rise(B0) (what B0 would need); static the same with b2')
    P(f'  {"species":13s} {"q_ref":>6s} {"V1a":>6s} {"V1k":>6s} {"V1a_S":>6s} {"V1k_S":>6s} | {"b2ref":>6s} {"b2V1a":>6s} {"b2V1k":>6s}')
    eff = {}
    for sp in out:
        m = out[sp]['m']
        if 'B0' not in m: continue
        b = m['B0']['rise']; bs = m['b2']['rise']
        e = {'q_ref': m['DLPNO']['rise'] / b, **{k: m[f'B0_{k}']['rise'] / b for k in ('V1a', 'V1k', 'V1a_S', 'V1k_S') if f'B0_{k}' in m},
             'b2_q_ref': m['DLPNO']['rise'] / bs, 'b2_V1a': m['b2_V1a']['rise'] / bs, 'b2_V1k': m['b2_V1k']['rise'] / bs}
        eff[sp] = e
        P(f'  {sp:13s} {e["q_ref"]:6.3f} {e.get("V1a", float("nan")):6.3f} {e.get("V1k", float("nan")):6.3f} {e.get("V1a_S", float("nan")):6.3f} '
          f'{e.get("V1k_S", float("nan")):6.3f} | {e["b2_q_ref"]:6.3f} {e["b2_V1a"]:6.3f} {e["b2_V1k"]:6.3f}')
    P('\nAnion/neutral rise ratio (softness of the anion bond relative to its acid):')
    pairs = [('ch3nh_m', 'ch3nh2'), ('ch3ph_m', 'ch3ph2'), ('ch3o_m', 'ch3oh'), ('ch3s_m', 'ch3sh'), ('me2n_m', 'me2nh'), ('n2h3_m', 'n2h4'), ('vinylamide_m', 'vinylamine')]
    an = {}
    for a_, n_ in pairs:
        if a_ not in out or n_ not in out: continue
        an[a_] = {k: out[a_]['m'][k]['rise'] / out[n_]['m'][k]['rise'] for k in ['DLPNO'] + ARMS if k in out[a_]['m'] and k in out[n_]['m']}
        P(f'  {a_:13s} ' + ' '.join(f'{k} {v:.3f}' for k, v in an[a_].items()))
    P('\nGFN2-DLPNO scatter vs V1a: |ln(rise/rise_DLPNO)| per anion where V1a fires (static b2_V1a, react B0_V1a), and GFN2')
    for sp in ('ch3nh_m', 'ch3ph_m', 'me2n_m', 'n2h3_m'):
        if sp not in out: continue
        m = out[sp]['m']
        P(f'  {sp:13s} GFN2 {abs(np.log(m["gfn2"]["ratio"])):.3f}  b2 {abs(np.log(m["b2"]["ratio"])):.3f}  b2_V1a {abs(np.log(m["b2_V1a"]["ratio"])):.3f}  '
          f'B0 {abs(np.log(m["B0"]["ratio"])):.3f}  B0_V1a {abs(np.log(m["B0_V1a"]["ratio"])):.3f}  B0_V1k {abs(np.log(m["B0_V1k"]["ratio"])):.3f}  gfnff {abs(np.log(m["gfnff"]["ratio"])):.3f}')
    json.dump({'species': out, 'summary': summ, 'effect': eff, 'anion_neutral': an}, open(f'{HERE}/q15_eval.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
