#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q16; AI-generated, machine-run only, not reviewed).
"""Q16 curve evaluation with the Q15 metric (imported from ../revgfnff_q15/q15_eval.py, not retyped): rise = E(1.25) - min E(f <= 1.25),
ratio to DLPNO, band 1/1.5 .. 1.5, failure 'inherited' if plain gfnff fails the same species in the same direction (Q15 rule), else 'new'.
usage: python3 q16_curves_eval.py --arms a,b [--json q16_curves.json]"""
import argparse, importlib.util, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('q15e', f'{HERE}/../revgfnff_q15/q15_eval.py'); Q = importlib.util.module_from_spec(_s); _s.loader.exec_module(Q)
NEUTRAL = ['ch3nh2', 'me2nh', 'ch3oh', 'ch3sh', 'ch3ph2', 'n2h4', 'vinylamine']
ANION = ['ch3nh_m', 'me2n_m', 'ch3ph_m', 'ch3o_m', 'ch3s_m', 'n2h3_m', 'vinylamide_m']


def evaluate(d, arms):
    ref = json.load(open(f'{HERE}/../revgfnff_q15/q15_ref.json'))['species']; out = {}
    for sp in Q.ORDER:
        R = ref[sp]; m = {'DLPNO': Q.metrics(R['E'], R['re'])}
        for arm in ['gfnff'] + arms:
            r = d.get(sp, {}).get(arm)
            if r and None not in r['E']: m[arm] = Q.metrics(r['E'], R['re'])
        rr = m['DLPNO']['rise']
        for k, v in m.items():
            if k == 'DLPNO': continue
            v['ratio'] = v['rise'] / rr; v['ok'] = bool(1 / 1.5 <= v['ratio'] <= 1.5)
        g = m.get('gfnff')
        for k, v in m.items():
            if k == 'DLPNO' or v['ok']: continue
            dd = 'high' if v['ratio'] > 1.5 else 'low'
            gd = None if g is None or g['ok'] else ('high' if g['ratio'] > 1.5 else 'low')
            v['fail'] = 'inherited' if gd == dd else 'new'
        out[sp] = m
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--arms', required=True); ap.add_argument('--json', default='q16_curves.json'); a = ap.parse_args()
    arms = a.arms.split(','); d = json.load(open(f'{HERE}/{a.json}')); out = evaluate(d, arms); P = print
    P('rise to 1.25 Re (kcal/mol) and ratio to DLPNO; ok = factor-1.5 band; i = inherited failure (gfnff fails same way), N = new failure; n = 1 curve per cell')
    P(f'{"species":13s} {"DLPNO":>6s} ' + ' '.join(f'{x:>17s}' for x in ['gfnff'] + arms))
    for grp, name in ((NEUTRAL, 'neutral'), (ANION, 'anion')):
        P(f'-- {name}')
        for sp in grp:
            m = out[sp]
            cells = []
            for x in ['gfnff'] + arms:
                v = m.get(x)
                if v is None: cells.append(f'{"-":>17s}'); continue
                tag = 'ok' if v['ok'] else ('i' if v['fail'] == 'inherited' else 'N')
                cells.append(f'{v["rise"]:7.1f} {v["ratio"]:5.2f} {tag:>3s}')
            P(f'{sp:13s} {m["DLPNO"]["rise"]:6.1f} ' + ' '.join(cells))
    P('\nsummary: neutral in band (of 7) strict / no new failure; anion in band (of 7); median |ln ratio| neutral')
    for x in ['gfnff'] + arms:
        nn = [out[sp][x] for sp in NEUTRAL if x in out[sp]]; aa = [out[sp][x] for sp in ANION if x in out[sp]]
        P(f'  {x:24s} neutral {sum(v["ok"] for v in nn)}/{len(nn)} (new {sum(1 for v in nn if not v["ok"] and v["fail"] == "new")})  '
          f'anion {sum(v["ok"] for v in aa)}/{len(aa)} (new {sum(1 for v in aa if not v["ok"] and v["fail"] == "new")})  '
          f'median|ln r| neutral {np.median([abs(np.log(v["ratio"])) for v in nn if v["ratio"] > 0]):.3f}')
    P('\nshape: E(1.25) - E(1.15) (kcal/mol; negative = turnover) and E(1.60) - min')
    for sp in Q.ORDER:
        ref = json.load(open(f'{HERE}/../revgfnff_q15/q15_ref.json'))['species'][sp]
        line = f'{sp:13s} DLPNO {(ref["E"][7] - ref["E"][5]) * Q.K:5.1f}/{out[sp]["DLPNO"]["e160"]:5.1f} '
        for x in arms:
            r = d.get(sp, {}).get(x)
            if r and None not in r['E']: line += f' {x} {(r["E"][7] - r["E"][5]) * Q.K:5.1f}/{out[sp][x]["e160"]:5.1f}'
        P(line)
    json.dump({sp: {k: {kk: vv for kk, vv in v.items() if kk != 'shift'} for k, v in m.items()} for sp, m in out.items()},
              open(f'{HERE}/{os.path.splitext(a.json)[0]}_eval.json', 'w'), indent=0)


if __name__ == '__main__':
    main()
