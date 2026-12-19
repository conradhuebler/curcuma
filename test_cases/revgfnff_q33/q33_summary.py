#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q33; AI-generated). Criteria C1-C3 of PREREG.md from q33_results.json.
import json, statistics
from q33_lib import HERE
R = json.load(open(HERE + '/q33_results.json'))
med = statistics.median
for rule, res in R.items():
    print(f'### rule {rule}')
    for form, o in res.items():
        tr = o['train_rows']; pa = o['paths']
        b2_tr = med(abs(r['b2'] - r['ref']) for r in tr); loo = med(r['loo_abs'] for r in tr); ins = med(abs(r['fit'] - r['ref']) for r in tr)
        b2_p = med(abs(r['b2'] - r['ref']) for r in pa); fit_p = med(abs(r['fit'] - r['ref']) for r in pa)
        line = (f'{form} par {{{", ".join(f"{k}: {v:.3f}" for k, v in o["par"].items())}}} | C2 fragments n={len(tr)} median|e| b2 {b2_tr:.1f} '
                f'-> in-sample {ins:.1f}, LOO {loo:.1f} ({100 * (loo / b2_tr - 1):+.0f} %) | C1 paths n={len(pa)} b2 {b2_p:.1f} -> {fit_p:.1f} ({100 * (fit_p / b2_p - 1):+.0f} %)')
        if form == 'V1':
            v0_tr = med(abs(r['V0'] - r['ref']) for r in tr); v0_p = med(abs(r['V0'] - r['ref']) for r in pa)
            line += f' || V0: fragments {v0_tr:.1f} ({100 * (v0_tr / b2_tr - 1):+.0f} %), paths {v0_p:.1f} ({100 * (v0_p / b2_p - 1):+.0f} %)'
        print(line)
        for s, v in o['sets'].items():
            t = f'   {s:7s} n={v["n"]:3d} touched {v["n_touched"]:3d} (S>0: {v["n_stretched"]}) MAD b2 {v["b2_mad"]:.2f} -> {form} {v["fit"][1]:.2f} ({v["fit"][1] - v["b2_mad"]:+.2f})'
            if v['V0']: t += f'; V0 {v["V0"][1]:.2f} ({v["V0"][1] - v["b2_mad"]:+.2f})'
            if s in o['loso']: t += f'; LOSO {o["loso"][s]["mad"]:.2f} ({o["loso"][s]["mad"] - v["b2_mad"]:+.2f})'
            print(t)
