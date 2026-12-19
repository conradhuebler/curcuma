#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, design study B, measurement M3), as pre-registered in PREREG.md.
import os, json, csv, math, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__)); TC = os.path.dirname(HERE)
sp = json.load(open(f'{TC}/revgfnff_q2b_evb/f110_esp_followup.json'))['species']
rows = [dict(g=(s['el'], s['role']), role=s['role'], x=math.log(1 + s['n_heavy']), y=s['pa']['dlpno'], label=s['label']) for s in sp]
mad = lambda v: st.mean(abs(a) for a in v)

def fit(train, role_slope=True):
    # y = c_g + s_role x: within-group centring gives the slope per role, then the constants
    sl = {}
    for role in set(r['role'] for r in train):
        num = den = 0.0
        for g in set(r['g'] for r in train if r['role'] == role):
            gr = [r for r in train if r['g'] == g]
            mx, my = st.mean(r['x'] for r in gr), st.mean(r['y'] for r in gr)
            num += sum((r['x'] - mx) * (r['y'] - my) for r in gr); den += sum((r['x'] - mx) ** 2 for r in gr)
        sl[role] = num / den if (den > 0 and role_slope) else 0.0
    c = {g: st.mean(r['y'] - sl[r['role']] * r['x'] for r in train if r['g'] == g) for g in set(r['g'] for r in train)}
    return c, sl

out = {}
for name, use in (('K', False), ('S', True)):
    res = []
    for r in rows:
        tr = [o for o in rows if o is not r]
        if not any(o['g'] == r['g'] for o in tr):
            continue
        c, sl = fit(tr, use)
        res.append((r, r['y'] - c[r['g']] - sl[r['role']] * r['x']))
    out[name] = dict(loo_mad=mad([v for _, v in res]), n=len(res),
                     anion=mad([v for r, v in res if r['role'] == 'anion']), cation=mad([v for r, v in res if r['role'] == 'cation']))
    print(name, {k: (round(v, 2) if isinstance(v, float) else v) for k, v in out[name].items()})
c, sl = fit(rows, True); print('slopes (all 64), kcal/mol per ln(1+n_heavy):', {k: round(v, 2) for k, v in sl.items()})
out['slopes'] = sl; out['ratio_loo'] = out['S']['loo_mad'] / out['K']['loo_mad']
print('ratio S/K LOO %.3f' % out['ratio_loo'])
# hold-out 4
an = [r for r in rows if r['role'] == 'anion']
cK, _ = fit(an, False); cS, sS = fit(an, True)
spj = {s['id']: s for s in json.load(open(f'{TC}/revgfnff_q30/species.json'))}
rK, rS = [], []
for r in csv.DictReader(open(f'{TC}/revgfnff_q30/holdout4_terms.csv')):
    x = math.log(spj[r['id']]['A']['nheavy']); y = float(r['pa_dlpno']); g = (r['el'], 'anion')
    rK.append(y - cK[g]); rS.append(y - cS[g] - sS['anion'] * x)
out['h4'] = dict(K=mad(rK), S=mad(rS), ratio=mad(rS) / mad(rK), n=len(rK), bias_K=st.mean(rK), bias_S=st.mean(rS))
print('hold-out 4:', {k: (round(v, 2) if isinstance(v, float) else v) for k, v in out['h4'].items()})
out['H3_holds'] = out['ratio_loo'] <= 0.85 and out['h4']['ratio'] <= 0.85
print('H3:', 'holds' if out['H3_holds'] else 'refuted (at least one of the two ratios > 0.85)')
json.dump(out, open(f'{HERE}/m3_eval.json', 'w'), indent=1)
