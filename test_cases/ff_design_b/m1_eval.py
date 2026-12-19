#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, design study B, measurement M1). Evaluation as pre-registered in PREREG.md.
# PA = E(neutral) - E(ion) (the sign convention of the stored tables), kcal/mol.
import os, json, csv, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
TC = os.path.dirname(HERE)
EH = 627.509474
E = json.load(open(f'{HERE}/m1_energies.json'))
sp = json.load(open(f'{TC}/revgfnff_q2b_evb/f110_esp_followup.json'))['species']
h4 = list(csv.DictReader(open(f'{TC}/revgfnff_q30/holdout4_terms.csv')))


def mad(x):
    return st.mean(abs(v) for v in x)


def loo_const(rows, key):  # one constant per (role, element), leave-one-out; singletons dropped
    res = []
    for r in rows:
        others = [o[key] for o in rows if o is not r and o['role'] == r['role'] and o['el'] == r['el']]
        if others:
            res.append(r[key] - st.mean(others))
    return res


rows = []
for s in sp:
    r = dict(label=s['label'], el=s['el'], role=s['role'], pa=s['pa']['dlpno'], b2=s['err']['b2'])
    for m in ('gfn2', 'gfnff'):
        r[m] = (E[m]['a:' + s['neutral_job']] - E[m]['a:' + s['ion_job']]) * EH - r['pa']
    rows.append(r)
out = {'md5': E['md5'], 'a': {}, 'b': {}}
print('(a) 64 tuning species; error after one constant per role (median), MAD kcal/mol')
const = {}
for m in ('gfn2', 'gfnff', 'b2'):
    for role in ('anion', 'cation'):
        const[m, role] = st.median(r[m] for r in rows if r['role'] == role)
    res = [r[m] - const[m, r['role']] for r in rows]
    for r, v in zip(rows, res):
        r[m + '_res'] = v
    o = dict(const_anion=const[m, 'anion'], const_cation=const[m, 'cation'], mad_pooled=mad(res),
             mad_anion=mad([r[m + '_res'] for r in rows if r['role'] == 'anion']),
             mad_cation=mad([r[m + '_res'] for r in rows if r['role'] == 'cation']),
             max_abs=max(abs(v) for v in res), mad_loo_element_const=mad(loo_const(rows, m)), n_loo=len(loo_const(rows, m)))
    out['a'][m] = o
    print(f"  {m:6s} const anion {o['const_anion']:9.2f} cation {o['const_cation']:9.2f} | MAD pooled {o['mad_pooled']:6.2f} (n 64)"
          f" anion {o['mad_anion']:6.2f} (35) cation {o['mad_cation']:6.2f} (29) max {o['max_abs']:6.1f}"
          f" | LOO element const {o['mad_loo_element_const']:6.2f} (n {o['n_loo']})")
# K: element constant on the PA itself, model ignored (LOO)
for r in rows:
    r['K'] = r['pa']
k = loo_const(rows, 'K')
out['a']['K_loo'] = dict(mad=mad(k), n=len(k))
print(f"  K (LOO element constant on the PA, model ignored): MAD {mad(k):.2f} (n {len(k)})")
print('  N cations (not counted): label, PA_DLPNO, residual gfn2 / gfnff / b2 after role constant')
ser = [r for r in rows if r['role'] == 'cation' and r['el'] == 'N']
for r in ser:
    print(f"    {r['label']:14s} {r['pa']:7.1f} {r['gfn2_res']:7.2f} {r['gfnff_res']:7.2f} {r['b2_res']:7.2f}")
out['a']['N_cation_span'] = {m: max(r[m + '_res'] for r in ser) - min(r[m + '_res'] for r in ser) for m in ('gfn2', 'gfnff', 'b2')}
print('    span', {k: round(v, 2) for k, v in out['a']['N_cation_span'].items()})
print('  per role and element, gfn2 residual: mean, MAD about the element mean (n)')
for role in ('anion', 'cation'):
    for el in sorted(set(r['el'] for r in rows if r['role'] == role)):
        x = [r['gfn2_res'] for r in rows if r['role'] == role and r['el'] == el]
        print(f"    {role:6s} {el:2s} n {len(x)} mean {st.mean(x):7.2f} MAD about mean {mad([v - st.mean(x) for v in x]):6.2f}")
worst = sorted(rows, key=lambda r: -abs(r['gfn2_res']))[:6]
print('  largest gfn2 residuals:', [(r['label'], round(r['gfn2_res'], 1)) for r in worst])

print('(b) hold-out 4, 38 anions; anion constant from (a), unchanged')
hb = []
for r in h4:
    d = dict(id=r['id'], el=r['el'], cls=r['class'], pa=float(r['pa_dlpno']), b2=float(r['err_def']), K=float(r['res_K']), M0=float(r['res_M0']))
    for m in ('gfn2', 'gfnff'):
        d[m + '_res'] = (E[m][f"b:{r['id']}_HA"] - E[m][f"b:{r['id']}_A"]) * EH - d['pa'] - const[m, 'anion']
    d['b2_res'] = d['b2'] - const['b2', 'anion']
    hb.append(d)
for m in ('gfn2', 'gfnff', 'b2'):
    x = [d[m + '_res'] for d in hb]
    out['b'][m] = dict(mad=mad(x), bias=st.mean(x), mad_centered=mad([v - st.mean(x) for v in x]), max_abs=max(abs(v) for v in x), n=len(x))
    print(f"  {m:6s} MAD {mad(x):6.2f} bias {st.mean(x):+6.2f} MAD after removing the bias (post hoc) {out['b'][m]['mad_centered']:6.2f} max {max(abs(v) for v in x):6.1f} (n {len(x)})")
out['b']['K_stored'] = mad([d['K'] for d in hb]); out['b']['M0_stored'] = mad([d['M0'] for d in hb])
print(f"  stored table: K (element constant on the PA) {out['b']['K_stored']:.2f}, M0 (b2 + element constant) {out['b']['M0_stored']:.2f} (n 38)")
for el in sorted(set(d['el'] for d in hb)):
    x = [d['gfn2_res'] for d in hb if d['el'] == el]
    print(f"    gfn2 {el}: MAD {mad(x):6.2f} bias {st.mean(x):+6.2f} (n {len(x)})")
print('  largest gfn2 residuals:', [(d['id'], d['cls'], round(d['gfn2_res'], 1)) for d in sorted(hb, key=lambda d: -abs(d['gfn2_res']))[:6]])
h1 = out['a']['gfn2']['mad_pooled'] <= 5.0 and out['b']['gfn2']['mad'] <= 5.0
out['H1_holds'] = h1
print('H1 (gfn2 MAD <= 5.0 on (a) and (b)):', 'holds' if h1 else 'refuted')
json.dump(out, open(f'{HERE}/m1_eval.json', 'w'), indent=1)
