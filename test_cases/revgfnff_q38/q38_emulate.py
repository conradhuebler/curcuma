#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q38 preparation; AI-generated, machine-run only, not reviewed).
"""Q38 emulation on the 1402 scorecard single points (PREREG section 4).
usage: Q38_BIN=<copy of curcuma_b2> python3 q38_emulate.py [--jobs 2]
 1. one -sp + dump_params per structure of the scorecard (975 main, hold-outs, 345 sugar, PT frames as fresh static points)
 2. per variant V0..V3: dE per single point = sum over X-H bonds of w * dE_bond (q38_lib.xh_terms)
 3. validation of V0 against the measured X-H share of the Q16 tail match (q38_q16_xh_measured.json)
 4. emulated scorecard axes (PA, hold-outs, sentinel and information sets via scripts/revgfnff_scorecard.py functions)
Writes q38_emulation.json; prints the tables."""
import argparse, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q38_lib as L
sys.path.insert(0, os.path.join(L.ROOT, 'scripts'))
import revgfnff_scorecard as SC  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument('--jobs', type=int, default=2); a = ap.parse_args()
assert L.BIN and os.path.exists(L.BIN), 'set Q38_BIN'

S = SC.main_structures(); HS, recs = SC.holdout_structures(); SS, sentries, SE = SC.sugar_structures()
import a2_proton_transfer as A
from g1_carried_scan import build_path
ref = A.load_ref(SC.Q0)
PT = []
for n, r in ref.items():
    for k, X in enumerate(r['xyz']):
        txt = f'{len(r["sym"])}\npt {n} {k}\n' + ''.join(f'{s} {x:.10f} {y:.10f} {z:.10f}\n' for s, (x, y, z) in zip(r['sym'], X))
        PT.append((f'pt/{n}/{k}', txt, r['chg'], 0))
ALL = [('m',) + s for s in S] + [('h',) + s for s in HS] + [('s',) + s for s in SS] + [('p',) + s for s in PT]
print(len(S), 'main', len(HS), 'hold-out', len(SS), 'sugar', len(PT), 'PT frames', flush=True)


def one(t):
    kind, sid, txt, q, u = t
    rec = L.run_struct(txt, q, u)
    terms = L.xh_terms(txt, rec) if rec['bonds'] else []
    return sid, kind, rec['E'], terms


with ThreadPoolExecutor(a.jobs) as ex:
    res = list(ex.map(one, ALL))
E0 = {sid: e for sid, kind, e, _ in res}
T = {sid: terms for sid, kind, e, terms in res}
print('without energy:', [s for s, e in E0.items() if e is None][:10], flush=True)

dE = {v: {sid: sum(L.weight(t, v) * t['dE'] for t in T[sid]) for sid in T} for v in L.VARIANTS}

# ---- 3. validation of V0 against the measured Q16 X-H share (dd006aa9 X - b2) - (939aadfd Xh - b2)
meas = json.load(open(os.path.join(L.HERE, 'q38_q16_xh_measured.json')))
mm = {}
for k, v in meas.items():
    kind, sid = k.split('|')[0], k.split('|')[1]
    if kind in ('m', 'h', 's'): mm[sid] = v['dXH']
val = []
for sid, m in mm.items():
    if sid in dE['V0']: val.append((sid, m, dE['V0'][sid]))
ch_meas = [x for x in val if abs(x[1]) > 1e-6]; ch_emul = [x for x in val if abs(x[2]) > 1e-6]
both = [x for x in val if abs(x[1]) > 1e-6 or abs(x[2]) > 1e-6]
print(f'\nValidation V0 vs measured Q16 X-H share (single points, n = {len(val)}): changed measured {len(ch_meas)}, emulated {len(ch_emul)}')
for sid, m, e in sorted(both, key=lambda x: -max(abs(x[1]), abs(x[2]))):
    print(f'  {sid:28s} measured {m:+8.3f}  emulated {e:+8.3f}  diff {e - m:+8.3f}')
# PT: measured per frame lists (carried react topology, fwd/bwd) vs emulated static frames
ptm = {}
for k, v in meas.items():
    if k.startswith('pt|'):
        _, n, mode, _h = k.split('|'); ptm[(n, mode)] = v['dXH']
print('\nPT frames: measured X-H share (carried react topology) vs emulated (fresh static frames), kcal/mol')
pt_out = {}
for n, r in ref.items():
    nf = len(r['xyz']); em = [dE['V0'][f'pt/{n}/{k}'] for k in range(nf)]
    for mode in ('fwd', 'bwd'):
        frames, idx = build_path(r['xyz'], mode); m = ptm.get((n, mode))
        mo = [m[i] for i in idx] if m else None
        pt_out[f'{n}/{mode}'] = {'measured': mo, 'emulated': em}
        if mo and (max(map(abs, mo)) > 1e-6 or max(map(abs, em)) > 1e-6):
            print(f'  {n:6s} {mode}: measured max {max(mo, key=abs):+7.2f} at {int(np.argmax(np.abs(mo)))}, emulated max {max(em, key=abs):+7.2f} at {int(np.argmax(np.abs(em)))}')

# ---- 4. emulated scorecard axes per variant
out = {'binary_md5': L.run_struct.bmd5, 'n': {'main': len(S), 'holdout': len(HS), 'sugar': len(SS), 'pt_frames': len(PT)},
       'validation': [{'sid': s, 'measured': m, 'emulated': e} for s, m, e in both], 'pt': pt_out, 'variants': {}}
base = {sid: e for sid, e in E0.items()}
for v in L.VARIANTS:
    var = {sid: (e + dE[v][sid] / L.K if e is not None else None) for sid, e in E0.items()}
    E = {'base': base, 'var': var, 'gfnff': base}
    sen = SC.sentinel_axis(E)
    pa = SC.pa_axis(E, print)
    ho = SC.holdout_axis(E, recs, pa, print)
    nchg = {kind: sum(1 for sid, k2, e, t in res if k2 == kind and abs(dE[v][sid]) > 1e-6) for kind in ('m', 'h', 's', 'p')}
    ptv = {}
    for n, r in ref.items():
        nf = len(r['xyz']); dv = np.array([dE[v][f'pt/{n}/{k}'] for k in range(nf)])
        Eb = np.array([E0[f'pt/{n}/{k}'] for k in range(nf)]) * L.K
        def step(Em):
            d = Em - Em.min() - r['E']; d -= d.mean(); return float(np.abs(np.diff(d)).max())
        ptv[n] = {'max_dE': float(dv[np.argmax(np.abs(dv))]), 'static_step_base': step(Eb), 'static_step_var': step(Eb + dv)}
    o = {'changed': nchg, 'sentinel': {s: {'n': x['n'], 'mad_base': x['mad_base'], 'd': x['d'], 'n_changed': x['n_changed']} for s, x in sen.items()},
         'pa': {r: {'loo_base': pa[r]['base']['loo'], 'loo_var': pa[r]['var']['loo'], 'n_changed': pa[r]['n_changed']} for r in ('anion', 'cation')},
         'holdout': {h: {'ratio': ho[h].get('ratio'), 'n_changed': ho[h].get('n_changed')} for h in ('h1', 'h2')}, 'pt': ptv,
         'changed_list': sorted([(sid, dE[v][sid]) for sid in dE[v] if abs(dE[v][sid]) > 1e-6], key=lambda x: -abs(x[1]))}
    out['variants'][v] = o
    print(f'\n### {v}: changed single points {nchg}')
    for s, x in o['sentinel'].items():
        if x['n_changed']: print(f"  {s:7s} n {x['n']:3d} MAD b2 {x['mad_base']:7.3f} change {x['d']:+7.3f} kcal/mol ({x['d'] * 4.184:+7.3f} kJ/mol), reactions changed {x['n_changed']}")
    for r in ('anion', 'cation'): print(f"  PA {r}: LOO {o['pa'][r]['loo_base']:.3f} -> {o['pa'][r]['loo_var']:.3f} ({o['pa'][r]['n_changed']} changed)")
    print('  hold-outs', o['holdout'])
    for n, x in ptv.items():
        if abs(x['max_dE']) > 1e-6: print(f"  PT {n}: largest frame change {x['max_dE']:+.2f}; static step {x['static_step_base']:.2f} -> {x['static_step_var']:.2f}")
    print('  largest:', [(s, round(d, 2)) for s, d in o['changed_list'][:12]])
json.dump(out, open(os.path.join(L.HERE, 'q38_emulation.json'), 'w'), indent=1)
