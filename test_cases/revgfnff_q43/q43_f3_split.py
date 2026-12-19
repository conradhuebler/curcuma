#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43 F3; AI-generated, machine-run only, not reviewed).
"""Split the one-step weight drift D of q43_f3_decomp.py into the corner part (proton-window weights W of the groupings,
D_corner = sum_g dA_g Xbar_g) and the inner part (placement weights inside one grouping: class Omega x energy softmax omega
with tau = frag_charge_tau, D_inner = D - D_corner). Plan and no-plan calls; also the largest single-call |D| and its split,
and the largest one-call weight move inside a grouping (max |da_v| with dA_g ~ 0). usage: q43_f3_split.py LOG [LOG ...]"""
import sys, json
sys.argv_saved = list(sys.argv)
import importlib.util
spec = importlib.util.spec_from_file_location('d', __file__.replace('q43_f3_split.py', 'q43_f3_decomp.py'))
src = open(spec.origin).read().split('\nres = {}')[0]   # reuse calls() only
ns = {}; exec(src, ns)
out = {}
for path in sys.argv_saved[1:]:
    cs = ns['calls'](path)
    agg = {'plan': [0.0, 0.0], 'noplan': [0.0, 0.0]}; top = []; inner_moves = []
    for i in range(1, len(cs)):
        p, c = cs[i - 1]['v'], cs[i]['v']
        pers = [k for k in c if k in p]
        if not pers: continue
        grp = lambda k: k.split('|')[0]
        G = {}
        for k in pers:
            g = G.setdefault(grp(k), {'An': 0.0, 'Ap': 0.0, 'xs': 0.0})
            g['An'] += c[k][0]; g['Ap'] += p[k][0]; g['xs'] += c[k][0] * c[k][1]
        D = sum((c[k][0] - p[k][0]) * c[k][1] for k in pers)
        Dc = 0.0
        for g in G.values():
            xbar = g['xs'] / g['An'] if g['An'] > 0 else 0.0
            Dc += (g['An'] - g['Ap']) * xbar
        Di = D - Dc
        cls = 'plan' if cs[i]['plan'] is not None else 'noplan'
        agg[cls][0] += abs(Dc); agg[cls][1] += abs(Di)
        top.append((abs(D), round(D, 3), round(Dc, 3), round(Di, 3), cls, i))
        for gk, g in G.items():
            if abs(g['An'] - g['Ap']) < 0.01:
                for k in pers:
                    if grp(k) == gk: inner_moves.append(abs(c[k][0] - p[k][0]))
    top.sort(reverse=True)
    name = path.split('/')[-2]
    inner_moves.sort()
    out[name] = dict(agg=agg, top=top[:6], inner_move_p99=inner_moves[int(.99 * len(inner_moves))] if inner_moves else 0, inner_move_max=inner_moves[-1] if inner_moves else 0)
    print(f"{name}: plan calls |D_corner| {agg['plan'][0]:.1f} |D_inner| {agg['plan'][1]:.1f}; no-plan calls |D_corner| {agg['noplan'][0]:.1f} |D_inner| {agg['noplan'][1]:.1f}; "
          f"one-call weight move inside a grouping p99 {out[name]['inner_move_p99']:.3f} max {out[name]['inner_move_max']:.3f}")
    print('   largest |D| (D, D_corner, D_inner, class, call):', [t[1:] for t in top[:5]])
json.dump(out, open('q43_f3_split.json', 'w'), indent=1)
