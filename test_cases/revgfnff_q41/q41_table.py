#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q41; AI-generated, machine-run only, not reviewed).
"""Markdown tables from q41_results.json (run q41_analyse.py first). usage: python3 -I q41_table.py > q41_tables.md"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
o = json.load(open(HERE + '/q41_results.json'))
f = lambda x: '-' if x is None else f'{x:.1f}'
print('| cell | n runs | rebuild lines (n/a) | sum abs(dE) kcal/mol | per run median / p90 / max | plan | undo (revert+demote) | begin_break | begin_form | complete or plan (ambiguous) | unattributed |')
print('|---|---|---|---|---|---|---|---|---|---|---|')
for k, v in o.items():
    if v['sum_abs'] < 1.0: continue
    c = v['classes']; sh = lambda *names: 100 * sum(c.get(n, {}).get('share_abs', 0.0) for n in names)
    r = v['per_run_sum_abs']
    print(f"| {k} | {v['n_runs']} | {v['n_lines']} ({v['n_na']}) | {v['sum_abs']:.1f} | {r['median']:.1f} / {r['p90']:.1f} / {r['max']:.1f} | {sh('plan'):.1f} % | {sh('undo_revert', 'undo_demote'):.1f} % | {sh('begin_break'):.1f} % | {sh('begin_form'):.1f} % | {sh('ambig_complete_plan'):.1f} % | {sh('unattributed'):.1f} % |")
print('\nCells with sum abs(dE) < 1 kcal/mol (not in the table above): ' + '; '.join(f"{k} ({v['sum_abs']:.2f}, n = {v['n_runs']})" for k, v in o.items() if v['sum_abs'] < 1.0))
print('\n| cell | term-resolved events (n) | their sum abs(dE) / share of all | bond | Coulomb + remainder | topology wide | (narrow) | other | runs with topology > 50 % | verdict (a) term-resolved | verdict (b) all jumps |')
print('|---|---|---|---|---|---|---|---|---|---|---|')
for k, v in o.items():
    s = v['shares']
    if not s or v['sum_abs'] < 1.0: continue
    print(f"| {k} | {s['term_resolved_n']} | {s['term_resolved_abs']:.1f} / {100 * s['term_resolved_abs'] / v['sum_abs']:.1f} % | {100 * s['bond']:.1f} % | {100 * s['coulomb_group']:.1f} % | {100 * s['topology_wide']:.1f} % | {100 * s['topology_narrow']:.1f} % | {100 * s['other']:.1f} % | {s['runs_with_topo_gt50'][0]} of {s['runs_with_topo_gt50'][1]} | {s['verdict_a']} | {s['verdict_b']} |")
print('\n| cell | class | n | sum abs(dE) | median / p90 / max per event |')
print('|---|---|---|---|---|')
for k in ('Q21 cl_w30 2000K B0', 'Q21 cl_w30 2000K B0Xh'):
    for cn, cv in o[k]['classes'].items():
        print(f"| {k} | {cn} | {cv['n']} ({100 * cv['share_n']:.1f} % of measured events) | {cv['sum_abs']:.1f} | {cv['median']:.4f} / {cv['p90']:.3f} / {cv['max']:.2f} |")
