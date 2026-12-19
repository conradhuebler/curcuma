#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q41; AI-generated, machine-run only, not reviewed).
"""Q41 analysis per PREREG.md: anatomy of the react rebuild jumps (dE_jump) by event kind and energy term over existing logs.
usage: python3 -I q41_analyse.py   (writes q41_results.json, prints tables)"""
import glob, json, os, re, sys, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import q41_parse as P  # noqa: E402

T = os.path.join(HERE, '..')
FAM = lambda arm: 'B0-type' if arm in ('B0', 'B0Xh') else 'V1a-type'


def runs_q21():
    for arm in ('B0', 'B0Xh'):
        for d in sorted(glob.glob(f'{T}/revgfnff_q21/runs_{arm}/s*/*/')):
            seed = int(re.search(r'/s(\d+)/', d).group(1))
            yield f'Q21 cl_w30 2000K {arm}', dict(log=d + 'md.log', xyz=d + 'input.xyz', seed=seed)


def runs_q19d():
    for d in sorted(glob.glob(f'{T}/revgfnff_q19/runs_d/*_*_*/*/')):
        m = re.search(r'/([A-Za-z0-9]+)_(cl_w30|h3o_w30)_(\d+)/', d)
        arm, sy, seed = m.group(1), m.group(2), int(m.group(3))
        yield f'Q19d {sy} 2000K {FAM(arm)}', dict(log=d + 'md.log', xyz=d + 'input.xyz', seed=seed, arm=arm)


def nvt_dirs(sub, pat, label):
    for d in sorted(glob.glob(f'{T}/{sub}/*/')):
        n = os.path.basename(d.rstrip('/'))
        m = re.match(pat, n)
        if not m or not os.path.exists(d + 'nvt.log'): continue
        g = m.groupdict()
        if g.get('arm') == 'GFN2': continue
        yield label(g), dict(log=d + 'nvt.log', xyz=d + 'input.xyz', seed=int(g['seed']), arm=g['arm'])


def all_runs():
    yield from runs_q21()
    yield from runs_q19d()
    yield from nvt_dirs('revgfnff_q24/runs_a', r'(?P<sy>mamide_w25)_(?P<arm>B0|V1a)_s(?P<seed>\d+)_nvt(?P<T>\d+)',
                        lambda g: f'Q24a {g["sy"]} NVT {g["T"]}K arm {g["arm"]}')
    yield from nvt_dirs('revgfnff_q24/runs_c', r'(?P<sy>amide_w30|mamide_w25)_(?P<arm>B0|V1a)_s(?P<seed>\d+)',
                        lambda g: f'Q24c {g["sy"]} NVE arm {g["arm"]}')
    yield from nvt_dirs('revgfnff_q19/runs_a', r'(?P<sy>mamide_w25)_(?P<arm>\w+)_s(?P<seed>\d+)_nvt(?P<T>\d+)',
                        lambda g: f'Q19a {g["sy"]} NVT {g["T"]}K {FAM(g["arm"])}')
    yield from nvt_dirs('revgfnff_q19/runs_b', r'(?P<sy>\w+?_w\d+)_(?P<arm>B0|B0Xh|V1a|V1aXh|V1aXhS)_s(?P<seed>\d+)_T(?P<T>\d+)',
                        lambda g: f'Q19b {g["sy"]} NVT {g["T"]}K {FAM(g["arm"])}')
    yield from nvt_dirs('revgfnff_q19/runs_bgas', r'(?P<sy>gas_\w+?)_(?P<arm>B0|B0Xh|V1a|V1aXh|V1aXhS|GFN2)_s(?P<seed>\d+)_T(?P<T>\d+)',
                        lambda g: f'Q19gas {g["sy"]} {g["T"]}K {FAM(g["arm"])}')
    yield from nvt_dirs('revgfnff_q19/runs_c', r'(?P<sy>amide_w30|mamide_w25)_(?P<arm>\w+)_s(?P<seed>\d+)',
                        lambda g: f'Q19c {g["sy"]} NVE {FAM(g["arm"])}')


GROUPS = {'bond': ['bond'], 'coulomb': ['coul'], 'topology_wide': ['angle', 'tors', 'inv', 'hb', 'brep', 'nbrep'],
          'other': ['disp', 'over', 'batm']}
NARROW = ['angle', 'tors', 'inv']


def kind_class(cls):
    """event class used in the tables"""
    if cls in ('plan', 'ambig_complete_plan', 'unattributed'): return cls
    k = cls.split(':', 1)[1]
    if k == 'begin_form': return 'begin_form'
    if k == 'begin_break': return 'begin_break'
    if k.startswith('revert_'): return 'undo_revert'
    if k.startswith('demote_'): return 'undo_demote'
    if k.startswith('complete_'): return 'complete'
    return k


def pct(x, q): return float(np.percentile(x, q)) if len(x) else float('nan')


def main():
    cells = collections.OrderedDict()
    for label, spec in all_runs():
        cells.setdefault(label, []).append(spec)
    out = {}
    for label, specs in cells.items():
        runs = []
        for sp in specs:
            r = P.parse_log(sp['log'], sp['xyz'])
            runs.append(dict(seed=sp['seed'], arm=sp.get('arm'), r=r))
        ev = [(i, e) for i, x in enumerate(runs) for e in x['r']['events']]
        meas = [(i, e) for i, e in ev if e['de_kcal'] is not None]
        sum_abs_run = [sum(abs(e['de_kcal']) for e in x['r']['events'] if e['de_kcal'] is not None) for x in runs]
        tot = sum(abs(e['de_kcal']) for i, e in meas)
        cl = collections.defaultdict(lambda: dict(n=0, s=0.0, absl=[]))
        for i, e in meas:
            c = kind_class(e['cls']); cl[c]['n'] += 1; cl[c]['s'] += abs(e['de_kcal']); cl[c]['absl'].append(abs(e['de_kcal']))
        # plan sub-types where the log printed the plan line
        plan_sub = collections.Counter(); plan_sub_s = collections.defaultdict(float)
        for i, e in meas:
            if e['cls'] == 'plan':
                plan_sub[e['plan_sub'] or 'not printed'] += 1; plan_sub_s[e['plan_sub'] or 'not printed'] += abs(e['de_kcal'])
        # term allocation (term-resolved events: bond events with a REACT_EVT line and |dE| > 0)
        alloc = collections.defaultdict(float); gross = collections.defaultdict(float); tr_tot = 0.0; n_tr = 0
        per_run_topo = []
        run_alloc = [collections.defaultdict(float) for _ in runs]
        for i, e in meas:
            if e['terms'] is None: continue
            t = dict(e['terms']); t['resid'] = e['resid']
            S = sum(abs(v) for v in t.values()); a = abs(e['de_kcal'])
            if S <= 0 or a == 0: continue
            n_tr += 1; tr_tot += a
            for k, v in t.items():
                alloc[k] += a * abs(v) / S; gross[k] += abs(v); run_alloc[i][k] += a * abs(v) / S
        def grp(d, names): return sum(d.get(n, 0.0) for n in names)
        cls_alloc = collections.defaultdict(lambda: collections.defaultdict(float)); cls_tr = collections.defaultdict(lambda: [0, 0.0])
        for i, e in meas:
            if e['terms'] is None: continue
            t = dict(e['terms']); t['resid'] = e['resid']; S = sum(abs(v) for v in t.values()); a = abs(e['de_kcal'])
            if S <= 0 or a == 0: continue
            c = kind_class(e['cls']); cls_tr[c][0] += 1; cls_tr[c][1] += a
            for k, v in t.items(): cls_alloc[c][k] += a * abs(v) / S
        class_terms = {c: dict(n=cls_tr[c][0], sum_abs=cls_tr[c][1], bond=grp(cls_alloc[c], ['bond']) / cls_tr[c][1], coulomb_group=grp(cls_alloc[c], ['coul', 'resid']) / cls_tr[c][1],
                               topology_wide=grp(cls_alloc[c], GROUPS['topology_wide']) / cls_tr[c][1], other=grp(cls_alloc[c], GROUPS['other']) / cls_tr[c][1],
                               per_term={k: v / cls_tr[c][1] for k, v in cls_alloc[c].items() if v / cls_tr[c][1] > 0.005}) for c in cls_tr}
        shares = {}
        if tr_tot > 0:
            shares = dict(bond=grp(alloc, ['bond']) / tr_tot, coulomb_group=grp(alloc, ['coul', 'resid']) / tr_tot,
                          topology_wide=grp(alloc, GROUPS['topology_wide']) / tr_tot, other=grp(alloc, GROUPS['other']) / tr_tot,
                          topology_narrow=grp(alloc, NARROW) / tr_tot, per_term={k: alloc[k] / tr_tot for k in alloc})
            gt = sum(gross.values()); shares['gross_topology_wide'] = grp(gross, GROUPS['topology_wide']) / gt
            shares['gross_bond_coulomb'] = grp(gross, ['bond', 'coul', 'resid']) / gt
            fr = [grp(ra, GROUPS['topology_wide']) / sum(ra.values()) for ra in run_alloc if sum(ra.values()) > 0]
            shares['runs_with_topo_gt50'] = (sum(1 for x in fr if x > 0.5), len(fr))
            bc = shares['bond'] + shares['coulomb_group']
            shares['verdict_a'] = 'topology dominates' if shares['topology_wide'] > 0.5 else ('bond/coulomb dominates' if bc > 0.5 else 'mixed')
            # (b): all jumps in the denominator, plan changes etc. own class
            shares['verdict_b'] = 'topology dominates' if shares['topology_wide'] * tr_tot / tot > 0.5 else ('bond/coulomb dominates' if bc * tr_tot / tot > 0.5 else 'mixed')
            shares['term_resolved_abs'] = tr_tot; shares['term_resolved_n'] = n_tr
        steps = collections.Counter()
        for x in runs:
            for k, v in x['r']['steps'].items():
                if isinstance(v, int) and not isinstance(v, bool): steps[k] += v
        nlines = len(ev); n_na = sum(1 for i, e in ev if e['de_kcal'] is None)
        small = sum(1 for i, e in meas if abs(e['de_kcal']) < 0.05)
        alld = [abs(e['de_kcal']) for i, e in meas]
        out[label] = dict(
            n_runs=len(runs), seeds=sorted({x['seed'] for x in runs}), n_lines=nlines, n_na=n_na, n_measured=len(meas), sum_abs=tot,
            per_run_sum_abs=dict(median=float(np.median(sum_abs_run)), p90=pct(sum_abs_run, 90), max=float(max(sum_abs_run))),
            event_abs=dict(median=float(np.median(alld)) if alld else float('nan'), p90=pct(alld, 90), max=max(alld) if alld else float('nan'), frac_lt_0p05=small / len(meas) if meas else float('nan')),
            classes={c: dict(n=v['n'], sum_abs=v['s'], share_abs=v['s'] / tot if tot else float('nan'), share_n=v['n'] / len(meas),
                             median=float(np.median(v['absl'])), p90=pct(v['absl'], 90), max=max(v['absl'])) for c, v in cl.items()},
            plan_sub=dict(n=dict(plan_sub), s=dict(plan_sub_s)), shares=shares, class_terms=class_terms, steps=dict(steps),
            n_with_evt=n_tr)
    json.dump(out, open(HERE + '/q41_results.json', 'w'), indent=1, default=float)
    return out


def table(out):
    ORDER = ['begin_form', 'begin_break', 'undo_revert', 'undo_demote', 'complete', 'plan', 'ambig_complete_plan', 'unattributed']
    for label, o in out.items():
        print(f'\n## {label}: n runs {o["n_runs"]}, rebuild lines {o["n_lines"]} (n/a {o["n_na"]}), sum|dE| {o["sum_abs"]:.1f} kcal/mol; per run median {o["per_run_sum_abs"]["median"]:.1f} p90 {o["per_run_sum_abs"]["p90"]:.1f} max {o["per_run_sum_abs"]["max"]:.1f}; '
              f'per event median {o["event_abs"]["median"]:.4f} p90 {o["event_abs"]["p90"]:.3f} max {o["event_abs"]["max"]:.2f}; events < 0.05: {100 * o["event_abs"]["frac_lt_0p05"]:.0f} %')
        print('   steps', {k: v for k, v in o['steps'].items() if k in ('with_rebuild', 'count_ok', 'count_bad', 'inconsistent', 'plan_dE_match', 'plan_dE_mismatch')})
        for c in ORDER:
            if c in o['classes']:
                v = o['classes'][c]
                print(f'   {c:22s} n {v["n"]:6d} ({100 * v["share_n"]:5.1f} % of events)  sum|dE| {v["sum_abs"]:9.1f} ({100 * v["share_abs"]:5.1f} %)  median {v["median"]:.4f} p90 {v["p90"]:.3f} max {v["max"]:.2f}')
        if o['plan_sub']['n']: print('   plan sub (printed lines only):', o['plan_sub']['n'])
        s = o['shares']
        for c, v in o['class_terms'].items():
            if v['sum_abs'] >= 1.0: print(f'     [{c}] term-resolved n {v["n"]} sum {v["sum_abs"]:.1f}: bond {100 * v["bond"]:.0f} coul+rest {100 * v["coulomb_group"]:.0f} topo {100 * v["topology_wide"]:.0f} other {100 * v["other"]:.0f}  {({k: round(100 * x) for k, x in v["per_term"].items()})}')
        if s:
            print(f'   terms (n {s["term_resolved_n"]} events, {s["term_resolved_abs"]:.1f} kcal/mol): bond {100 * s["bond"]:.1f} coul+rest {100 * s["coulomb_group"]:.1f} topology(wide) {100 * s["topology_wide"]:.1f} '
                  f'[narrow {100 * s["topology_narrow"]:.1f}] other {100 * s["other"]:.1f}; gross topo {100 * s["gross_topology_wide"]:.1f}; runs topo>50%: {s["runs_with_topo_gt50"]}; verdict a: {s["verdict_a"]}; b: {s["verdict_b"]}')
            print('   per term:', {k: round(100 * v, 1) for k, v in s['per_term'].items() if v > 0.005})


if __name__ == '__main__':
    table(main())
