#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q41; AI-generated, machine-run only, not reviewed).
"""Q41 parser (PREREG.md): attributes every 'REACT rebuild #N ... dE_jump' line of a react MD log to an event kind and, where the log has a
REACT_EVT line for it, to the 11 energy-term columns. Reads the existing logs only.

Per MD step (block between two MD rows / 'Wall stats' lines, closed by the contiguous group of REACT bond/rebuild lines of SimpleMD) the rebuild
lines are, in order, [master events x weight] + [variant events x weight] + [plan change] (gfnff_frag_charge.cpp, event list of the blend).
usage: import q41_parse; q41_parse.parse_log(path, xyz_path) -> dict(events=[...], steps=..., ...)"""
import re

K = 627.5094740631          # kcal/mol per Eh
KJ_EH = 2625.499638         # kJ/mol per Eh
STRIP = re.compile(r'\x1b\[[0-9;]*m')
RB = re.compile(r'REACT rebuild #(\d+): (\d+) bonds, dE_jump = (n/a|-?[\d.]+(?:e[-+]?\d+)?)')
EV = re.compile(r'REACT_EV (\w+) (\d+) (\d+) (\d+) (\d+) (\S+) (\S+) (\S+)\s*$')
EVT = re.compile(r'^REACT_EVT ((?:-?[\d.]+\s*){12})$')
VR = re.compile(r'FRAGENS variant react rebuild: (\S+) \(\+(\d+) -(\d+) bonds\), weight ([\d.]+), dE_jump = (\S+) Eh')
PC = re.compile(r'FRAGENS plan change #\d+: (\d+) -> (\d+) variant\(s\), dE_jump = (\S+) Eh[^;]*;(.*)$')
VAR = re.compile(r'\[a,([0-9,]+)\|q,([-0-9,]+) w ([0-9.]+)\]')
ROW = re.compile(r'^\s+\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+')
BOND = re.compile(r'REACT bond (formed|broken)')
TERMS = ['bond', 'angle', 'tors', 'inv', 'brep', 'nbrep', 'coul', 'disp', 'hb', 'over', 'batm']


def read_syms(xyz):
    L = open(xyz).read().splitlines(); n = int(L[0]); return [l.split()[0] for l in L[2:2 + n]]


def classify_plan(sym, vs, prev):
    """Q19 rule (q19_analyse.classify): heavy / NHO (N...H-O hydrogen move) / otherH. vs, prev = [(assignment list, weight)]."""
    heavy = [i for i, s in enumerate(sym) if s != 'H']
    cur = {tuple(a) for a, w in vs}
    old = set() if prev is None else {tuple(a) for a, w in prev}
    diff = (cur ^ old) or cur
    lead = max(prev, key=lambda v: v[1])[0] if prev else max(vs, key=lambda v: v[1])[0]

    def hpart(a):
        g = {}
        for i in heavy: g.setdefault(a[i], set()).add(i)
        return sorted(tuple(sorted(x)) for x in g.values())
    if any(hpart(list(a)) != hpart(lead) for a in diff):
        return 'plan_heavy'
    for a in diff:
        for i, s in enumerate(sym):
            if s == 'H' and a[i] != lead[i]:
                fa = {sym[k] for k in heavy if a[k] == a[i]}; fb = {sym[k] for k in heavy if lead[k] == lead[i]}
                if ('N' in fa and 'O' in fb) or ('O' in fa and 'N' in fb): return 'plan_NHO'
    return 'plan_otherH'


def parse_log(path, xyz=None):
    sym = read_syms(xyz) if xyz else None
    ev_M, ev_V, vrs, plans, rbs = [], [], [], [], []   # per-step collections
    has_bond = False
    events = []        # attributed rebuild lines
    steps = dict(with_rebuild=0, count_ok=0, count_bad=0, na_lines=0)
    last_ev = None; prev_plan = None; in_group = False; nlines = 0; rb_numbers = []

    def flush_step():
        nonlocal ev_M, ev_V, vrs, plans, rbs
        if rbs:
            steps['with_rebuild'] += 1
            nb = sum(1 for r in rbs if r[2])
            isc = lambda e: e['kind'].startswith('complete_')
            bM = [e for e in ev_M if not isc(e)]; bV = [e for e in ev_V if not isc(e)]
            nc_print = len(ev_M) + len(ev_V) - len(bM) - len(bV)
            # which printed events are the reported bond events (order of the event list: master, then variants); see PREREG late decisions
            if nb == len(bV): R, pol = bV, 'V'
            elif nb == len(bM) + len(bV): R, pol = bM + bV, 'MV'
            elif nb == len(bM): R, pol = bM, 'M'
            else: R, pol = None, 'none'
            steps['pol_' + pol] = steps.get('pol_' + pol, 0) + 1
            steps['count_ok' if R is not None else 'count_bad'] += 1
            bi = 0
            for (num, de, hb) in rbs:
                rec = dict(num=num, de_kcal=None if de is None else de * K, cls=None, terms=None, resid=None, kind=None, attributed=True, de_evt_kj=None, plan_sub=None)
                if de is None: steps['na_lines'] += 1
                if not hb:
                    rec['cls'] = 'ambig_complete_plan' if nc_print > 0 else 'plan'
                    if plans:   # a printed 'FRAGENS plan change' line of this step: subtype by the Q19 rule, dE must equal the rebuild line
                        p = plans.pop(0)
                        same = (p['de'] is None and de is None) or (p['de'] is not None and de is not None and abs(p['de'] - de) < 2e-6)
                        steps['plan_dE_match' if same else 'plan_dE_mismatch'] = steps.get('plan_dE_match' if same else 'plan_dE_mismatch', 0) + 1
                        if same: rec['plan_sub'] = p['cls']
                elif R is not None:
                    e = R[bi]; bi += 1
                    rec['cls'] = ('M:' if e['tag'] == 'M' else 'V:') + e['kind']; rec['kind'] = e['kind']
                    if e['evt'] is not None:
                        evt = e['evt']; rec['de_evt_kj'] = evt[0]
                        if de is not None and abs(de * KJ_EH) > abs(evt[0]) * 1.001 + 0.01:
                            rec['cls'] = 'unattributed'; rec['attributed'] = False; steps['inconsistent'] = steps.get('inconsistent', 0) + 1
                        else:
                            rec['terms'] = dict(zip(TERMS, evt[1:])); rec['resid'] = evt[0] - sum(evt[1:])
                else:
                    rec['cls'] = 'unattributed'; rec['attributed'] = False
                events.append(rec)
        ev_M, ev_V, vrs, plans, rbs = [], [], [], [], []

    with open(path, errors='replace') as fh:
        for raw in fh:
            nlines += 1
            l = STRIP.sub('', raw).rstrip('\n')
            if ROW.match(l) or l.startswith('Wall stats'):
                flush_step(); last_ev = None; continue
            if l.startswith('REACT_EVT'):
                m = EVT.match(l)
                if m and last_ev is not None and last_ev['evt'] is None:
                    last_ev['evt'] = [float(x) for x in m.group(1).split()]
                continue
            m = EV.search(l) if l.startswith('REACT_EV ') else None
            if m:
                tag = m.group(8)
                e = dict(kind=m.group(1), pair=(int(m.group(2)), int(m.group(3))), tag=tag, evt=None)
                (ev_M if tag == 'M' else ev_V).append(e); last_ev = e; continue
            m = VR.search(l)
            if m:
                try: de = float(m.group(5))
                except ValueError: de = float('nan')
                vrs.append((float(m.group(4)), de)); continue
            m = PC.search(l)
            if m:
                vs = [(list(map(int, a.split(','))), float(w)) for a, q, w in VAR.findall(m.group(4))]
                cls = classify_plan(sym, vs, prev_plan) if sym else 'plan'
                prev_plan = vs
                try: pde = float(m.group(3))
                except ValueError: pde = None
                plans.append(dict(cls=cls, de=pde)); continue
            if '(t = ' in l and BOND.search(l):
                has_bond = True; continue
            m = RB.search(l)
            if m:
                de = None if m.group(3) == 'n/a' else float(m.group(3))
                rbs.append((int(m.group(1)), de, has_bond)); has_bond = False; rb_numbers.append(int(m.group(1))); continue
    flush_step()
    steps['rebuild_numbers_consecutive'] = rb_numbers == list(range(1, len(rb_numbers) + 1))
    steps['n_rebuild_lines'] = len(rb_numbers)
    return dict(events=events, steps=steps, nlines=nlines)


if __name__ == '__main__':
    import sys, json
    r = parse_log(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
    print(json.dumps(r['steps']))
