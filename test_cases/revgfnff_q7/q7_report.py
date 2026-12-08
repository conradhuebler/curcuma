#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q7; AI-generated, machine-tested only).
"""Tables and the pre-registered verdict from q7_results.json (q7_analyze.py).

Criteria (fixed before the runs): pump if (i) median dE(return) > +5 kcal/mol with n >= 10 matched events AND (ii) NVE
drift of the react arm > 3x the drift of the constant-topology control at equal exchange count.
usage: python3 q7_report.py [--res JSON]
"""
import argparse, json, os, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
KJ_TO_KCAL = 1 / 4.184


def q(xs, p):
    xs = sorted(xs); return xs[min(len(xs) - 1, max(0, int(round(p * (len(xs) - 1)))))] if xs else float('nan')


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--res', default=f'{HERE}/q7_results.json'); a = ap.parse_args()
    R = json.load(open(a.res))
    print('## Arm 1 + 3 (NVT) per system and T, pooled over seeds')
    print('| system | T | runs | exchanges | return events | matched | react H-B bond in excursion | median dE | mean dE | IQR dE | ref median / IQR | rebuilds | |dE_jump| > 20 kcal/mol | max |dE_jump| kcal/mol |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    groups = {}
    for k, r in R['arm1'].items():
        sysn, T, _ = k.rsplit('_', 2); groups.setdefault((sysn, T), []).append(r)
    allm = []
    for (sysn, T), rs in sorted(groups.items()):
        ev = [e for r in rs for e in r['events']]; m = [e for e in ev if e['matched']]; allm += m
        dE = [e['dE'] for e in m]; ref = [x for e in m for x in e['ref']]
        jumps = [r['jumps'] for r in rs]
        nb = sum(j['n_rebuild'] for j in jumps)
        # parse_log keeps only aggregate numbers; the >20 kcal/mol count is recomputed in q7_analyze (n_gt20) if present
        n20 = sum(j.get('n_gt20', 0) for j in jumps)
        mx = max((j['max_abs_jump'] or 0) for j in jumps) * KJ_TO_KCAL
        fmt = lambda x: f'{x:+.1f}' if x == x else '-'
        print(f"| {sysn} | {T} | {len(rs)} | {sum(r['n_exchanges'] for r in rs)} | {len(ev)} | {len(m)} | {sum(e['react_HB'] for e in m)} | "
              f"{fmt(st.median(dE)) if dE else '-'} | {fmt(st.mean(dE)) if dE else '-'} | "
              f"{fmt(q(dE, .25))}..{fmt(q(dE, .75))} | {fmt(st.median(ref)) if ref else '-'} / {fmt(q(ref, .25))}..{fmt(q(ref, .75))} | {nb} | {n20} | {mx:.1f} |")
    dE = [e['dE'] for e in allm]
    c1 = len(dE) >= 10 and st.median(dE) > 5.0
    print(f"\npooled matched events n = {len(dE)}, median dE = {st.median(dE) if dE else float('nan'):+.2f}, "
          f"mean {st.mean(dE) if dE else float('nan'):+.2f} kcal/mol -> criterion (i) {'MET' if c1 else 'not met'}")
    hb = [e['dE'] for e in allm if e['react_HB']]
    if hb: print(f"subset with a react H-B formation during the excursion: n = {len(hb)}, median {st.median(hb):+.2f}")
    print('\n## Arm 2 (NVE, dt 0.125 fs, 5 ps)')
    print('| system | seed | arm | t_end ps | drift kcal/mol/ps | Etot end-start | rms resid | max step dEtot | <T> K | Tmax K | exchanges | rebuilds | |dE_jump| > 20 |')
    print('|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    pairs = {}
    for k, r in sorted(R['nve'].items()):
        sysn, seed, arm = k.rsplit('_', 2)
        pairs.setdefault((sysn, seed), {})[arm] = r
        print(f"| {sysn} | {seed[1:]} | {arm} | {r['t_end_ps']:.3f} | {r['slope_kcal_per_ps']:+.3f} | {r['etot_end_minus_start']:+.2f} | {r['etot_rms_resid']:.3f} | "
              f"{r['max_step_detot']:.3f} | {r['T_mean']:.0f} | {r['T_max']:.0f} | {r['n_exchanges']} | {r['jumps']['n_rebuild']} | {r['jumps'].get('n_gt20', 0)} |")
    c2 = []
    for (sysn, seed), p in sorted(pairs.items()):
        if 'react' in p and 'const' in p:
            rr, cc = abs(p['react']['slope_kcal_per_ps']), abs(p['const']['slope_kcal_per_ps'])
            c2.append((sysn, seed, rr, cc, rr > 3 * cc, p['react']['n_exchanges'], p['const']['n_exchanges']))
    for x in c2:
        print(f"{x[0]} {x[1]}: |drift| react {x[2]:.3f} vs const {x[3]:.3f} -> ratio {x[2] / x[3] if x[3] else float('inf'):.1f} "
              f"({'>3x' if x[4] else '<=3x'}); exchanges react {x[5]}, const {x[6]}")
    supplementary(R, os.path.join(os.path.dirname(os.path.abspath(a.res)), 'runs'))


def supplementary(R, runs):
    """Supplementary metrics defined after the arm-1 runs (not pre-registered criteria)."""
    import glob, re
    import numpy as np
    print('\n## S1/S2 (supplementary): Epot(post) - Epot(pre) at the same r_XH bin, kcal/mol')
    print('| metric | system | arm | n | median dE | mean dE | ref median | ref mean |')
    print('|---|---|---|---|---|---|---|---|')
    for key, arm in (('arm1', 'react'), ('arm1c', 'constant')):
        for sysn in ('cl_w30', 'h3o_w30'):
            for met in (('cycles', 'S1 react form events'), ('s2', 'S2 geometric crossings')):
                if met[0] == 'cycles' and key == 'arm1c': continue
                c = [x for k, r in R.get(key, {}).items() if k.startswith(sysn) for x in r.get(met[0], [])]
                if not c: continue
                d = [x['dE'] for x in c]; ref = [y for x in c for y in x['ref']]
                print(f"| {met[1]} | {sysn} | {arm} | {len(d)} | {st.median(d):+.2f} | {st.mean(d):+.2f} | {st.median(ref):+.2f} | {st.mean(ref):+.2f} |")
    print('\n## NVE drift by time step (react; 0.125 = main arm2), kcal/mol/ps; in brackets the slope without rows |dEtot| > 10 kcal/mol')
    ev = re.compile(r'REACT bond (formed|broken): \S+ \(t = ([-+\d.]+) fs\)')
    rows_out = []
    for tag, dt in (('nve_dt0.25', 0.25), ('nve', 0.125), ('nve_dt0.0625', 0.0625)):
        for d in sorted(glob.glob(f'{runs}/{tag}/*')):
            name = os.path.basename(d)
            if not name.endswith('react') and tag != 'nve': continue
            f = glob.glob(f'{d}/**/*.md.csv', recursive=True)
            if not f: continue
            rr = [r for r in (l.split(';') for l in open(f[0], encoding='utf-8-sig').read().splitlines()[1:]) if len(r) >= 16]
            t = np.array([float(r[1]) for r in rr]); e = np.array([float(r[6]) for r in rr]) * 627.5094740631
            de = np.diff(e); de_c = np.where(np.abs(de) > 10, 0.0, de); ec = np.concatenate([[0], np.cumsum(de_c)])
            log = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{d}/md.log', errors='replace').read())
            br = [float(m.group(2)) for m in ev.finditer(log) if m.group(1) == 'broken']
            # Etot change inside +-1 fs of every 'bond broken' event (windows merged), per event
            tm = t[1:] * 1000; inb = np.zeros(len(tm), bool)
            for tb in br: inb |= np.abs(tm - tb) <= 1.0
            rows_out.append((name, dt, t[-1], np.polyfit(t, e, 1)[0], np.polyfit(t, ec, 1)[0], len(br), de[inb].sum(), de[~inb].sum()))
    print('| run | dt fs | t_end ps | drift | drift w/o steps > 10 | breaks | sum dEtot within +-1 fs of breaks | sum elsewhere |')
    print('|---|---|---|---|---|---|---|---|')
    for r in rows_out:
        print(f"| {r[0]} | {r[1]} | {r[2]:.2f} | {r[3]:+.2f} | ({r[4]:+.2f}) | {r[5]} | {r[6]:+.1f} | {r[7]:+.1f} |")


if __name__ == '__main__':
    main()
