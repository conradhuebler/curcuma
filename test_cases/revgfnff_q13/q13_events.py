#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q13; AI-generated, machine-run only, not reviewed).
"""Q13 task 1: attribute every variant react rebuild of the NVE logs (q13_md.py --diag, CURCUMA_REACT_EVENTLOG=1,
CURCUMA_ANIONHYB_LOG=1) to its event and instance.

Per step (block between two printed MD rows) the REACT_EV lines of variants (tag V<address>) are matched in order to the
'FRAGENS variant react rebuild' lines of the same step (both are emitted in variant order); each REACT_EV is followed by
its REACT_EVT line (dE and per-term parts, kJ/mol). Per event: instance, kind, pair, s, c, weight, dE (kcal/mol), Coulomb
part, whether the instance printed an ANIONHYB line with cand 1 (rule fired) in its last topology build before the event,
and the number of MD steps since the instance's previous REACT_EV/ANIONHYB line (a lower bound of its idle time:
instances of weight 0 are not evaluated) and whether a plan change was logged in the same step.
usage: python3 q13_events.py RUNDIR [--min 2.0]
"""
import argparse, glob, os, re, sys

K = 627.5094740631
KJ = 4.184
STRIP = re.compile(r'\x1b\[[0-9;]*m')
ROW = re.compile(r'^\s+\d+\.\d{6}\s+-?\d+\.\d+\s+-?\d+\.\d+')


def events(path, thr):
    step = 0; last_seen = {}; fired = {}; out = []; pend = []; plan_step = -1
    lines = STRIP.sub('', open(path, errors='replace').read()).splitlines()
    for i, l in enumerate(lines):
        if ROW.match(l):
            step += 1; pend = []; continue
        if l.startswith('ANIONHYB V') or l.startswith('ANIONHYB M'):
            f = l.split(); inst = f[1]; fired[inst] = (' cand 1 ' in l and int(f[f.index('hyb') + 1]) == 3); last_seen[inst] = step
        elif l.startswith('REACT_EV ') and ' V0x' in l:
            f = l.split(); inst = f[-1]
            evt = None   # its REACT_EVT line follows after warnings/solver lines, before the next REACT_EV
            for l2 in lines[i + 1:i + 60]:
                if l2.startswith('REACT_EVT'): evt = l2.split(); break
                if l2.startswith('REACT_EV ') or ROW.match(l2): break
            pend.append({'inst': inst, 'kind': f[1], 'pair': f'{f[2]}-{f[3]}', 'Z': f'{f[4]}-{f[5]}', 's': float(f[6]), 'c': float(f[7]),
                         'idle': step - last_seen.get(inst, -10**9), 'fired_before': fired.get(inst),
                         'dE_evt': float(evt[1]) / KJ if evt else None, 'coul': float(evt[8]) / KJ if evt else None,
                         'bond': float(evt[2]) / KJ if evt else None})
            last_seen[inst] = step
        elif 'FRAGENS plan change' in l:
            plan_step = step
        elif 'FRAGENS variant react rebuild' in l:
            m = re.search(r'\(\+(\d+) -(\d+) bonds\), weight ([0-9.]+), dE_jump = (\S+) Eh', l)
            if not m or m.group(4) == 'nan':
                if pend: pend.pop(0)
                continue
            d = float(m.group(4)) * K; w = float(m.group(3))
            ev = pend.pop(0) if pend else {}
            ev.update(step=step, t_fs=step * 0.25, w=w, dE=d, plan_same_step=(plan_step == step))
            if abs(d) >= thr: out.append(ev)
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('rundir'); ap.add_argument('--min', type=float, default=2.0)
    a = ap.parse_args()
    for p in sorted(glob.glob(f'{a.rundir}/*/nve/nve.log')):
        ev = events(p, a.min)
        run = p.split('/')[-3]
        print(f'{run}: {len(ev)} variant rebuilds with |dE| >= {a.min} kcal/mol')
        for e in ev:
            print(f'  t {e["t_fs"]:7.2f} {e.get("inst", "?"):>16s} {e.get("kind", "?"):22s} {e.get("pair", ""):>7s} Z {e.get("Z", ""):5s} s {e.get("s", float("nan")):.4f} '
                  f'c {e.get("c", float("nan")):.4f} w {e["w"]:.3f} dE {e["dE"]:+7.2f} (evt {e.get("dE_evt") or float("nan"):+7.2f}, coul {e.get("coul") or float("nan"):+7.2f}, '
                  f'bond {e.get("bond") or float("nan"):+6.2f}) idle>= {e.get("idle", -1)} steps, fired_before {e.get("fired_before")}, plan change same step {e["plan_same_step"]}')


if __name__ == '__main__':
    main()
