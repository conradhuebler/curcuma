#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43 preparation; AI-generated, machine-run only, not reviewed).
"""Parse the printed 'FRAGENS plan change' lines of existing react MD logs (Q24a, Q19a/d) and classify each plan change by
the weight of the variants that enter (now, printed with 3 decimals) and leave (weight at the previous printed plan line,
which is the last time the set was printed; weights between two plan lines are not in the log).
usage: python3 q43_plan_parse.py OUT.json LOG [LOG ...]"""
import json, re, sys
ANSI = re.compile(r'\x1b\[[0-9;]*m')
PL = re.compile(r'FRAGENS plan change #(\d+): (\d+) -> (\d+) variant\(s\), dE_jump = (\S+)')
VAR = re.compile(r'\[(a,[^ ]+) w ([0-9.]+)\]')
EH = 627.5094740631


def parse(path):
    out, prev = [], None
    with open(path, errors='replace') as fh:
        for line in fh:
            if 'FRAGENS plan change' not in line:
                continue
            line = ANSI.sub('', line)
            m = PL.search(line)
            if not m:
                continue
            de = float('nan') if m.group(4) == 'n/a' else float(m.group(4)) * EH
            now = {k: float(w) for k, w in VAR.findall(line)}
            rec = {'n': int(m.group(1)), 'de': de, 'nv': len(now)}
            if prev is not None:
                ent = [k for k in now if k not in prev]
                lea = [k for k in prev if k not in now]
                rec['w_enter'] = sum(now[k] for k in ent)
                rec['w_leave_prev'] = sum(prev[k] for k in lea)
                rec['n_enter'], rec['n_leave'] = len(ent), len(lea)
                gnow = {k.split('|')[0] for k in now}; gprev = {k.split('|')[0] for k in prev}
                rec['grouping_changed'] = gnow != gprev
                # charge-only change: same groupings, other charge vectors
                rec['kind'] = 'grouping' if gnow != gprev else 'placement'
            prev = now
            out.append(rec)
    return out


if __name__ == '__main__':
    res = {p: parse(p) for p in sys.argv[2:]}
    json.dump(res, open(sys.argv[1], 'w'))
    n = sum(len(v) for v in res.values())
    print(f'{len(res)} logs, {n} plan lines')
