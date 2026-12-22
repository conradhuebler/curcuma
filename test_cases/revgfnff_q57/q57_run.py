#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q57; AI-generated, machine-run only, not reviewed). Runs q57_hbdump on the 22 AB geometries of Q49/Q54.
import os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); Q54 = os.path.join(os.path.dirname(HERE), 'revgfnff_q54')
sys.path.insert(0, Q54)
from q54_common import OLD, NEW
TAGS = list(OLD) + list(NEW)
os.makedirs(f'{HERE}/runs', exist_ok=True)
for m in ('gfnff', 'revgfnff'):
    for t in TAGS:
        d = f'{HERE}/runs/{t}_{m}'; os.makedirs(d, exist_ok=True)
        src = f'{Q54}/runs_models/{t}/ab_{m}/in.xyz'
        open(f'{d}/in.xyz', 'w').write(open(src).read())
        p = subprocess.run([f'{HERE}/q57_hbdump', m, 'in.xyz'], cwd=d, capture_output=True, text=True)
        out = [l[l.index('#total'):] if '#total' in l else l for l in p.stdout.splitlines() if '#total' in l or re.match(r'^\d+,\d+,\d+,', l) or l.startswith('i,j,k')]
        open(f'{HERE}/runs/{t}_{m}.csv', 'w').write('\n'.join(out) + '\n')
        print(m, t, p.returncode, len(out) - 2)
