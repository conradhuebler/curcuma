#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q56; AI-generated, machine-run only, not reviewed).
"""Q56 K-e: the 22 counter-examples of q56_structs.py (runs/ke.json), arms gfnff and revgfnff: switch off, switch on, and
switch on with the contact guard off (-gfnff.frag_charge_counterion_s_max 1.0, information). Expectations ION / SAME / GUARD
as defined in q56_structs.py and PREREG.md.      usage: python3 q56_ke.py --bin BIN       -> runs/ke_result.json"""
import argparse, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, f'{HERE}/../revgfnff_q55')
os.environ.setdefault('Q55_RUNS', f'{HERE}/runs')
import q55_lib as L  # noqa: E402

ap = argparse.ArgumentParser(); ap.add_argument('--bin', required=True); a = ap.parse_args()
man = json.load(open(f'{HERE}/runs/ke.json'))
SW = ['-gfnff.frag_charge_counterion', 'true']
MODES = {'off': [], 'on': SW, 'on_noguard': SW + ['-gfnff.frag_charge_counterion_s_max', '1.0']}
ION = {'F': -1, 'Cl': -1, 'Br': -1, 'I': -1, 'Li': 1, 'Na': 1, 'K': 1, 'Rb': 1, 'Cs': 1}
jobs = [(k, m, mode) for k in man for m in ('gfnff', 'revgfnff') for mode in MODES]
with ThreadPoolExecutor(8) as ex:
    res = list(ex.map(lambda j: L.sp(os.path.abspath(a.bin), man[j[0]]['file'], man[j[0]]['Q'], ['-method', j[1]] + MODES[j[2]]), jobs))
R = dict(zip(jobs, res)); out = {}; npass = 0
for k, v in man.items():
    at, X = L.rxyz(v['file'])
    iso = [f[0] for f in L.fragments(at, X) if len(f) == 1 and at[f[0]] in ION]
    for m in ('gfnff', 'revgfnff'):
        off, on, ng = R[(k, m, 'off')], R[(k, m, 'on')], R[(k, m, 'on_noguard')]
        dE = (on['E'] - off['E']) * L.EH2KCAL; dEng = (ng['E'] - off['E']) * L.EH2KCAL
        ions = {f'{at[i]}{i + 1}': round(on['q'][i], 4) for i in range(len(at)) if at[i] in ION}
        if v['expect'] == 'ION':
            ok = bool(iso) and all(abs(on['q'][i] - ION[at[i]]) <= 0.01 for i in iso)
        elif v['expect'] == 'SAME':
            ok = on['md5'] == off['md5']
        else:
            ok = abs(dEng) <= 1.0 or abs(dE) <= 0.25 * abs(dEng)
        npass += ok
        out[f'{k}|{m}'] = dict(expect=v['expect'], ok=bool(ok), dE=dE, dE_noguard=dEng, ions=ions, same=on['md5'] == off['md5'], same_noguard=ng['md5'] == off['md5'])
        print(f"{'PASS' if ok else 'FAIL'} {k:20s} {m:9s} {v['expect']:5s} dE {dE:+9.3f} (guard off {dEng:+9.3f}) same {on['md5'] == off['md5']}  ions {ions}")
print(f'K-e: {npass} of {len(out)}')
json.dump(dict(binary=a.bin, md5=L.md5(a.bin), n_pass=npass, n=len(out), res=out), open(f'{HERE}/runs/ke_result.json', 'w'), indent=1)
