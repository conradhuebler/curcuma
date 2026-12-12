#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q15; AI-generated, machine-run only, not reviewed).
"""Energy-term split of the PA change of V1a and V1k on the 20 hold-out-3 N/P species (reported, not counted).
dPA_term(arm) = [E_term(HA) - E_term(A)]_arm - [E_term(HA) - E_term(A)]_off, kcal/mol, from the verbosity-3 decomposition tables of
the F1.24 runs (off, V1a: ../revgfnff_q2b_evb/f124_holdout3_eval_runs) and of q15_pa.py (runs_pa/V1a = V1k). The sum over the terms equals
the total PA change to the printed precision. usage: python3 q15_terms.py > q15_terms.out"""
import glob, os, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
F124 = os.path.join(HERE, '..', 'revgfnff_q2b_evb', 'f124_holdout3_eval_runs')
K = 627.5094740631
ROW = re.compile(r'^\[RESULT\]\s+([A-Za-z][A-Za-z0-9 ()\-]*?)\s+([-+]\d+\.\d{6,})\s', re.M)
TOT = re.compile(r'Final Energy: (-?\d+\.\d+) Eh')


def terms(p):
    t = open(p, errors='replace').read(); d = {}
    i = t.rfind('Energy Decomposition')
    for m in ROW.finditer(t[i:]): d.setdefault(m.group(1).strip(), float(m.group(2)))
    d['TOTAL'] = float(TOT.findall(t)[-1]); return d


def main():
    keys = sorted({os.path.basename(p)[:-2] for p in glob.glob(f'{HERE}/runs_pa/off/*_A')})
    acc = {'V1a': {}, 'V1k': {}}; per = []
    for k in keys:
        src = {'off': f'{F124}/off', 'V1a': f'{F124}/V1a', 'V1k': f'{HERE}/runs_pa/V1a'}
        T = {arm: {r: terms(f'{d}/{k}_{r}/out.log') for r in ('A', 'HA')} for arm, d in src.items()}
        row = {}
        for arm in ('V1a', 'V1k'):
            for name in T['off']['A']:
                pa = lambda a: T[a]['HA'].get(name, 0.0) - T[a]['A'].get(name, 0.0)
                v = (pa(arm) - pa('off')) * K; acc[arm].setdefault(name, []).append(v); row[(arm, name)] = v
        per.append((k, row))
    names = [n for n in acc['V1a'] if max(abs(np.mean(acc['V1a'][n])), abs(np.mean(acc['V1k'][n])), max(map(abs, acc['V1a'][n]))) > 1e-4]
    print(f'n = {len(keys)} species (hold-out 3 N/P); mean dPA per term (kcal/mol), max |dPA| in brackets')
    for n in names:
        print(f'  {n:22s} V1a {np.mean(acc["V1a"][n]):+8.3f} [{max(map(abs, acc["V1a"][n])):7.3f}]   V1k {np.mean(acc["V1k"][n]):+8.3f} [{max(map(abs, acc["V1k"][n])):7.3f}]')
    print('per species TOTAL dPA V1a / V1k / Bond(V1a) / Dihedral(V1a) / Dihedral(V1k):')
    for k, row in per:
        print(f'  {k:28s} {row[("V1a", "TOTAL")]:+8.2f} {row[("V1k", "TOTAL")]:+8.2f} {row.get(("V1a", "Bond"), 0):+8.2f} '
              f'{row.get(("V1a", "Dihedral"), 0):+7.2f} {row.get(("V1k", "Dihedral"), 0):+7.2f}')


if __name__ == '__main__':
    main()
