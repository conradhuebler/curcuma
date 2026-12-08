#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 9, 2026, RWP8 Q9; AI-generated, machine-tested only).
"""Acceptance A4 of Q9: the react NVT protocol of Q5 A6 (test_cases/revgfnff_q5/q5_md.py: cl_w30 / h3o_w30, 2000 K,
2 ps, csvr 10 fs, harmonic spheric wall, dt 0.25 fs, ensemble + proton assignment, disp_c6_fused false, seeds 42-44)
with the arms 'off' and 'undo' (-gfnff.react_undo_energy_consistent true). Collapse as in q5_md.py; per run also the sum
of the logged 'REACT rebuild' dE_jump (kcal/mol) and the number of rebuilds.
usage: python3 q9_nvt.py --curcuma BIN --structs ../revgfnff_q7/structs [--jobs 6] [--out DIR]
"""
import json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q5'))
import q5_md  # noqa: E402

q5_md.ARMS['undo'] = ['-gfnff.react_undo_energy_consistent', 'true']
JUMP = re.compile(r'REACT rebuild #\d+: \d+ bonds, dE_jump = (-?[\d.]+(?:e[-+]?\d+)?) Eh')

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/nvt']
    if '--arms' not in sys.argv:
        sys.argv += ['--arms', 'off,undo']
    out = sys.argv[sys.argv.index('--out') + 1]
    q5_md.main()
    res = json.load(open(f'{out}/md_results.json'))
    tot = {}
    for r in res:
        txt = open(f"{r['dir']}/md.log", errors='replace').read()
        j = [float(x) * 627.5094740631 for x in JUMP.findall(txt)]
        r['n_rebuild'], r['sum_jump_kcal'] = len(j), sum(j)
        t = tot.setdefault(r['arm'], [0, 0.0, 0, 0.0])
        t[0] += len(j); t[1] += sum(j); t[2] += int(r['collapse']); t[3] += sum(abs(x) for x in j)
        print(f"{r['sys']:8s} {r['arm']:5s} seed {r['seed']} collapse {r['collapse']} rebuilds {len(j):5d} sum dE_jump {sum(j):+8.2f} kcal/mol")
    for arm, (n, s, c, a) in tot.items():
        print(f"arm {arm}: collapses {c}, rebuilds {n}, sum dE_jump {s:+.2f} kcal/mol, sum |dE_jump| {a:.2f} kcal/mol")
    json.dump(res, open(f'{out}/md_results_q9.json', 'w'), indent=1)
