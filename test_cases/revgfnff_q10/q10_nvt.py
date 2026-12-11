#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP8 Q10; AI-generated, machine-tested only).
"""Acceptance A4 of Q10: the react NVT protocol of Q5 A6 / Q9 A4 (test_cases/revgfnff_q9/q9_nvt.py, which wraps
test_cases/revgfnff_q5/q5_md.py: cl_w30 / h3o_w30, 2000 K, 2 ps, csvr 10 fs, harmonic spheric wall, dt 0.25 fs, ensemble +
proton assignment, seeds 42-44) with the arms 'off', 'cc' (-gfnff.react_corner_consistent true) and 'ccue' (cc plus
react_undo_energy_consistent). Collapse, sum of the logged dE_jump and the number of rebuilds as in q9_nvt.py; a stop on
the react_frag_variant_limit guard is listed per run.
usage: python3 q10_nvt.py --curcuma BIN --structs ../revgfnff_q7/structs [--jobs 6] [--out DIR]
"""
import os, re, runpy, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q5'))
import q5_md  # noqa: E402

q5_md.ARMS['cc'] = ['-gfnff.react_corner_consistent', 'true']
q5_md.ARMS['ccue'] = ['-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
LIMIT = re.compile(r'exceed react_frag_variant_limit')

if __name__ == '__main__':
    if '--out' not in sys.argv:
        sys.argv += ['--out', f'{HERE}/nvt']
    if '--arms' not in sys.argv:
        sys.argv += ['--arms', 'off,cc,ccue']
    out = sys.argv[sys.argv.index('--out') + 1]
    sys.modules['q5_md'] = q5_md
    runpy.run_path(os.path.join(HERE, '..', 'revgfnff_q9', 'q9_nvt.py'), run_name='__main__')
    import json
    for r in json.load(open(f'{out}/md_results_q9.json')):
        txt = open(f"{r['dir']}/md.log", errors='replace').read()
        if LIMIT.search(txt):
            print(f"variant-limit stop: {r['sys']} {r['arm']} seed {r['seed']} t_end {r['t_end_ps']:.3f} ps")
