#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 9, 2026, RWP8 Q9; AI-generated, machine-tested only).
"""Acceptance A6 of Q9: react_undo_energy_consistent acts in react mode only, so every structure of the GMTKN55 subsets
of test_cases/revgfnff_q5/q5_sets.py (562) gives the printed b2 single-point energy of the reference binary unchanged.
Runs q5_sets.py with the extra arm 'b2_undo' (new binary, switch on, no react) and 'b2' on --ref-curcuma, then compares
the energies structure by structure (equal = the same printed value).
usage: python3 q9_sets.py --curcuma NEW --ref-curcuma REF [--jobs 8] [--out DIR]
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q5'))
import q5_sets  # noqa: E402

q5_sets.ARMS['b2_undo'] = ['-method', 'revgfnff', '-gfnff.react_undo_energy_consistent', 'true']

if __name__ == '__main__':
    out = f'{HERE}/sets'
    if '--out' in sys.argv:
        out = sys.argv[sys.argv.index('--out') + 1]
    else:
        sys.argv += ['--out', out]
    if '--arms' not in sys.argv:
        sys.argv += ['--arms', 'b2,b2_undo']
    q5_sets.main()
    cache = json.load(open(f'{out}/energies.json'))
    by = {}
    for k, e in cache.items():
        name, arm = k.split('|')[0], k.split('|')[1]
        by.setdefault(name, {})[arm] = e
    pairs = [(n, v['b2'], v['b2_undo']) for n, v in by.items() if 'b2' in v and 'b2_undo' in v]
    same = sum(1 for _, a, b in pairs if a is not None and a == b)
    diff = [(n, a, b) for n, a, b in pairs if a is None or a != b]
    print(f'A6: {len(pairs)} structures, equal {same}, different or failed {len(diff)}')
    for n, a, b in diff[:20]:
        print('  ', n, a, b)
