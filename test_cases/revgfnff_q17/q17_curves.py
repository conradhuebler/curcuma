#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q17; AI-generated, machine-run only, not reviewed).
"""Q17 curves = ../revgfnff_q16/q16_curves.py (imported unchanged, protocol of q15_models.py) with one extra arm part:
Xh = -gfnff.rev_well_tail_match_skip_h true. Run directories runs_curves/ here.
usage: python3 q17_curves.py BIN --arms gfnff,b2+Xh,B0+Xh [--jobs 8] [--out q17_curves.json]
       python3 q17_curves.py --eval --arms b2+Xh,B0+Xh [--json q17_curves.json]   (q16_curves_eval.py with the Q15 metric)"""
import importlib.util, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); Q16 = os.path.join(HERE, '..', 'revgfnff_q16')


def load(name):
    s = importlib.util.spec_from_file_location(name, f'{Q16}/{name}.py'); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


XH = ['-gfnff.rev_well_tail_match_skip_h', 'true']
if '--eval' in sys.argv:
    sys.argv.remove('--eval'); E = load('q16_curves_eval'); E.HERE = HERE
    if '--json' not in sys.argv: sys.argv += ['--json', 'q17_curves.json']
    E.main()
else:
    C = load('q16_curves'); C.HERE = HERE; _flags = C.flags

    def flags(arm):
        parts = arm.split('+'); xh = 'Xh' in parts
        f, react = _flags('+'.join(p for p in parts if p != 'Xh'))
        return (f + XH if xh else f), react
    C.flags = flags
    if '--out' not in sys.argv: sys.argv += ['--out', 'q17_curves.json']
    C.main()
