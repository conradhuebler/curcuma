#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q45; AI-generated, machine-run only, not reviewed).
"""Q45 extra: rev_share_onium_counterion on the two Q34 K1 radical pairs (H3O + H, NH4 + H at 6 A, q 0, spin 0), where the
modes act (none of the 20 structures of q45_parity.py is touched by them). Per mode: CPU, -gpu cuda (strict false/true),
same two-frame batch protocol as q45_parity.py. Prints acts vs off, |dE|/|dg| CPU-GPU, fallback lines, strict exit code."""
import json, math, os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q45_parity as Q  # noqa: E402

h3o = [('O', 0, 0, 0), ('H', 0.93, 0, 0.32), ('H', -0.465, 0.8054, 0.32), ('H', -0.465, -0.8054, 0.32), ('H', 0, 0, -6.0)]
s = 1.03 / math.sqrt(3)
nh4 = [('N', 0, 0, 0)] + [('H', a * s, b * s, c * s) for a, b, c in ((1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1))] + [('H', 0, 0, -6.0)]
binary = os.path.abspath(sys.argv[1])
tmp = tempfile.mkdtemp(dir=HERE + '/runs'); out = {}
for name, at in (('H3O+H', h3o), ('NH4+H', nh4)):
    p = f'{tmp}/{name}.xyz'; Q.write2(at, p, 7)
    for mode in ('off', 'any_q', 'any_neutral'):
        args = Q.RV + [Q.G + 'rev_share_onium_counterion', mode]
        r = {m: Q.run(binary, p, 0, 0, args, m, tmp) for m in ('cpu', 'gpu', 'strict')}
        out[(name, mode)] = r
for name in ('H3O+H', 'NH4+H'):
    for mode in ('off', 'any_q', 'any_neutral'):
        r = out[(name, mode)]; de, dg = Q.diff(r['cpu']['frames'], r['gpu']['frames'])
        ae, _ = Q.diff(r['cpu']['frames'], out[(name, 'off')]['cpu']['frames'])
        print(f'{name} {mode:12s} acts dE {ae:.3e} Eh; CPU-GPU dE {de:.2e} dg {dg:.2e}; GPU_Total frames {r["gpu"]["gputot"]}; '
              f'fallback lines {len(r["gpu"]["fb"])}; strict rc {r["strict"]["rc"]}')
