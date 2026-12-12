#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q17 K4; uses gate() and frame() of ../revgfnff_q16/q16_fd.py; AI-generated, machine-run only, not reviewed).
"""K4 (Q17): FD gate of the assembled surface for Xh = rev_well_tail_match_skip_h true. Cases as pre-registered: b2 + Xh at CH3NH2 f = 1.00 and
1.20, CH3NH- f = 1.25; B0 + Xh at CH3NH2 f = 1.20 (fresh); b2 + Xh at BH76 fch3fts (q -1) and AHB21 3B (HF). Gate 1e-6 Eh/A, h = 1e-4 A.
usage: python3 q17_fd.py BIN > q17_fd.out"""
import importlib.util, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); Q16 = os.path.join(HERE, '..', 'revgfnff_q16'); sys.path.insert(0, Q16)
_s = importlib.util.spec_from_file_location('q16_fd', f'{Q16}/q16_fd.py'); F = importlib.util.module_from_spec(_s); _s.loader.exec_module(F)
F.HERE = HERE
XH = ['-gfnff.rev_well_tail_match_skip_h', 'true']
GM = os.path.join(HERE, '..', 'GMTKN55-testset')


def gm(path):
    L = open(f'{GM}/{path}/struc.xyz').read().splitlines(); n = int(L[0]); rows = [l.split() for l in L[2:2 + n]]
    q = int(open(f'{GM}/{path}/.CHRG').read().split()[0]) if os.path.exists(f'{GM}/{path}/.CHRG') else 0
    return [r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows]), q


def main():
    b = os.path.abspath(sys.argv[1]); os.makedirs(f'{HERE}/runs_fd', exist_ok=True)
    st = ['-method', 'revgfnff', *XH]
    cases = [('b2+Xh', st, 'ch3nh2', 1.00), ('b2+Xh', st, 'ch3nh2', 1.20), ('b2+Xh', st, 'ch3nh_m', 1.25),
             ('B0+Xh', F.REACT + F.B0 + XH, 'ch3nh2', 1.20), ('b2+Xh', st, 'BH76/fch3fts', None), ('b2+Xh', st, 'AHB21/3B', None)]
    print(f'binary {b}; h = 1e-4 A, all coordinates; gate 1e-6 Eh/A')
    ok = True
    for name, fl, sp, f in cases:
        if f is None:
            sym, Xg, q = gm(sp)
        else:
            (sym, Xg), q = F.frame(sp, f), F.META[sp]['charge']
        dev, gmax = F.gate(b, fl, sym, Xg, f'{sp.replace("/", "_")}_{f}', q)
        ok &= dev <= 1e-6
        print(f'{name:8s} {sp:13s} f {f if f is not None else "-":>4}  max|ana-FD| {dev:.2e} Eh/A  max|g| {gmax:.4f}  {"pass" if dev <= 1e-6 else "FAIL"}')
    print('K4', 'met' if ok else 'not met')


if __name__ == '__main__':
    main()
