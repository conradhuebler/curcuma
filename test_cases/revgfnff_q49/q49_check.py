#!/usr/bin/env python3
# Claude Generated (Dec 2026, RWP-Q Q49). Acceptance check of the optimised complexes (PREREG rule): H...A < 2.3 A and no other water H closer than 2.6 A to a non-acceptor heavy atom.
import sys, numpy as np
from q49_orca import NAMES, HERE, read_xyz, acceptor_index
alt = sys.argv[1] if len(sys.argv) > 1 else 'runs_opt'
for n in NAMES:
    try: sym, X = read_xyz(f'{HERE}/{alt}/{n}/inp.xyz')
    except Exception as e: print(n, 'missing'); continue
    ia = acceptor_index(n); nw = len(sym) - 3; hs = [nw, nw + 2]
    dA = [np.linalg.norm(X[h] - X[ia]) for h in hs]; hb = int(np.argmin(dA))
    other = min([np.linalg.norm(X[h] - X[i]) for h in hs for i in range(nw) if sym[i] != 'H' and i != ia], default=9.9)
    oh = min([np.linalg.norm(X[h] - X[i]) for h in hs for i in range(nw) if i != ia and sym[i] in 'NO'], default=9.9)
    ok = dA[hb] < 2.3 and other > 2.6
    print(f'{n:10s} H...A {dA[hb]:.3f} (other water H {max(dA):.2f}) closest water H to other heavy atom {other:.2f}  {"ACCEPT" if ok else "REJECT"}')
