#!/usr/bin/env python3
# Claude Generated (Dec 2026, RWP-Q Q54). Start geometries (water on the N lone pair) of the 16 new complexes -> start/ (or start_alt/ with --tilt).
import sys, numpy as np
from q54_common import *
import q49_build as B
def acc(sym, X, smi):
    Ns = [i for i, s in enumerate(sym) if s == 'N']
    noH = [i for i in Ns if not any(sym[b] == 'H' for b in B.nbrs(sym, X, i))]
    return (noH or Ns)[0]          # N without H if there is one (imidazole N3, pyrimidine, pyridazine, pyridine type, nitrile, N-methylimine), else the first N
def build(smi, tilt):
    sym, X = B.monomer(smi); a = acc(sym, X, smi); nb = B.nbrs(sym, X, a)
    u = [(X[b] - X[a]) / np.linalg.norm(X[b] - X[a]) for b in nb]; d = -np.sum(u, axis=0); d /= np.linalg.norm(d)
    t = np.cross(d, [0.3, 0.5, 0.8]); t /= np.linalg.norm(t)
    if tilt:
        c, s = np.cos(np.radians(tilt)), np.sin(np.radians(tilt)); d = c * d + s * t; d /= np.linalg.norm(d); t = np.cross(d, [0.3, 0.5, 0.8]); t /= np.linalg.norm(t)
    Hw = X[a] + 1.95 * d; Ow = Hw + 0.97 * d; ang = np.radians(104.5); H2 = Ow + 0.97 * (-np.cos(ang) * d + np.sin(ang) * t)
    return sym + ['H', 'O', 'H'], np.vstack([X, Hw, Ow, H2]), a
alt = '--tilt' in sys.argv; out = f'{HERE}/{"start_alt" if alt else "start"}'; os.makedirs(out, exist_ok=True)
for nm, (smi, cl) in NEW.items():
    S, Y, a = build(smi, 25.0 if alt else 0.0); n = len(S)
    dmin = min(np.linalg.norm(Y[i] - Y[j]) for i in range(n - 3) for j in range(n - 3, n) if not (i == a and j == n - 3))
    Q.write_xyz(f'{out}/{nm}.xyz', S, Y, f'acceptor atom {a + 1} ({S[a]}), water = last 3 atoms (H O H), start H...A 1.95')
    print(f'{nm:22s} {cl:8s} atoms {n:2d} acceptor {S[a]}{a + 1} nbrs {len(B.nbrs(S, Y, a)) - 1 if False else ""} min other contact {dmin:.2f}')
