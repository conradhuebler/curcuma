#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q26; AI-generated, machine-run only, not reviewed).
"""Frame choice and cluster/scan geometry of Q26 exactly as PREREG.md. Writes frames/ (xyz per cluster and r) and q26_frames.json."""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q19'))
from q19_analyse import frames  # noqa: E402
Q24 = os.path.join(HERE, '..', 'revgfnff_q24', 'runs_a')
GRID = [round(1.40 + 0.05 * k, 2) for k in range(11)]
NW = 5


def classify(sym, X):
    """returns None if not eligible else dict(n_HN, waters(list of (O,H,H)))"""
    n = len(sym); r = float(np.linalg.norm(X[0] - X[1]))
    if not (1.38 <= r <= 1.50): return None
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    Hs = [i for i in range(n) if sym[i] == 'H']
    near = lambda a: [h for h in Hs if D[a, h] < 1.25]
    if len(near(0)) != 1 or len(near(1)) != 3: return None
    own = set(near(0)) | set(near(1)); waters = []
    Os = [i for i in range(n) if sym[i] == 'O']
    if len(Os) != 25: return None
    for o in Os:
        h = near(o)
        if len(h) != 2: return None
        waters.append((o, *h))
    used = own | {h for w in waters for h in w[1:]}
    if len(used) != len(Hs): return None
    wh = [h for w in waters for h in w[1:]]
    nhn = sum(1 for h in wh if D[0, h] < 2.3)
    return dict(n_HN=nhn, waters=waters, D0=D[0], r=r)


def main():
    elig = []  # (T, seed, k)
    info = {}
    for T in (800, 1000):
        for s in range(100, 130):
            tr = f'{Q24}/mamide_w25_B0_s{s}_nvt{T}/input.snapshots/input.trj.xyz'
            for k, (sym, X) in enumerate(frames(tr)):
                if k < 100: continue
                c = classify(sym, X)
                if c: elig.append((T, s, k)); info[(T, s, k)] = c['n_HN']
    strat = lambda n: 0 if n <= 1 else (1 if n == 2 else 2)
    S = {0: [], 1: [], 2: []}
    for key in sorted(elig): S[strat(info[key])].append(key)
    print('eligible frames per stratum (n_HN<=1, 2, >=3):', [len(S[i]) for i in range(3)], 'of', len(elig), 'eligible')
    print('eligible runs per stratum:', [len({(a, b) for a, b, _ in S[i]}) for i in range(3)])
    rng = np.random.default_rng(26); chosen = []; left = {}
    for i in range(3):
        L = list(S[i]); rng.shuffle(L); pick = []
        for key in L:
            if all((key[0], key[1]) != (p[0], p[1]) for p in pick): pick.append(key)
            if len(pick) == 2: break
        chosen += [(i, p) for p in pick]
    print('chosen:', chosen)
    os.makedirs(f'{HERE}/frames', exist_ok=True); meta = []
    for ci, (st, (T, s, k)) in enumerate(chosen):
        tr = f'{Q24}/mamide_w25_B0_s{s}_nvt{T}/input.snapshots/input.trj.xyz'
        sym, X = list(frames(tr))[k]; c = classify(sym, X)
        wd = sorted(c['waters'], key=lambda w: min(c['D0'][a] for a in w))[:NW]
        keep = [0, 1] + [h for h in range(len(sym)) if sym[h] == 'H' and (c['D0'][h] < 1.25 or np.linalg.norm(X[h] - X[1]) < 1.25)]
        keep = sorted(set(keep)); amideH = [h for h in keep if sym[h] == 'H' and c['D0'][h] < 1.25][0]
        for w in wd: keep += list(w)
        keep = sorted(set(keep)); idx = {a: i for i, a in enumerate(keep)}
        cs = [sym[a] for a in keep]; CX = X[keep]
        u = CX[idx[1]] - CX[0]; u /= np.linalg.norm(u)
        moved = [idx[1]] + [idx[h] for h in keep if sym[h] == 'H' and np.linalg.norm(X[h] - X[1]) < 1.25]
        meta.append(dict(cluster=ci, stratum=st, T=T, seed=s, frame=k, r0=c['r'], n_HN=c['n_HN'], natoms=len(keep), moved=moved,
                         wdist=[round(float(min(c['D0'][a] for a in w)), 3) for w in wd]))
        for r in GRID:
            Y = CX.copy(); Y[moved] += (r - np.linalg.norm(CX[idx[1]] - CX[0])) * u
            with open(f'{HERE}/frames/c{ci}_r{r:.2f}.xyz', 'w') as f:
                f.write(f'{len(cs)}\nq26 c{ci} T{T} s{s} frame{k} r={r:.2f}\n' + ''.join(f'{a} {x:.8f} {y:.8f} {z:.8f}\n' for a, (x, y, z) in zip(cs, Y)))
    json.dump(dict(grid=GRID, clusters=meta, eligible_per_stratum=[len(S[i]) for i in range(3)]), open(f'{HERE}/q26_frames.json', 'w'), indent=1)
    for m in meta: print(m)


if __name__ == '__main__':
    main()
