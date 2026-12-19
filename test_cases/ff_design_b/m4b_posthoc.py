#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, design study B). POST HOC to M4 (not pre-registered): (1) how distorted is the PDMAEMA
# cluster, (2) does a saturating sigma count (erf, as the GFN-FF coordination number) read the formal charges there and
# on the hold-out species. Radii: the fitted P radii of M4 (m4_valence.json), no new fit.
import os, json, csv, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TC = os.path.dirname(HERE)
LEWIS = dict(H=1, C=4, N=3, O=2, F=1, P=3, S=2, Cl=1, Br=1, I=1)
r = json.load(open(f'{HERE}/m4_valence.json'))['P']['par']['r']
erf = np.vectorize(math.erf)
def read(p):
    L = open(p).read().split('\n'); n = int(L[0]); return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
def count(at, X, k, f):
    R = np.array([r[a] for a in at]); D = np.linalg.norm(X[:, None] - X[None], axis=2) + np.eye(len(at)) * 1e3
    return (0.5 * (1 + erf(-k * (D / (f * (R[:, None] + R[None])) - 1)))).sum(1)
at, X = read(f'{TC}/structures/clusters/pdmaema-ab2-h2-water24-cl2.grad-defect.xyz')
D = np.linalg.norm(X[:, None] - X[None], axis=2) + np.eye(len(at)) * 1e3
for a, b, lo, hi in (('C', 'H', 0.8, 1.4), ('O', 'H', 0.8, 1.3), ('N', 'H', 0.8, 1.3), ('C', 'C', 1.2, 1.8)):
    d = [D[i, j] for i in range(len(at)) for j in range(len(at)) if at[i] == a and at[j] == b and (a != b or i < j) and lo < D[i, j] < hi]
    print(f'cluster {a}-{b}: n {len(d)} min {min(d):.3f} median {np.median(d):.3f} max {max(d):.3f}')
h4 = list(csv.DictReader(open(f'{TC}/revgfnff_q30/holdout4_terms.csv')))
def h4path(i, role):
    d = f'{TC}/revgfnff_q30/runs_def/H14b_{i}_{role}'
    return (d if os.path.isdir(d) else f'{TC}/revgfnff_q30/runs_def/H14_{i}_{role}') + '/s.xyz'
for k, f in ((7.5, 1.25), (10.0, 1.25), (10.0, 1.3)):
    C = count(at, X, k, f)
    want = [(-1 if a == 'Cl' else 0) for a in at]
    n4 = [i for i, a in enumerate(at) if a == 'N' and sum(1 for j in range(len(at)) if D[i, j] < (1.25 if at[j] == 'H' else 1.75)) == 4]
    for i in n4: want[i] = 1
    f_ = [(-1 if a == 'H' else 1) * round(C[i] - LEWIS[a]) for i, a in enumerate(at)]
    wrong = [(i, at[i], round(float(C[i]), 2)) for i in range(len(at)) if f_[i] != want[i]]
    dv = np.array([C[i] - (LEWIS[a] + want[i] * (-1 if a == 'H' else 1)) for i, a in enumerate(at)])
    tot = 0; bad = 0; site_ok = 0
    for row in h4:
        a2, X2 = read(h4path(row['id'], 'HA')); C2 = count(a2, X2, k, f)
        tot += len(a2); bad += sum(1 for i, a in enumerate(a2) if abs(C2[i] - LEWIS[a]) > 0.2)
        a3, X3 = read(h4path(row['id'], 'A')); C3 = count(a3, X3, k, f)
        site_ok += int(sum((-1 if a == 'H' else 1) * round(C3[i] - LEWIS[a]) for i, a in enumerate(a3)) == -1)
    print(f'erf count k {k} f {f}: cluster rms {np.sqrt((dv**2).mean()):.3f} frac>0.2 {(abs(dv) > 0.2).mean():.3f} wrong formal {len(wrong)} {wrong[:6]} | '
          f'hold-out HA frac>0.2 {bad/tot:.3f} (n {tot}) | anions with formal sum -1: {site_ok}/38')
