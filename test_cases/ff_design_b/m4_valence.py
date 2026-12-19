#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, design study B, measurement M4), as pre-registered in PREREG.md.
import os, json, csv, math, sys
import numpy as np
erfc = np.vectorize(math.erfc)

class _Sol:
    pass

def least_squares(fun, x0, max_nfev=300):
    # numpy-only Levenberg-Marquardt with a forward-difference Jacobian (no scipy on this machine)
    x = np.array(x0, float); r = fun(x); lam = 1e-2; it = 0
    while it < max_nfev:
        J = np.empty((len(r), len(x)))
        for k in range(len(x)):
            h = 1e-5; xp = x.copy(); xp[k] += h; J[:, k] = (fun(xp) - r) / h
        it += 1; improved = False
        for _ in range(12):
            step = np.linalg.solve(J.T @ J + lam * np.diag(np.diag(J.T @ J) + 1e-12), -J.T @ r)
            rn = fun(x + step)
            if (rn ** 2).sum() < (r ** 2).sum():
                gain = (r ** 2).sum() - (rn ** 2).sum(); x = x + step; r = rn; lam *= 0.3; improved = True; break
            lam *= 4
        if not improved or gain < 1e-10:
            break
    o = _Sol(); o.x = x; return o
HERE = os.path.dirname(os.path.abspath(__file__)); TC = os.path.dirname(HERE)
ELS = ['H', 'C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Br', 'I']
LEWIS = dict(H=1, C=4, N=3, O=2, F=1, P=3, S=2, Cl=1, Br=1, I=1)
R0 = dict(H=0.32, C=0.75, N=0.71, O=0.63, F=0.64, P=1.11, S=1.03, Cl=0.99, Br=1.14, I=1.33)

def read(p):
    L = open(p).read().split('\n'); n = int(L[0]); at = []; X = []
    for l in L[2:2 + n]:
        t = l.split(); at.append(t[0]); X.append([float(v) for v in t[1:4]])
    return at, np.array(X)

def valence(at, X, par, form):
    r = np.array([par['r'][a] for a in at]); n = len(at)
    D = np.linalg.norm(X[:, None] - X[None], axis=2) + np.eye(n) * 1e3
    R = r[:, None] + r[None]
    b = np.exp((R - D) / par['c'])
    if form == 'Q':
        b = b * 0.5 * erfc((D - par['s'] * R) / (0.1 * R))
    if form == 'N':
        D2 = D * D; S = np.ones((n, n))
        for k in range(n):
            x = (D2[:, k][:, None] + D2[k][None]) / D2
            t = np.clip((x - par['xlo']) / (par['xhi'] - par['xlo']), 0, 1); s = t * t * (3 - 2 * t)
            s[k, :] = 1; s[:, k] = 1
            S *= s
        b = b * S
    np.fill_diagonal(b, 0)
    return b.sum(1)

def unpack(v, form):
    par = dict(r={e: v[i] for i, e in enumerate(ELS)}, c=v[len(ELS)])
    if form == 'Q': par['s'] = v[len(ELS) + 1]
    if form == 'N': par['xlo'] = v[len(ELS) + 1]; par['xhi'] = v[len(ELS) + 1] + abs(v[len(ELS) + 2]) + 0.05
    return par

sp = json.load(open(f'{TC}/revgfnff_q2b_evb/f110_esp_followup.json'))['species']
train = {s['neutral_job']: read(f'{TC}/revgfnff_q2b_evb/f110_sp/{s["neutral_job"]}/s.xyz') for s in sp}
h4 = list(csv.DictReader(open(f'{TC}/revgfnff_q30/holdout4_terms.csv')))
def h4path(i, role):
    d = f'{TC}/revgfnff_q30/runs_def/H14b_{i}_{role}'
    return (d if os.path.isdir(d) else f'{TC}/revgfnff_q30/runs_def/H14_{i}_{role}') + '/s.xyz'
testHA = {r['id']: read(h4path(r['id'], 'HA')) for r in h4}
testA = {r['id']: read(h4path(r['id'], 'A')) for r in h4}
L = open(f'{TC}/structures/clusters/pdmaema-ab2-h2-water24-cl2.grad-defect.xyz').read().split('\n')
cat = [l.split()[0] for l in L[2:2 + int(L[0])]]; cX = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + int(L[0])]])

def plateau(d):  # formal-charge step: plateaus of half width 0.2 around integers, smoothstep between
    k = math.floor(d + 0.5); f = d - k
    if abs(f) <= 0.2: return float(k)
    lo = k if f > 0 else k - 1; t = ((d - lo) - 0.2) / 0.6; return lo + t * t * (3 - 2 * t)

out = {}
for form in ('P', 'Q', 'N'):
    x0 = [R0[e] for e in ELS] + [0.31] + ([1.35] if form == 'Q' else []) + ([1.1, 0.4] if form == 'N' else [])
    def resid(v):
        par = unpack(v, form); res = []
        for at, X in train.values():
            V = valence(at, X, par, form); res += [V[i] - LEWIS[a] for i, a in enumerate(at)]
        return np.array(res)
    sol = least_squares(resid, x0, max_nfev=300)
    par = unpack(sol.x, form); rt = resid(sol.x)
    o = dict(par={'r': {k: round(v, 4) for k, v in par['r'].items()}, **{k: round(float(v), 4) for k, v in par.items() if k != 'r'}},
             train=dict(n_atoms=len(rt), rms=float(np.sqrt((rt ** 2).mean())), frac_gt_02=float((abs(rt) > 0.2).mean()), max=float(abs(rt).max())))
    dev = []; worst = []
    for i, (at, X) in testHA.items():
        V = valence(at, X, par, form)
        for j, a in enumerate(at):
            dev.append(V[j] - LEWIS[a]); worst.append((abs(V[j] - LEWIS[a]), i, a, round(float(V[j]), 2)))
    dev = np.array(dev)
    o['holdout_HA'] = dict(n_atoms=len(dev), rms=float(np.sqrt((dev ** 2).mean())), frac_gt_02=float((abs(dev) > 0.2).mean()), max=float(abs(dev).max()),
                           worst=[w[1:] for w in sorted(worst, reverse=True)[:8]])
    # anions: valence at the atoms, formal charge sum by the plateau step with sign +1 (V - V_Lewis)
    qs = []
    for i, (at, X) in testA.items():
        V = valence(at, X, par, form); qs.append(sum(plateau(V[j] - LEWIS[a]) * (-1 if a == 'H' else 1) for j, a in enumerate(at)))
    o['holdout_A_formal_charge_sum'] = dict(n=len(qs), mean=float(np.mean(qs)), n_within_0p25_of_minus1=int(sum(abs(q + 1) <= 0.25 for q in qs)))
    V = valence(cat, cX, par, form)
    D = np.linalg.norm(cX[:, None] - cX[None], axis=2)
    tgt = []; f = []
    for j, a in enumerate(cat):
        nn = int(((D[j] < 1.25) & (D[j] > 0)).sum()) if a == 'N' else None
        t = 0 if a == 'Cl' else (4 if (a == 'N' and sum(1 for k in range(len(cat)) if k != j and D[j, k] < (1.75 if cat[k] != 'H' else 1.25)) == 4) else LEWIS[a])
        tgt.append(t); f.append(plateau(V[j] - LEWIS[a]) * (-1 if a == 'H' else 1))
    want = [(-1.0 if a == 'Cl' else (1.0 if (a == 'N' and tgt[j] == 4) else 0.0)) for j, a in enumerate(cat)]
    wrong = [(j, cat[j], round(float(V[j]), 2), round(f[j], 2)) for j in range(len(cat)) if abs(f[j] - want[j]) > 0.25]
    dv = np.array([V[j] - tgt[j] for j in range(len(cat))])
    o['pdmaema_cluster'] = dict(n_atoms=len(cat), n_N4=int(sum(1 for j, a in enumerate(cat) if a == 'N' and tgt[j] == 4)), rms=float(np.sqrt((dv ** 2).mean())),
                                frac_gt_02=float((abs(dv) > 0.2).mean()), n_wrong_formal=len(wrong), wrong=wrong[:12], formal_sum=float(sum(f)))
    out[form] = o
    print(form, json.dumps(o)[:1800]); print()
json.dump(out, open(f'{HERE}/m4_valence.json', 'w'), indent=1)
