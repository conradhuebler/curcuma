#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q22; AI-generated, machine-run only, not reviewed). Criteria: PREREG.md.
"""Evaluation of runs_<arm>_<G1|G2>: python3 q22_eval.py > q22_eval.out (writes q22_results.json)."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from q22_lib import *
K_ = json.load(open(f'{R}/revgfnff_q20/q20_results.json'))['hessian']; KD = {r['sp']: r['k_dlpno'] for r in K_}
T = json.load(open(f'{R}/revgfnff_q16/q16_terms.json')); FG = np.round(np.arange(0.90, 1.6001, 0.05), 2)
med = lambda v: float(np.median(v)); PAIR = {}
for sp in ORDER: r = ref['species'][sp]; PAIR[sp] = '-'.join(sorted([r['sym_i'], r['sym_j']], key=lambda s: (s != 'C', s)))
NP = {p: sum(v == p for v in PAIR.values()) for p in set(PAIR.values())}
print('Section 0: C1 reference path (inp.hess -> frequencies vs $vibrational_frequencies), max |diff| cm^-1 per species')
REF = {}; mx = 0
for sp in ORDER:
    H, sym, m, X, fr = read_hess(hess_path(sp)); nu, V, L = vib(H, X, m); d = np.abs(nu - np.sort(fr[6:])).max(); mx = max(mx, d)
    r = ref['species'][sp]; i, j, mv = r['i'], r['j'], r['moved']; ns, ov, k, _, nss = stretch(H, X, m, i, j)
    REF[sp] = dict(H=H, sym=sym, m=m, X=X, nu=nu, k=krr(H, X, i, j, mv), ns=ns, ov=ov, nss=nss, R=np.linalg.norm(X[i] - X[j]) * B2A)
print(f'  max over 14 species {mx:.4f} cm^-1 (criterion 1.0): ' + ('PASS' if mx <= 1.0 else 'FAIL'))
print('\nReference per species: r2SCAN-3c k_rr (kcal/mol/A^2), k_DLPNO, stretch mode nu (cm^-1) and B-vector overlap, diagonal nu_ss, R (A)')
for sp in ORDER: x = REF[sp]; print(f'  {sp:13s} {PAIR[sp]:4s} k {x["k"]:7.0f} kDLPNO {KD[sp]:7.0f}  nu {x["ns"]:7.1f} ov {x["ov"]:.2f}  nu_ss {x["nss"]:7.1f}  R {x["R"]:.4f}')
RES = {}
def model(arm, geom, sp):
    d = f'{HERE}/runs_{arm}_{geom}/{sp}'
    if not os.path.exists(f'{d}/hess.npy'): return None
    Hm = np.load(f'{d}/hess.npy') * B2A ** 2; L = open(f'{d}/geom.xyz').read().split('\n'); n = len(REF[sp]['m'])
    X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]) * A2B; info = json.load(open(f'{d}/info.json'))
    r = ref['species'][sp]; i, j, mv = r['i'], r['j'], r['moved']; ns, ov, k, nu, nss = stretch(Hm, X, REF[sp]['m'], i, j)
    x = REF[sp]; kk = krr(Hm, X, i, j, mv); fm = nu; fr_ = x['nu']; hi = fr_ > 500; lo = ~hi; rel = np.abs(fm - fr_) / fr_
    return dict(k=kk, kr=kk / x['k'], kd=kk / KD[sp], ns=ns, ov=ov, nss=nss, e_hi=float(rel[hi].mean()) if hi.any() else float('nan'), e_lo=float(rel[lo].mean()) if lo.any() else float('nan'), nhi=int(hi.sum()), nlo=int(lo.sum()), nimag=int((fm < 0).sum()),
                relhi=(fm[hi]/fr_[hi]-1).tolist(), rello=(fm[lo]/fr_[lo]-1).tolist(), R=float(np.linalg.norm(X[i] - X[j]) * B2A), gmax=info['gmax'], E=info['E'])
for geom in ('G1', 'G2'):
    for arm in ('gfnff', 'b2', 'B0', 'B0_V1a', 'gfn2'):
        out = {sp: model(arm, geom, sp) for sp in ORDER}; out = {s: v for s, v in out.items() if v}
        if not out: continue
        RES[f'{arm}_{geom}'] = out; sps = list(out)
        print(f'\n=== arm {arm}, geometry {geom}, n = {len(sps)} ===  max residual |gradient| of geometry {max(v["gmax"] for v in out.values()):.1e} Eh/A')
        print(f'  {"species":13s} {"pair":4s} {"k_mod":>7s} {"k/k_r2":>6s} {"k/k_DL":>6s} {"nu_mod":>7s} {"nu_ref":>7s} {"ov_m":>5s} {"ov_r":>5s} {"nu/nu":>5s} {"nss_m":>7s} {"nss_r":>7s} {"e>500":>6s} {"e<500":>6s} {"imag":>4s} {"R":>6s}')
        for sp in sps:
            v = out[sp]; x = REF[sp]
            print(f'  {sp:13s} {PAIR[sp]:4s} {v["k"]:7.0f} {v["kr"]:6.2f} {v["kd"]:6.2f} {v["ns"]:7.1f} {x["ns"]:7.1f} {v["ov"]:5.2f} {x["ov"]:5.2f} {v["ns"]/x["ns"]:5.2f} {v["nss"]:7.1f} {x["nss"]:7.1f} {v["e_hi"]:6.3f} {v["e_lo"]:6.3f} {v["nimag"]:4d} {v["R"]:6.4f}')
        def stat(sel, label):
            kr = [out[s]['kr'] for s in sel]; nr = [out[s]['ns'] / REF[s]['ns'] for s in sel]; nd = [out[s]['nss'] / REF[s]['nss'] for s in sel]
            print(f'  {label:10s} n={len(sel):2d} median k/k_r2SCAN {med(kr):.2f} (min {min(kr):.2f}, max {max(kr):.2f}); median k/k_DLPNO {med([out[s]["kd"] for s in sel]):.2f}; median nu_stretch ratio {med(nr):.2f} ({min(nr):.2f}..{max(nr):.2f}); '
                  f'median nu_ss ratio {med(nd):.2f}; mean err >500: {np.nanmean([out[s]["e_hi"] for s in sel]):.3f}, <500: {np.nanmean([out[s]["e_lo"] for s in sel]):.3f}; imaginary modes total {sum(out[s]["nimag"] for s in sel)}')
        def pooled(sel, label):
            ph = np.concatenate([out[s]['relhi'] for s in sel]); pl = np.concatenate([out[s]['rello'] for s in sel])
            print(f'  {label:10s} POOLED over modes (literal reading): >500 cm^-1 n_modes={len(ph)} mean |rel err| {np.abs(ph).mean():.3f}, signed {ph.mean():+.3f}; <500 cm^-1 n_modes={len(pl)} mean |rel err| {np.abs(pl).mean():.3f}, signed {pl.mean():+.3f}')
        stat(sps, 'all'); pooled(sps, 'all'); print(f'  median bond length change model - r2SCAN-3c (pm): {100*med([out[s]["R"]-REF[s]["R"] for s in sps]):+.2f} (min {100*min(out[s]["R"]-REF[s]["R"] for s in sps):+.2f}, max {100*max(out[s]["R"]-REF[s]["R"] for s in sps):+.2f})'); stat([s for s in sps if PAIR[s] == 'C-N'], 'C-N'); pooled([s for s in sps if PAIR[s] == 'C-N'], 'C-N')
        anions = [s for s in sps if META[s]['charge'] == -1]
        if len(anions) not in (0, len(sps)): stat(anions, 'anions'); stat([s for s in sps if META[s]['charge'] == 0], 'neutral')
        print('  other pairs (n < 3, no statement): ' + ', '.join(f'{p} n={NP[p]}' for p in sorted(NP) if NP[p] < 3))
print('\nCheck C3: k_rr(b2) / k_DLPNO median (Q18 static-frame total curvature: 0.80, criterion +- 0.05, registered for G1)')
for g in ('G1', 'G2'):
    if f'b2_{g}' in RES: print(f'  b2 {g}: {med([v["kd"] for v in RES[f"b2_{g}"].values()]):.3f}')
print('\nContext from Q18/Q20 data (b2 static frames, n = 14): rise of the b2 total relative to DLPNO, (E(f)-Emin)/(DLPNO(f)-DLPNO min), median (min..max)')
dat = {}
for sp in ORDER:
    dl = np.array(ref['species'][sp]['E']) * K; tot = np.array([f['rows']['Total'] for f in T[sp]['b2']]) * K; dat[sp] = (dl, tot)
I125 = int(np.argmin(abs(FG - 1.25)))
for ff in (1.10, 1.15, 1.20, 1.25, 1.30, 1.40, 1.50, 1.60):
    j = int(np.argmin(abs(FG - ff))); q = [(dat[s][1][j] - dat[s][1][:I125 + 1].min()) / (dat[s][0][j] - dat[s][0][:I125 + 1].min()) for s in ORDER]
    print(f'  f={ff:.2f}: {med(q):.2f} ({min(q):.2f}..{max(q):.2f})')
json.dump({k: v for k, v in RES.items()}, open(f'{HERE}/q22_results.json', 'w'), indent=1)
