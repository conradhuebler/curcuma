#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q38 preparation; AI-generated, not reviewed). K1 preview on existing r2SCAN-3c rigid X-H curves
# (test_cases/revgfnff/ref/A/*_rks, closed-shell RKS; NOT the Q38 reference level): rise E(1.2 r_e) - min E(r <= 1.2 r_e) (the grid has points at 1.2 and 1.3 r_e only; the 1.3 r_e point lies at the static bond-detection cut for C-H) of b2 (fresh -sp
# per frame, static topology) and of b2 + emulated X-H tail match (isolated molecules: every bridging weight is 1, so V0 = V1 = V2 = V3).
import json, os, sys, re
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q38_lib as L
REF = os.path.join(L.ROOT, 'test_cases', 'revgfnff', 'ref', 'A')
CUR = ['ch4_C-H_rks', 'hcn_HC-H_rks', 'nh3_N-H_rks', 'hf_H-F_rks', 'hcl_H-Cl_rks', 'h2o_O-H_rks', 'ch3oh_HO-H_rks', 'h2_H-H_rks']
def frames(p):
    L_ = open(p).read().splitlines(); out = []; i = 0
    while i < len(L_) and L_[i].strip():
        n = int(L_[i].split()[0]); out.append('\n'.join(L_[i:i + n + 2]) + '\n'); i += n + 2
    return out
res = {}
for c in CUR:
    d = f'{REF}/{c}'
    if not os.path.exists(d): continue
    en = json.load(open(f'{d}/energies.json')); fr = frames(f'{d}/points.xyz')
    r = np.array([float(p['label'].split('=')[1]) for p in en['points']]); E = np.array([p['energy_eh'] if p['energy_eh'] is not None else np.nan for p in en['points']])
    ok = np.isfinite(E); r, E, fr = r[ok], E[ok], [f for f, k in zip(fr, ok) if k]
    o = np.argsort(r); r, E, fr = r[o], E[o], [fr[k] for k in o]
    re_ = r[np.argmin(E)]
    eb, ev = [], []
    for f in fr:
        rec = L.run_struct(f, en['charge'], 0); t = L.xh_terms(f, rec)
        eb.append(rec['E']); ev.append(rec['E'] + sum(L.weight(x, 'V0') * x['dE'] for x in t) / L.K)
    eb, ev = np.array(eb) * L.K, np.array(ev) * L.K; E = E * L.K
    grid = np.linspace(r[0], 1.2 * re_, 200)
    def rise(y):
        g = np.interp(grid, r, y); return g[-1] - g.min()
    def at(y, f): return float(np.interp(f * re_, r, y) - np.interp(re_, r, y))
    rr, rb, rv = rise(E), rise(eb), rise(ev)
    res[c] = dict(re=float(re_), r_min=float(r.min()), r_max=float(r.max()), n=len(r), rise_ref=rr, ratio_b2=rb / rr, ratio_v0=rv / rr)
    print(f"{c:16s} r_e {re_:.3f} A frames {len(r)} ({r.min():.2f}-{r.max():.2f}); rise to 1.2 r_e: ref {rr:6.2f}  b2 ratio {rb / rr:5.2f}  "
          f"+tail ratio {rv / rr:5.2f}")
json.dump(res, open(os.path.join(L.HERE, 'q38_k1_preview.json'), 'w'), indent=1)
