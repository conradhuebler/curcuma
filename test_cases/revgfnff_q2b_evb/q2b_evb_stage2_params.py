#!/usr/bin/env python3
"""Claude Generated (Dec 6, 2026, RWP-Q Q2b stage 2): a-priori parameters of the coded EVB (rev_vb_evb), fixed BEFORE any
code measurement of the acceptance quantities.
Model: E = m - sqrt(d^2 + H12^2), H12 = sqrt(h_Nu h_X) * g, g = exp(-beta (s_Nu + s_X - s0_Nu - s0_X)),
s_Y = r(C, Y) / (Rcov_C + Rcov_Y) (Pyykko single-bond radii as q0_holdout.RCOV).
- s0_Z = s of the attaching atom at the symmetric TS Z_Z (r2SCAN-3c geometry): g = 1 at every symmetric crossing point.
- h_Z  = H12 that reproduces the DLPNO forward barrier of Z_Z (I: wB97X-3c, no DLPNO), as q2b_evb_offline2.py.
- beta = one global value from the SHAPE of the 4 symmetric stretch scans (r2SCAN-3c, 25 frames, a free constant per scan,
  least squares on all 100 frames); E_A = E_B there, so E = E_A - H12. No TS or complex energy enters beta.
Diabats: vb_diabats_r0r23.json (R0+R2+R3, rho 0.345, CSR T3). Output: q2b_evb_stage2_params.json + the offline
predictions (TS I MAD, complexes, leave-one-element-out) that the coded switch must reproduce."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q2b_evb as M, q2b_vb as V   # noqa: E402
K = 627.509474
d = json.load(open(f'{HERE}/vb_diabats_r0r23.json'))
Z = {'F': 9, 'Cl': 17, 'Br': 35, 'I': 53, 'OH': 8, 'SH': 16, 'CN': 6}
h, s0, lvl = {}, {}, {}
for k, r in d.items():
    if 'a' in r and r['a'] == r['b']:
        lv = 'dlpno' if 'dlpno' in r else 'wb97x3c'
        m = 0.5 * (r['EA'] + r['EB']); dd = 0.5 * (r['EA'] - r['EB']); Et = r['sep_f'] + r[lv][0] / K
        h[r['a']] = np.sqrt((m - Et) ** 2 - dd * dd) * K; s0[r['a']] = 0.5 * (r['sa'] + r['sb']); lvl[r['a']] = lv
scans = {}
for X in ('F', 'Cl', 'Br', 'I'):
    v = d['SYM_' + X]; sig = []
    for k in range(25):
        n = f'SYM_{X}_{k:03d}'; sym, xyz, _ = M.S[n]; c, nu, x = V.atoms_of(n); R = M.Q.RCOV['C'] + M.Q.RCOV[X]
        sig.append((np.linalg.norm(xyz[nu] - xyz[c]) + np.linalg.norm(xyz[x] - xyz[c])) / R)
    scans[X] = (np.array(v['EA']) * K, np.array(v['r2scan']) * K, np.array(sig))
def scan_rss(beta):
    t = 0.0
    for X, (EA, r2, sig) in scans.items():
        e = EA - h[X] * np.exp(-beta * (sig - 2 * s0[X])); res = e - r2; res -= res.mean(); t += (res ** 2).sum()
    return t
bs = np.arange(0.0, 6.0001, 0.001); rss = [scan_rss(b) for b in bs]; beta = float(bs[int(np.argmin(rss))])
print(f'beta = {beta:.3f} (rms shape error {np.sqrt(min(rss) / 100):.2f} kcal/mol, n = 100 frames; beta 0: {np.sqrt(rss[0] / 100):.2f})')
for X, (EA, r2, sig) in scans.items():
    e = EA - h[X] * np.exp(-beta * (sig - 2 * s0[X]))
    print(f'  scan {X}: EVB range {np.ptp(e):5.1f} r2SCAN {np.ptp(r2):5.1f}; argmin EVB {np.argmin(e)} r2SCAN {np.argmin(r2)}; '
          f'max step {np.max(np.abs(np.diff(e))):.2f}; rms shape {np.std(e - r2):.2f}')
print('h_Z (kcal/mol):', {k: round(v, 2) for k, v in h.items()}, 'level', lvl)
print('s0_Z:', {k: round(v, 4) for k, v in s0.items()})
json.dump({'beta': beta, 'h_kcal': h, 's0': s0, 'level': lvl, 'Z': Z}, open(f'{HERE}/q2b_evb_stage2_params.json', 'w'), indent=1)

def H12(a, b, sa, sb, hh=h):
    return np.sqrt(hh[a] * hh[b]) / K * np.exp(-beta * (sa + sb - s0[a] - s0[b]))
def evb(EA, EB, H):
    return 0.5 * (EA + EB) - np.sqrt((0.5 * (EA - EB)) ** 2 + H * H)
def I(r, e):
    ref = r['dlpno']; return 0.5 * (((e - r['sep_f']) * K - ref[0]) + ((e - r['sep_r']) * K - ref[1]))
ts = [k for k, r in d.items() if 'a' in r and r['a'] != r['b'] and 'dlpno' in r and r['a'] in h and r['b'] in h]
rows = []
for k in ts:
    r = d[k]; H = H12(r['a'], r['b'], r['sa'], r['sb']); H0 = np.sqrt(h[r['a']] * h[r['b']]) / K
    rows.append((k, I(r, evb(r['EA'], r['EB'], H)), I(r, evb(r['EA'], r['EB'], H0)), np.exp(-beta * (r['sa'] + r['sb'] - s0[r['a']] - s0[r['b']]))))
for x in rows: print(f'  {x[0]:7s} I g-model {x[1]:+6.1f}  g=1 (offline2) {x[2]:+6.1f}  g {x[3]:.3f}')
a = np.array([x[1:3] for x in rows])
print(f'asymmetric DLPNO TS, I MAD: g-model {np.abs(a[:, 0]).mean():.2f}, g = 1 (offline2) {np.abs(a[:, 1]).mean():.2f} (n = {len(rows)})')
sym_dev = [(evb(d[f'{X}_{X}']['EA'], d[f'{X}_{X}']['EB'], H12(X, X, d[f'{X}_{X}']['sa'], d[f'{X}_{X}']['sb'])) - d[f'{X}_{X}']['sep_f']) * K
           - d[f'{X}_{X}'][lvl[X]][0] for X in h]
print('symmetric TS forward barrier - reference:', [f'{x:+.1e}' for x in sym_dev])
# leave-one-element-out: h_Z := mean of the other calibration elements (s0_Z kept: a geometry, not an energy)
print('leave-one-element-out (h_Z = mean of the other elements), asymmetric DLPNO TS containing Z:')
pool = []
for z in h:
    hh = dict(h); hh[z] = np.mean([v for kk, v in h.items() if kk != z])
    e = [I(d[k], evb(d[k]['EA'], d[k]['EB'], H12(d[k]['a'], d[k]['b'], d[k]['sa'], d[k]['sb'], hh))) for k in ts if z in (d[k]['a'], d[k]['b'])]
    if e:
        pool += e; print(f'  {z:3s} n = {len(e):2d}  I MAD {np.mean(np.abs(e)):.1f}')
print(f'  pooled n = {len(pool)} predictions, I MAD {np.mean(np.abs(pool)):.1f}')
# complexes (IRC ends with DLPNO binding), physical diabat vs EVB; diabats of the r0r23 variant from rows_vb.json
rv = json.load(open(f'{HERE}/rows_vb.json'))
for kk, r in rv.items():
    if kk.startswith('r0r23:'):
        v, n = kk[6:].split('|'); M.R[('dA' if v == 'vA' else 'dB') + '|' + n] = dict(r, groups_ok=True)
T = M.build(True)
bp, be, gl, Hs, sig = [], [], [], [], []
for k, o in sorted(T.items()):
    if o['a'] not in h or o['b'] not in h:
        continue
    for c in o['cplx']:
        if c['bind_ref'] is None:
            continue
        reactant = c['sa'] > c['sb']; Ephys = c['EA'] if reactant else c['EB']
        H = H12(o['a'], o['b'], c['sa'], c['sb']); e = evb(c['EA'], c['EB'], H)
        bp.append((Ephys - c['sep']) * K - c['bind_ref']); be.append((e - c['sep']) * K - c['bind_ref'])
        gl.append((Ephys - e) * K); Hs.append(H * K); sig.append(c['sa'] + c['sb'] - s0[o['a']] - s0[o['b']])
print(f'complexes n = {len(bp)}: binding MAD physical diabat {np.mean(np.abs(bp)):.2f}, EVB {np.mean(np.abs(be)):.2f}; '
      f'EVB lowering median {np.median(gl):.1f} max {np.max(gl):.1f}; H12 median {np.median(Hs):.1f} '
      f'range {np.min(Hs):.1f}-{np.max(Hs):.1f}; sigma - sigma0 range {np.min(sig):.2f}-{np.max(sig):.2f}')
# diagnostic only (NOT a parameter choice): complex MAD and TS I MAD as functions of beta
if '--beta-diag' in sys.argv:
    for bb in (0.539, 1, 2, 3, 4, 6, 8, 12):
        beta = bb
        cm = [abs((evb(c['EA'], c['EB'], H12(o['a'], o['b'], c['sa'], c['sb'])) - c['sep']) * K - c['bind_ref'])
              for o in T.values() if o['a'] in h and o['b'] in h for c in o['cplx'] if c['bind_ref'] is not None]
        ti = [abs(I(d[k], evb(d[k]['EA'], d[k]['EB'], H12(d[k]['a'], d[k]['b'], d[k]['sa'], d[k]['sb'])))) for k in ts]
        print(f'  beta {bb:5.2f}: complexes MAD {np.mean(cm):5.2f} (n={len(cm)}), TS I MAD {np.mean(ti):5.2f} (n={len(ti)}), shape rms {np.sqrt(scan_rss(bb)/100):.2f}')
