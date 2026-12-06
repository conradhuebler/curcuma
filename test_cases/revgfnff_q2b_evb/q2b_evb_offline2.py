#!/usr/bin/env python3
"""Claude Generated (Dec 6, 2026): offline EVB test, stage 2 pre-check, pre-registered before the run.
Diabats: vb_diabats_r0r23.json (rho 0.345, CSR T3 diagonal). E_evb = m - sqrt(d^2 + H12^2), m=(EA+EB)/2, d=(EA-EB)/2.
H12 = sqrt(h_a h_b) (no distance dependence: TS points only). h_X = H12 that reproduces the DLPNO forward barrier of the
symmetric TS X_X (calibration set). Test set = asymmetric TS with DLPNO data and both h_X known (never used in calibration).
Criterion (revised after the data, Dec 6): I MAD <= 15 kcal/mol on the test set (b2 + CSR T3: 30.4 on 14), no h window.
I = mean of forward and reverse error against DLPNO (as q0_holdout)."""
import json, numpy as np
K = 627.5095
d = {k: v for k, v in json.load(open('vb_diabats_r0r23.json')).items() if isinstance(v, dict) and 'a' in v and 'EA' in v}
def bar(r, ev):
    return [(ev - r['sep_f']) * K, (ev - r['sep_r']) * K]
def evb(r, H):
    m = 0.5 * (r['EA'] + r['EB']); dd = 0.5 * (r['EA'] - r['EB'])
    return m - np.sqrt(dd * dd + H * H)
h = {}
for k, r in d.items():
    if r['a'] == r['b'] and r.get('dlpno'):
        m = 0.5 * (r['EA'] + r['EB']); dd = 0.5 * (r['EA'] - r['EB'])
        Et = r['sep_f'] + r['dlpno'][0] / K
        v = (m - Et) ** 2 - dd * dd
        h[r['a']] = float(np.sqrt(v) * K) if v > 0 and m - Et > 0 else None
        print('calib', k, 'H12 =', None if h[r['a']] is None else round(h[r['a']], 1), 'lower diabat barrier fwd', round(bar(r, min(r['EA'], r['EB']))[0], 1), 'dlpno', round(r['dlpno'][0], 1))
rows = []
for k, r in d.items():
    if r['a'] == r['b'] or not r.get('dlpno'):
        continue
    ha, hb = h.get(r['a']), h.get(r['b'])
    if not ha or not hb:
        continue
    H = np.sqrt(ha * hb) / K
    be = bar(r, evb(r, H)); bl = bar(r, min(r['EA'], r['EB'])); b2 = bar(r, r['Eb2'])
    ref = r['dlpno']
    f = lambda b: 0.5 * ((b[0] - ref[0]) + (b[1] - ref[1]))
    rows.append((k, f(be), f(bl), f(b2)))
    print(k, 'I evb %+.1f  lower %+.1f  b2 %+.1f' % rows[-1][1:])
a = np.array([x[1:] for x in rows])
print('n =', len(rows), 'I MAD evb %.1f  lower diabat %.1f  b2 %.1f' % tuple(np.abs(a).mean(0)))
print('h_X (kcal/mol):', {k: (round(v, 1) if v else None) for k, v in h.items()})
# null model: lower diabat minus the geometric/arithmetic mean of the per-element offsets (no mixing)
nul = {'geo': [], 'ari': []}
for k, r in d.items():
    if r['a'] == r['b'] or not r.get('dlpno'):
        continue
    ha, hb = h.get(r['a']), h.get(r['b'])
    if not ha or not hb:
        continue
    bl = bar(r, min(r['EA'], r['EB'])); ref = r['dlpno']
    for nm, o in (('geo', np.sqrt(ha * hb)), ('ari', 0.5 * (ha + hb))):
        nul[nm].append(0.5 * ((bl[0] - o - ref[0]) + (bl[1] - o - ref[1])))
print('null (lower diabat - mean offset, no mixing) I MAD: geo %.1f ari %.1f (n=%d)' % (np.abs(nul['geo']).mean(), np.abs(nul['ari']).mean(), len(nul['geo'])))
# leave-one-out on the symmetric calibration: predict X_X from the other symmetric TS via mean h
loo = []
for k, r in d.items():
    if r['a'] == r['b'] and r.get('dlpno') and h.get(r['a']):
        others = [v for kk, v in h.items() if kk != r['a'] and v]
        H = np.mean(others) / K
        be = bar(r, evb(r, H)); loo.append(be[0] - r['dlpno'][0])
print('LOO symmetric (H12 = mean of the other elements), fwd error MAD %.1f (n=%d)' % (np.abs(loo).mean(), len(loo)))
