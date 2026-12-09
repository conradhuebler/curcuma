# Claude Generated (Dec 5, 2026, RWP-Q Q2b): symmetric stretch scans and the element-amplitude (geometric mean) test.
import json, sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q2b_evb as M
K = M.K; R = M.R; Q = M.Q
print('== symmetric scans (25 frames each; r2SCAN-3c shape only) ==')
for X in ('F', 'Cl', 'Br', 'I'):
    r = Q.load(M.Q0, f'A1_sym_{X}'); names = [f'SYM_{X}_{k:03d}' for k in range(25)]
    eA = np.array([M.E('dA', n) for n in names]); eB = np.array([M.E('dB', n) for n in names]); b2 = np.array([M.E('b2', n) for n in names])
    rr = np.array(r['energies_eh']); d = [M.geom(n, X, X) for n in names]; dCX = np.array([x[2] for x in d]); s = np.array([x[0] for x in d])
    nf = [(R['b2|' + n]['ens'] or ['1'])[0] for n in names]
    # required H12 up to a constant c: hreq = (eA - rr)*K - c; take c so that hreq = 0 at the longest stretch (last frame)
    hreq = (eA - rr) * K; hreq -= hreq[np.argmax(dCX)]
    j = lambda e: np.max(np.abs(np.diff(e))) * K
    rel = lambda e: (e - e.min()) * K
    print(f'{X}: d(C-X) {dCX.min():.2f}-{dCX.max():.2f} A; |EA-EB| max {np.max(np.abs(eA-eB))*K:.2f}; max jump b2 {j(b2):.1f} dA {j(eA):.1f} r2 {j(rr):.1f}; '
          f'RMS(E-min) vs r2: b2 {np.sqrt(np.mean((rel(b2)-rel(rr))**2)):.1f} dA {np.sqrt(np.mean((rel(eA)-rel(rr))**2)):.1f}; fragments per frame {"".join(nf)}')
    print('   d(C-X)  ' + ' '.join(f'{x:5.2f}' for x in dCX[::3]))
    print('   H12req  ' + ' '.join(f'{x:5.1f}' for x in hreq[::3]) + '   (kcal/mol, relative to the longest frame)')
print('\n== element amplitudes from the symmetric TS, geometric mean on the asymmetric TS with exact diabats ==')
T = M.build(True)
h = {}
for k, o in T.items():
    lv = 'dlpno' if 'dlpno' in o else 'wb97x3c'
    rf, rr_ = o[lv]; Es = 0.5 * ((o['sep_f'] + rf / K) + (o['sep_r'] + rr_ / K)); Mm = 0.5 * (o['EA'] + o['EB']); D = 0.5 * (o['EA'] - o['EB'])
    o['hreq'] = np.sqrt((Mm - Es) ** 2 - D ** 2) * K if (Mm - Es) > abs(D) else float('nan')
for k, o in T.items():
    if o['a'] == o['b'] and o['exact']:
        h[M.ATT[o['a']]] = o['hreq']
print('h_Z (H12 required at the symmetric TS):', {z: round(v, 1) for z, v in h.items()})
rows = []
for k, o in sorted(T.items()):
    if o['a'] == o['b'] or not o['exact']:
        continue
    lvl = 'dlpno' if 'dlpno' in o else 'wb97x3c'
    za, zb = M.ATT[o['a']], M.ATT[o['b']]
    H = np.sqrt(h[za] * h[zb]) / K
    Ie = M.I_of(o, M.evb(o['EA'], o['EB'], H), lvl); Ib = M.I_of(o, o['Eb2'], lvl); Im = M.I_of(o, min(o['EA'], o['EB']), lvl)
    rows.append((k, lvl, Ib, Im, Ie, np.sqrt(h[za] * h[zb]), o['hreq']))
    print(f'{k:7s} {lvl[:5]} I b2 {Ib:6.1f}  I minD {Im:6.1f}  I EVB {Ie:6.1f}  H12 used {np.sqrt(h[za]*h[zb]):5.1f} required {o["hreq"]:5.1f}')
dl = [r for r in rows if r[1] == 'dlpno']
for i, nm in ((2, 'b2'), (3, 'minD'), (4, 'EVB')):
    print(f'  DLPNO asym exact TS, I {nm}:', M.stats([r[i] for r in dl]))
