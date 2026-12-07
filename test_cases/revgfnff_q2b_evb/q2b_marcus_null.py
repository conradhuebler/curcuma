#!/usr/bin/env python3
# Claude Generated (Dec 7, 2026; AI-generated, offline analysis of stored numbers, no curcuma run, no src change).
"""Marcus null test for the EVB transition-state number (roadmap step F0.1, Fable review B point W2).

Question: is the EVB gain at the asymmetric SN2 transition states (I MAD 9.5-11.5 on 14 TS, 10.8 on 4 iodine TS) more
than additivity of the symmetric barriers? The h_Z of the EVB are fitted to the DLPNO barriers of the symmetric TS Z-CH3-Z,
so any model that reproduces them and mixes them additively may hit the asymmetric TS as well.

Marcus predictions of the barrier of Nu_a- + CH3-b -> Nu_b- + CH3-a (barrier relative to the separated species, as in
q2b_evb*.py; E0 = (E_aa + E_bb)/2 from DLPNO symmetric TS; dE = reaction energy of this direction):
  L  linear    : fwd = E0 + dE/2,  rev = E0 - dE/2   (additivity + half the reaction energy)
  Q  quadratic : fwd = E0 + dE/2 + dE^2/(16 E0), standard piecewise form (|dE| >= 4 E0: fwd = dE if dE > 0 else 0),
                 rev likewise with -dE; E0 <= 0 is outside the validity range (treated like |dE| >= 4 E0)
  Qf quadratic with fall-back to L where E0 < 1 kcal/mol or |dE| >= 4 E0 (so only the valid range is quadratic)
dE sources: DLPNO (fwd_ref - rev_ref), curcuma b2 + CSR T3 (separated species of rows.json, the preset used in all EVB
numbers), curcuma b2 without CSR (E - O of rows.json). I = (err_fwd + err_rev)/2, as in the EVB reports.
Comparison rows from the stored EVB data: offline model (beta 0, q2b_evb_offline2.py: recomputed here from
vb_diabats_r0r23.json), coded EVB stage 2 (beta 0.539, rows_evb.json), null of the offline script (lower diabat minus the
mean per-element offset h, no mixing). Iodine TS: DLPNO energies from the ORCA jobs (q2b_evb_p6.energies), EVB from rows_p6.json.
Usage: python3 q2b_marcus_null.py   (reads rows.json, rows_evb.json, rows_p6.json, vb_diabats_r0r23.json, _q0_orca)."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
K = 627.509474
V = {k: v for k, v in json.load(open(f'{HERE}/vb_diabats_r0r23.json')).items() if isinstance(v, dict) and 'a' in v and 'EA' in v}
R = json.load(open(f'{HERE}/rows.json')); EV = json.load(open(f'{HERE}/rows_evb.json')); P6 = json.load(open(f'{HERE}/rows_p6.json'))
sys.argv = sys.argv[:1]
import q2b_evb_p6 as P  # noqa: E402  (only functions; main() is guarded)

# ---------------------------------------------------------------- data of the 14 + 4 asymmetric TS
sym_ref = {v['a']: v['dlpno'][0] for v in V.values() if v['a'] == v['b'] and v.get('dlpno')}   # DLPNO barrier of Z-CH3-Z
sym_ref['I'] = 0.78                                                                           # I_I, DLPNO (iodine ECP set), p6.out
names14 = [k for k, v in V.items() if v['a'] != v['b'] and v.get('dlpno') and v['a'] in sym_ref and v['b'] in sym_ref]
names14 = [k for k in names14 if 'I' not in (V[k]['a'], V[k]['b'])]


def sep_energy(job, noCSR):
    e = R[f'b2|{job}']
    return e['E'] - (e['O'] if noCSR else 0.0)


def ion(g): return f'A1_ion_{g}'
def mol(g): return f'A1_mol_CH3{g}'


def dE_curcuma(a, b, noCSR):
    """reaction energy (kcal/mol) of Nu_a- + CH3b -> Nu_b- + CH3a from the separated species of rows.json."""
    ja = {'OH': 'OH', 'SH': 'SH', 'CN': 'CN'}.get(a, a); jb = {'OH': 'OH', 'SH': 'SH', 'CN': 'CN'}.get(b, b)
    sf = sep_energy(ion(ja), noCSR) + sep_energy(mol(jb), noCSR)
    sr = sep_energy(ion(jb), noCSR) + sep_energy(mol(ja), noCSR)
    return (sr - sf) * K


rows = []   # dict per TS
for k in names14:
    v = V[k]; a, b = v['a'], v['b']; ref = v['dlpno']
    ev = EV[f'A1_ts_{k}']
    sf, sr = v['sep_f'], v['sep_r']
    bar = lambda e: ((e - sf) * K, (e - sr) * K)
    rows.append(dict(tag=k, grp='14', a=a, b=b, ref=ref, E0=0.5 * (sym_ref[a] + sym_ref[b]),
                     dE={'dlpno': ref[0] - ref[1], 'b2csr': dE_curcuma(a, b, False), 'b2': dE_curcuma(a, b, True)},
                     evb2=bar(ev['Eevb']), low=bar(min(v['EA'], v['EB'])), b2ts=bar(v['Eb2'])))
# offline EVB (beta 0) and its null, recomputed as in q2b_evb_offline2.py
h = {}
for k, v in V.items():
    if v['a'] == v['b'] and v.get('dlpno'):
        m = 0.5 * (v['EA'] + v['EB']); dd = 0.5 * (v['EA'] - v['EB']); Et = v['sep_f'] + v['dlpno'][0] / K
        s = (m - Et) ** 2 - dd * dd
        h[v['a']] = float(np.sqrt(s) * K) if s > 0 and m - Et > 0 else None
for r in rows:
    v = V[r['tag']]; H = np.sqrt(h[r['a']] * h[r['b']]) / K
    e = 0.5 * (v['EA'] + v['EB']) - np.sqrt((0.5 * (v['EA'] - v['EB'])) ** 2 + H * H)
    r['evb0'] = ((e - v['sep_f']) * K, (e - v['sep_r']) * K)
    lo = r['low']; o = np.sqrt(h[r['a']] * h[r['b']])
    r['null'] = (lo[0] - o, lo[1] - o)
# iodine TS (DLPNO-I energies from the ORCA jobs; b2 species from rows_p6.json = rows.json bitwise)
for t in ['Cl_I', 'F_I', 'I_OH', 'I_CN']:
    en = P.energies(t, P6); rf, rr = P.barrier(en, 0, True); a, b = t.split('_')
    ev = P6[f'evb|{t}||{P.REP}'] if f'evb|{t}||{P.REP}' in P6 else P6[f'evb|{t}||7:0.14698,1.4700;15:0.09437,1.8734']
    bar = lambda e: P.barrier(en, e)
    dnc = {}
    for nm, noc in (('b2csr', False), ('b2', True)):
        try: dnc[nm] = dE_curcuma(a, b, noc)
        except KeyError: dnc[nm] = None
    dnc['b2csr'] = ((en['ib']['E_b2'] + en['ma']['E_b2']) - (en['ia']['E_b2'] + en['mb']['E_b2'])) * K   # P6 cache, CSR T3
    rows.append(dict(tag=t, grp='I', a=a, b=b, ref=(rf, rr), E0=0.5 * (sym_ref[a] + sym_ref[b]),
                     dE={'dlpno': rf - rr, **dnc}, evb2=bar(ev['E']), low=bar(min(ev['EA'], ev['EB'])), b2ts=bar(en['ts']['E_b2'])))


def marcus(E0, dE, kind):
    def one(d):
        if kind == 'L':
            return E0 + d / 2
        ok = E0 >= 1.0 and abs(d) < 4 * E0
        if kind == 'Qf':
            return E0 + d / 2 + d * d / (16 * E0) if ok else E0 + d / 2
        if E0 > 0 and abs(d) < 4 * E0:
            return E0 + d / 2 + d * d / (16 * E0)
        return max(d, 0.0)          # piecewise limit of the standard form (also used for E0 <= 0)
    return one(dE), one(-dE)


def stats(sel, pred):
    """pred(row) -> (fwd, rev) barrier; returns n, MAD of I, fwd, rev, mean signed I."""
    e = np.array([[p[0] - r['ref'][0], p[1] - r['ref'][1]] for r in sel for p in [pred(r)]])
    I = e.mean(1)
    return len(sel), np.abs(I).mean(), np.abs(e[:, 0]).mean(), np.abs(e[:, 1]).mean(), I.mean()


models = [('EVB offline (beta 0)', lambda r: r['evb0']), ('EVB stage 2 (beta 0.539)', lambda r: r['evb2']),
          ('null: lower diabat - mean h', lambda r: r['null']), ('b2 + CSR T3 TS (baseline)', lambda r: r['b2ts'])]
for src, lab in (('dlpno', 'DLPNO'), ('b2csr', 'b2+CSR'), ('b2', 'b2')):
    for kd in ('L', 'Q', 'Qf'):
        models.append((f'Marcus {kd}, dE {lab}', (lambda s, k_: lambda r: marcus(r['E0'], r['dE'][s], k_) if r['dE'].get(s) is not None else (np.nan, np.nan))(src, kd)))
print('n 14 asymmetric TS (Br/CN/Cl/F/OH/SH set), n 4 iodine TS (Cl/I, F/I, I/OH, I/CN); kcal/mol; I = (err_fwd + err_rev)/2 vs DLPNO')
print('%-30s | %s | %s' % ('model', 'n=14: I fwd rev meanI', 'n=4 I: I fwd rev meanI'))
for nm, f in models:
    out = []
    for g in ('14', 'I'):
        sel = [r for r in rows if r['grp'] == g]
        if nm.startswith(('null',)) and g == 'I':
            out.append('   (no h_I)'); continue
        if nm.startswith('EVB offline') and g == 'I':
            out.append('   (not run)'); continue
        if any(np.isnan(f(r)[0]) for r in sel):
            out.append('   (no O for iodine)'); continue
        n, I, fw, rv, mi = stats(sel, f)
        out.append('%5.1f %5.1f %5.1f %+5.1f' % (I, fw, rv, mi))
    print('%-30s | %s | %s' % (nm, out[0], out[1]))
print('\nE0 quadratic validity (n 14): E0 < 1 kcal/mol in %d, |dE_DLPNO| >= 4 E0 in %d of 14; iodine: %d, %d of 4' % (
    sum(r['E0'] < 1 for r in rows if r['grp'] == '14'), sum(abs(r['dE']['dlpno']) >= 4 * r['E0'] for r in rows if r['grp'] == '14'),
    sum(r['E0'] < 1 for r in rows if r['grp'] == 'I'), sum(abs(r['dE']['dlpno']) >= 4 * r['E0'] for r in rows if r['grp'] == 'I')))
print('\nper TS: ref fwd/rev | dE DLPNO, b2csr | E0 | err I: Marcus L (DLPNO dE), Marcus Qf (DLPNO dE), EVB stage 2, EVB offline')
better = 0; tot = 0
for r in rows:
    Ie = lambda p: 0.5 * ((p[0] - r['ref'][0]) + (p[1] - r['ref'][1]))
    L = Ie(marcus(r['E0'], r['dE']['dlpno'], 'L')); Qf = Ie(marcus(r['E0'], r['dE']['dlpno'], 'Qf')); E2 = Ie(r['evb2'])
    E0f = Ie(r['evb0']) if 'evb0' in r else float('nan')
    print('%-6s %s %6.1f/%6.1f | %6.1f %6.1f | %5.1f | %+6.1f %+6.1f %+6.1f %+6.1f' % (r['tag'], r['grp'], r['ref'][0], r['ref'][1], r['dE']['dlpno'], r['dE']['b2csr'], r['E0'], L, Qf, E2, E0f))
    tot += 1; better += abs(L) < abs(E2)
print('Marcus L (DLPNO dE) closer than EVB stage 2 in %d of %d TS' % (better, tot))
# the linear I error is dE independent: I_err = E0 - I_ref
print('linear Marcus I-error = E0 - I_ref (any dE): max deviation over TS %.2e' % max(
    abs(0.5 * sum(a - b for a, b in zip(marcus(r['E0'], r['dE']['b2csr'], 'L'), r['ref'])) - (r['E0'] - 0.5 * (r['ref'][0] + r['ref'][1]))) for r in rows))
