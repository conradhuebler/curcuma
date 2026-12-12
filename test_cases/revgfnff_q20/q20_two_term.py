#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q20; AI-generated, machine-run only, not reviewed). Criteria: PREREG.md (fixed before the fits).
"""Two-term power-law bond well, one curvature factor kappa per element (pair), against the 14 DLPNO stretch curves.
python3 q20_two_term.py > q20_two_term.out   (writes q20_results.json). Single thread, no ORCA, no curcuma run."""
import json, os, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(HERE); Q0 = os.path.abspath(f'{R}/../../_q0_orca/jobs')
K = 627.5094740631; B2A = 0.529177210903; A2B = 1 / B2A
F = np.round(np.arange(0.90, 1.6001, 0.05), 2); I125 = int(np.argmin(abs(F - 1.25))); TAIL = np.where(F >= 1.299)[0]
ref = json.load(open(f'{R}/revgfnff_q15/q15_ref.json')); T = json.load(open(f'{R}/revgfnff_q16/q16_terms.json'))
ORDER = ['ch3nh_m', 'ch3nh2', 'ch3ph_m', 'ch3ph2', 'ch3o_m', 'ch3oh', 'ch3s_m', 'ch3sh', 'me2n_m', 'me2nh', 'n2h3_m', 'n2h4', 'vinylamide_m', 'vinylamine']
CUT4 = ['ch3ph_m', 'ch3ph2', 'ch3s_m', 'ch3sh']; SEL10 = [s for s in ORDER if s not in CUT4]
FLOOR = 0.05; TM_LN, TM_RMS = 0.245, 21.5          # tail_match numbers of Q18 (median, n = 14)
PAIRS = {'P1': ((4, 2), (8, 4)), 'P2': ((3, 2), (6, 3)), 'P3': ((4, 2), (12, 6))}
LK = np.linspace(np.log(0.25), np.log(8.0), 241)

def lj(r, r0, D, n, m):
    x = r / r0; return D * (m / (n - m) * x ** (-n) - n / (n - m) * x ** (-m))
def two_term(r, r0, D, C, pair):
    """C = target curvature in units D/r0^2 (= kappa k_g r0^2 / D); returns (W, a)"""
    (n1, m1), (n2, m2) = pair; a = (C - n2 * m2) / (n1 * m1 - n2 * m2)
    return a * lj(r, r0, D, n1, m1) + (1 - a) * lj(r, r0, D, n2, m2), a
def morse(r, r0, D, C):
    al = np.sqrt(C / (2 * D)) / r0 * np.sqrt(D) if False else np.sqrt(C / 2.0) / r0     # k = C D / r0^2 = 2 D a^2  ->  a = sqrt(C/2)/r0
    y = np.exp(-al * (r - r0)); return -D * (2 * y - y * y), None

dat = {}
for sp in ORDER:
    rr = ref['species'][sp]; dl = np.array(rr['E']) * K
    d = {'dl': dl, 're': rr['re'], 'pair': ''.join(sorted([rr['sym_i'], rr['sym_j']])), 'syms': (rr['sym_i'], rr['sym_j']),
         'tot': np.array([f['rows']['Total'] for f in T[sp]['b2']]) * K, 'st': [f.get('stretched') for f in T[sp]['b2']]}
    s0 = d['st'][0]; Eg0 = s0['fc'] * np.exp(-s0['alpha'] * (s0['r'] - s0['r0']) ** 2); dD = Eg0 - s0['well']; d['g'] = (abs(s0['fc']) + dD) / abs(s0['fc'])
    dat[sp] = d
def element(sp):
    s = dat[sp]['syms']; return s[0] if s[0] != 'C' else s[1]

def curve(sp, form, kappa):
    d = dat[sp]; tot = d['tot'].copy(); r = F * d['re'] * A2B; last = None; avals = []; valid = True
    for k, s in enumerate(d['st']):
        if s is not None: last = s
        s = last; r0 = s['r0']; D = abs(s['fc']) * d['g']; kg = 2 * s['alpha'] * abs(s['fc']); C = kappa * kg * r0 ** 2 / D
        W, a = morse(r[k], r0, D, C) if form == 'morse' else two_term(r[k], r0, D, C, PAIRS[form])
        if d['st'][k] is not None: tot[k] -= d['st'][k]['well'] * K
        tot[k] += float(W) * K
        if k == 2:                                           # validity at f = 1.0: one minimum at r0, monotonic rise to 3 r0
            xs = np.linspace(0.6, 3.0, 481) * r0
            Wx = (morse(xs, r0, D, C)[0] if form == 'morse' else two_term(xs, r0, D, C, PAIRS[form])[0])
            valid = bool(abs(xs[np.argmin(Wx)] / r0 - 1) < 6e-3 and np.all(np.diff(Wx[xs >= r0]) >= -1e-12)); avals.append(a)
    return tot, (avals[0] if avals[0] is None else float(avals[0])), valid

def metrics(E, dl):
    E = np.asarray(E); rise = E[I125] - E[:I125 + 1].min(); rd = dl[I125] - dl[:I125 + 1].min(); ratio = rise / rd
    rms = float(np.sqrt(np.mean(((E - E.min()) - (dl - dl.min())) ** 2)))
    sh = E - E[:I125 + 1].min(); sd = dl - dl[:I125 + 1].min(); tail = float(np.sqrt(np.mean((sh[TAIL] - sd[TAIL]) ** 2)))
    return {'ratio': float(ratio), 'lnabs': float(abs(np.log(max(ratio, FLOOR)))), 'rms': rms, 'tail': tail, 'floored': bool(ratio <= FLOOR)}

FORMS = ['P1', 'P2', 'P3', 'morse']
TAB = {f: {} for f in FORMS}; AV = {f: {} for f in FORMS}; VAL = {f: {} for f in FORMS}
for f in FORMS:
    for i, lk in enumerate(LK):
        for sp in ORDER:
            E, a, v = curve(sp, f, np.exp(lk)); TAB[f][(i, sp)] = metrics(E, dat[sp]['dl']); AV[f][(i, sp)] = a; VAL[f][(i, sp)] = v
def score(f, i, sl):
    return (np.mean([TAB[f][(i, s)]['lnabs'] for s in sl]), np.mean([TAB[f][(i, s)]['rms'] for s in sl]))
def best(sl, forms):
    return min(((f, i) for f in forms for i in range(len(LK))), key=lambda fi: (round(score(*fi, sl)[0], 9), score(*fi, sl)[1]))
def kstar(sp, f):
    """kappa giving rise ratio 1 (first crossing of ln ratio = 0 on the kappa grid, refined by bisection); None if no root"""
    lr = np.array([np.log(max(TAB[f][(i, sp)]['ratio'], 1e-9)) if TAB[f][(i, sp)]['ratio'] > 0 else -20 for i in range(len(LK))])
    for i in range(len(LK) - 1):
        if lr[i] <= 0 <= lr[i + 1] or lr[i] >= 0 >= lr[i + 1]:
            lo, hi = LK[i], LK[i + 1]; flo = lr[i]
            for _ in range(40):
                mid = 0.5 * (lo + hi); E, _, _ = curve(sp, f, np.exp(mid)); rt = metrics(E, dat[sp]['dl'])['ratio']; fm = np.log(max(rt, 1e-9))
                if (fm > 0) == (flo > 0): lo, flo = mid, fm
                else: hi = mid
            return float(np.exp(0.5 * (lo + hi)))
    return None
med = lambda v: float(np.median(v))

print('Q20: n = 14 DLPNO stretch curves; kappa grid 241 points 0.25..8; exponent pairs', {k: v for k, v in PAIRS.items()})
# ---------- Section 0: baseline kappa = 1 and validity
print('\nSection 0: kappa = 1 (curvature of the Gaussian core) per form, median |ln ratio| / median RMS (kcal/mol) / median tail RMS, n = 14')
i1 = int(np.argmin(abs(LK)))
for f in FORMS:
    print(f'  {f:6s} kappa {np.exp(LK[i1]):.3f}: {med([TAB[f][(i1,s)]["lnabs"] for s in ORDER]):.3f} / {med([TAB[f][(i1,s)]["rms"] for s in ORDER]):.2f} / {med([TAB[f][(i1,s)]["tail"] for s in ORDER]):.2f}')
print('  invalid curves (not single-minimum monotonic) over the whole kappa grid, count of (kappa, species) combinations out of', len(LK) * len(ORDER), ':',
      {f: sum(not VAL[f][(i, s)] for i in range(len(LK)) for s in ORDER) for f in FORMS})
# ---------- Section 1: per-species kappa*
print('\nSection 1: per-species kappa* (rise ratio exactly 1), a at f = 1.0 frame; n = 14')
KS = {f: {sp: kstar(sp, f) for sp in ORDER} for f in FORMS}
print(f'{"species":13s} {"pair":4s} ' + ' '.join(f'{f:>7s}' for f in FORMS) + '   a(P1) a(P2) a(P3)')
for sp in ORDER:
    aa = []
    for f in FORMS[:3]:
        k = KS[f][sp]; aa.append('  --  ' if k is None else f'{curve(sp, f, k)[1]:6.2f}')
    print(f'{sp:13s} {dat[sp]["pair"]:4s} ' + ' '.join('   none' if KS[f][sp] is None else f'{KS[f][sp]:7.2f}' for f in FORMS) + '  ' + ' '.join(aa))
for f in FORMS:
    v = [KS[f][s] for s in ORDER if KS[f][s] is not None]
    print(f'  {f}: n roots {len(v)}/14, median kappa* {med(v):.2f}, min {min(v):.2f}, max {max(v):.2f}, max/min {max(v)/min(v):.2f}, 10th-90th percentile ratio {np.percentile(v,90)/np.percentile(v,10):.2f}')
groups = {}
for s in ORDER: groups.setdefault(dat[s]['pair'], []).append(s)
print(' per element pair median kappa* (n per pair) and max/min of the 5 pair medians:')
SPREAD = {}
for f in FORMS:
    pm = {p: med([KS[f][s] for s in sl if KS[f][s] is not None]) for p, sl in groups.items() if any(KS[f][s] is not None for s in sl)}
    SPREAD[f] = max(pm.values()) / min(pm.values())
    print(f'  {f:6s} ' + ' '.join(f'{p}(n{sum(KS[f][s] is not None for s in groups[p])} of {len(groups[p])}) {v:.2f}' for p, v in sorted(pm.items())) + f'  -> spread {SPREAD[f]:.2f}')
print(' C-N only (n = 6): ' + ', '.join(f'{f} {[round(KS[f][s],2) for s in groups["CN"]]}' for f in FORMS[:1] + FORMS[3:]))
print(' by element (non-C atom): ' + ', '.join(f'{e}: ' + ' '.join(str(None if KS["P1"][s] is None else round(KS["P1"][s],2)) for s in ORDER if element(s) == e) for e in 'NOSP'))

# ---------- Section 2: LOSO
print('\nSection 2: (G) global kappa, leave-one-species-out (13 train / 1 test); pair + kappa picked per fold on the training curves; n = 14 test curves')
RES = {}
def loso(forms, groupfn=None, label=''):
    tests = {}; picks = {}
    for sp in ORDER:
        train = [s for s in ORDER if s != sp] if groupfn is None else [s for s in ORDER if s != sp and groupfn(s) == groupfn(sp)]
        f, i = best(train, forms); picks[sp] = (f, float(np.exp(LK[i]))); tests[sp] = TAB[f][(i, sp)]
    return tests, picks
def summ(tests, sel, tag):
    ln = med([tests[s]['lnabs'] for s in sel]); rm = med([tests[s]['rms'] for s in sel]); tl = med([tests[s]['tail'] for s in sel])
    inb = sum(1 / 1.5 <= tests[s]['ratio'] <= 1.5 for s in sel)
    print(f'  {tag:44s} n={len(sel):2d} med|ln| {ln:.3f}  med RMS {rm:6.2f}  med tail RMS {tl:6.2f}  in band {inb}/{len(sel)}  floored {sum(tests[s]["floored"] for s in sel)}')
    return {'n': len(sel), 'lnabs': ln, 'rms': rm, 'tail': tl, 'in_band': inb}
for label, forms in (('two-term (P chosen per fold)', FORMS[:3]), ('Morse, free curvature', ['morse']), ('P1 only', ['P1']), ('P2 only', ['P2']), ('P3 only', ['P3'])):
    tests, picks = loso(forms)
    cnt = {}
    for v in picks.values(): cnt[v[0]] = cnt.get(v[0], 0) + 1
    ks = [v[1] for v in picks.values()]
    print(f' {label}: picks {cnt}, fold kappa median {med(ks):.2f} (min {min(ks):.2f}, max {max(ks):.2f})')
    RES[label] = {'all14': summ(tests, ORDER, label + ' all'), 'n10': summ(tests, SEL10, label + ' n10'), 'tests': tests, 'picks': {s: list(v) for s, v in picks.items()}}
full = {lab: best(ORDER, fs) for lab, fs in (('two-term', FORMS[:3]), ('morse', ['morse']), ('P1', ['P1']), ('P2', ['P2']), ('P3', ['P3']))}
print(' in-sample pooled (all 14) best: ' + '; '.join(f'{k}: {f} kappa {np.exp(LK[i]):.2f} mean|ln| {score(f,i,ORDER)[0]:.3f} mean RMS {score(f,i,ORDER)[1]:.2f}' for k, (f, i) in full.items()))
print(' validity (single minimum, monotonic) at the in-sample pooled kappa, species valid of 14: ' + ', '.join(f'{k} {sum(VAL[full[k][0]][(full[k][1], s)] for s in ORDER)}' for k in full) + '; a at f = 1.0 frame, two-term in-sample: ' + str([round(AV[full['two-term'][0]][(full['two-term'][1], s)], 2) for s in ORDER]))
print(' validity in LOSO test picks (two-term):', sum(VAL[RES['two-term (P chosen per fold)']['picks'][s][0]][(int(np.argmin(abs(LK - np.log(RES['two-term (P chosen per fold)']['picks'][s][1])))), s)] for s in ORDER), 'of 14')
kp = [np.exp(LK[full[k][1]]) for k in ('P1', 'P2', 'P3')]
print(f' pooled kappa between exponent pairs P1/P2/P3 (in-sample): {[round(float(x),2) for x in kp]}, max/min {max(kp)/min(kp):.2f}')

print('\nSection 3: (E) kappa per element, (P) per element pair, LOSO within the group; n = number of test curves')
for label, fn, grp in (('(E) N-containing (C-N, N-N)', lambda s: element(s), 'N'), ('(P) C-N pair', lambda s: dat[s]['pair'], 'CN')):
    for lab, forms in (('two-term', FORMS[:3]), ('Morse', ['morse'])):
        tests = {}; picks = {}
        sel = [s for s in ORDER if fn(s) == grp]
        for sp in sel:
            tr = [s for s in sel if s != sp]; f, i = best(tr, forms); picks[sp] = (f, float(np.exp(LK[i]))); tests[sp] = TAB[f][(i, sp)]
        print(f'  {label} {lab}: picks {sorted({(a,round(b,2)) for a,b in picks.values()})}')
        RES[f'{label} {lab}'] = summ(tests, sel, f'{label} {lab}')
    tm = {'(E) N-containing (C-N, N-N)': None}
print('  tail_match on the same C-N subset (Q18): median |ln| 0.106, RMS 23.4 (n = 6). Pairs C-O, C-S, C-P, N-N (n = 2): no statement (n < 3).')

# ---------- Section 4: success rule
G = RES['two-term (P chosen per fold)']['all14']; M = RES['Morse, free curvature']['all14']
c1 = G['lnabs'] < TM_LN; c2 = G['rms'] <= TM_RMS; c3 = SPREAD['P1'] <= 2 and SPREAD['P2'] <= 2 and SPREAD['P3'] <= 2
print('\nSection 4: pre-registered rule')
print(f'  (1) LOSO median |ln| {G["lnabs"]:.3f} < {TM_LN}: {c1};  (2) LOSO median RMS {G["rms"]:.2f} <= {TM_RMS}: {c2};  (3) kappa spread between element pairs <= 2 (P1 {SPREAD["P1"]:.2f}, P2 {SPREAD["P2"]:.2f}, P3 {SPREAD["P3"]:.2f}; pair n = 6,2,2,2,2): {c3}')
def tailwins(tA, tB, sel=ORDER):
    return sum(tA[s]['tail'] < tB[s]['tail'] for s in sel)
tw_loso = tailwins(RES['two-term (P chosen per fold)']['tests'], RES['Morse, free curvature']['tests'])
best_tt = full['two-term'][0]
def ks_metrics(f):
    out = {}
    for sp in ORDER:
        if KS[f][sp] is None: out[sp] = None; continue
        E, _, _ = curve(sp, f, KS[f][sp]); out[sp] = metrics(E, dat[sp]['dl'])
    return out
KM = {f: ks_metrics(f) for f in FORMS}
print('  rise-matched (kappa* per species) shape comparison, median RMS / median tail RMS (kcal/mol), species with a root:')
for f in FORMS:
    v = [s for s in ORDER if KM[f][s]]
    print(f'    {f:6s} n={len(v)} med RMS {med([KM[f][s]["rms"] for s in v]):.2f}  med tail {med([KM[f][s]["tail"] for s in v]):.2f}  med |ln| {med([KM[f][s]["lnabs"] for s in v]):.3f}')
tw_ks = {}
for f in FORMS[:3]:
    both = [s for s in ORDER if KM[f][s] and KM['morse'][s]]
    tw_ks[f] = (sum(KM[f][s]['tail'] < KM['morse'][s]['tail'] for s in both), len(both), sum(KM[f][s]['rms'] < KM['morse'][s]['rms'] for s in both))
    print(f'    tail RMS two-term {f} < Morse: {tw_ks[f][0]}/{tw_ks[f][1]};  total RMS lower: {tw_ks[f][2]}/{tw_ks[f][1]}')
print(f'  LOSO (pooled kappa) tail RMS two-term < Morse: {tw_loso}/14; median |ln| two-term {G["lnabs"]:.3f} vs Morse {M["lnabs"]:.3f}')
extra = (G['lnabs'] < M['lnabs']) and tw_loso >= 11 and all(v[0] >= 11 for v in tw_ks.values() if v[1] >= 11) and (tw_ks[best_tt][0] >= 11 if best_tt in tw_ks else True)
print(f'  extra over Morse (rule: both views, lower |ln| and tail win >= 11/14): {extra}')
print('  verdict:', 'yes' if (c1 and c2 and c3) else ('(1),(2) met, (3) violated or not decidable' if (c1 and c2) else 'not met'))

# ---------- Section 5: tail shape: ratio of energy at 1.5 Re (rise-matched) to DLPNO
print('\nSection 5: tail at the rise-matched kappa*: ratio (E(f) - Emin)/(DLPNO) at f = 1.40, 1.50, 1.60, median (min..max) over species with root')
for f in FORMS:
    v = [s for s in ORDER if KS[f][s] is not None]; out = []
    for ff in (1.40, 1.50, 1.60):
        j = int(np.argmin(abs(F - ff))); q = []
        for s in v:
            E, _, _ = curve(s, f, KS[f][s]); dl = dat[s]['dl']; q.append((E[j] - E[:I125 + 1].min()) / (dl[j] - dl[:I125 + 1].min()))
        out.append(f'{ff:.2f}: {med(q):.2f} ({min(q):.2f}..{max(q):.2f})')
    print(f'  {f:6s} n={len(v)}  ' + '  '.join(out))
j = int(np.argmin(abs(F - 1.5)))
print('  b2 (strength, kappa as recorded) same quantity: median ' + f'{med([(dat[s]["tot"][j]-dat[s]["tot"][:I125+1].min())/(dat[s]["dl"][j]-dat[s]["dl"][:I125+1].min()) for s in ORDER]):.2f} (n = 14)')

# ---------- Section 6: Hessian reference
print('\nSection 6: reference Hessians (r2SCAN-3c Opt Freq, ORCA) vs DLPNO curvature vs Gaussian core; k in kcal/mol/A^2; rigid shift of the moved atoms along the bond (the scan displacement)')
HS = {'ch3nh_m': 'A8b_CH3NH_m', 'ch3nh2': 'A1n_mol_CH3NH2', 'ch3ph_m': 'A8b_CH3PH_m', 'ch3ph2': 'A1n_mol_CH3PH2', 'ch3o_m': 'A8_CH3O_m', 'ch3oh': 'A1_mol_CH3OH', 'ch3s_m': 'A8_CH3S_m',
      'ch3sh': 'A1_mol_CH3SH', 'me2n_m': 'A9_Me2N', 'me2nh': 'A9_Me2NH', 'n2h3_m': 'H13_N2H3_A', 'n2h4': 'H13b_N2H3_HA'}
def read_hess(path):
    L = open(path).read().split('\n'); i = L.index('$hessian'); n = int(L[i + 1]); H = np.zeros((n, n)); i += 2
    done = 0
    while done < n:
        cols = [int(x) for x in L[i].split()]; i += 1
        for r in range(n): p = L[i + r].split(); H[int(p[0]), cols] = [float(x) for x in p[1:]]
        i += n; done += len(cols)
    j = L.index('$atoms'); na = int(L[j + 1]); X = np.array([[float(x) for x in L[j + 2 + a].split()[2:5]] for a in range(na)])
    return H, X
rows = []
for sp in ORDER:
    path = f'{Q0}/{HS[sp]}/inp.hess' if sp in HS else f'{R}/revgfnff_q15/runs_orca/opt_{sp}/inp.hess'
    rr = ref['species'][sp]; H, X = read_hess(path); i, j, mv = rr['i'], rr['j'], rr['moved']
    dbond = np.linalg.norm(X[i] - X[j]) * B2A
    u = np.zeros(3 * len(X)); e = (X[j] - X[i]) / np.linalg.norm(X[j] - X[i])
    for a in mv: u[3 * a:3 * a + 3] = e
    krr = float(u @ H @ u) * K / B2A ** 2
    d = dat[sp]; r = F * d['re']; dl = d['dl']; ii = min(max(int(np.argmin(dl[:I125 + 1])), 1), len(F) - 2); kD = 2 * np.polyfit(r[ii - 1:ii + 2], dl[ii - 1:ii + 2], 2)[0]
    s1 = d['st'][2]; kg = 2 * s1['alpha'] * abs(s1['fc']) * K / B2A ** 2
    rows.append((sp, dbond, rr['re'], krr, kD, kg))
print(f'{"species":13s} {"R_hess":>7s} {"Re_q15":>7s} {"k_r2SCAN":>9s} {"k_DLPNO":>8s} {"k_gauss":>8s} {"r2/DLPNO":>8s} {"g/DLPNO":>7s} {"g/r2":>6s}')
for sp, db, re_, kr, kD, kg in rows: print(f'{sp:13s} {db:7.4f} {re_:7.4f} {kr:9.0f} {kD:8.0f} {kg:8.0f} {kr/kD:8.2f} {kg/kD:7.2f} {kg/kr:6.2f}')
rr_ = [r[3] / r[4] for r in rows]; gr = [r[5] / r[4] for r in rows]; g2 = [r[5] / r[3] for r in rows]
print(f'  n = {len(rows)}: median k_r2SCAN/k_DLPNO {med(rr_):.2f} (min {min(rr_):.2f}, max {max(rr_):.2f}); k_gauss/k_DLPNO {med(gr):.2f}; k_gauss/k_r2SCAN {med(g2):.2f} (min {min(g2):.2f}, max {max(g2):.2f})')
print(f'  stretch frequency scales with sqrt(k): sqrt(1/0.51 median) factor needed vs DLPNO = {np.sqrt(1/med(gr)):.2f}; vs Hessian k_rr = {np.sqrt(1/med(g2)):.2f}. Model frequencies: not available (no curcuma Hessian run); only the sqrt(kappa) factor is stated.')
print('  median sqrt(kappa*) (P1, Morse): %.2f, %.2f (n = 14, 14)' % (med([np.sqrt(v) for v in KS['P1'].values() if v]), med([np.sqrt(v) for v in KS['morse'].values() if v])))

# ---------- Section 7 (POST HOC, not in PREREG): kappa_i = k_DLPNO / k_gauss per species (harmonic curvature matched exactly, depth D6 kept)
print('\nSection 7 (POST HOC): per-species kappa_i = k_DLPNO/k_gauss (curvature at the minimum equals DLPNO, depth = model D6); rise ratio at 1.25 Re, n = 14')
KH = {r[0]: r[4] / r[5] for r in rows}
print('  kappa_i: ' + ' '.join(f'{KH[s]:.2f}' for s in ORDER) + f'  median {med(list(KH.values())):.2f}')
for f in FORMS:
    mm = {s: metrics(curve(s, f, KH[s])[0], dat[s]['dl']) for s in ORDER}
    print(f'  {f:6s} median ratio {med([mm[s]["ratio"] for s in ORDER]):.2f} (min {min(mm[s]["ratio"] for s in ORDER):.2f}, max {max(mm[s]["ratio"] for s in ORDER):.2f}), median |ln| {med([mm[s]["lnabs"] for s in ORDER]):.3f}, '
          f'median RMS {med([mm[s]["rms"] for s in ORDER]):.2f}, median tail RMS {med([mm[s]["tail"] for s in ORDER]):.2f}, in band {sum(1/1.5<=mm[s]["ratio"]<=1.5 for s in ORDER)}/14')
json.dump({'kstar': KS, 'spread': SPREAD, 'loso': {k: {kk: vv for kk, vv in v.items() if kk != 'tests'} if isinstance(v, dict) and 'tests' in v else v for k, v in RES.items()},
           'hessian': [dict(zip(('sp', 'R_hess', 'Re', 'k_r2scan', 'k_dlpno', 'k_gauss'), r)) for r in rows]}, open(f'{HERE}/q20_results.json', 'w'), indent=1)
