#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q18; AI-generated, machine-run only, not reviewed). Criteria: PREREG.md (fixed before the fits).
"""Generalised LJ (n,m) bond well vs gauss/mg3/strength/tail_match on the 14 DLPNO stretch curves. python3 q18_lj.py > q18_lj.out (writes q18_results.json)"""
import json, os, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(HERE)
K = 627.5094740631; A2B = 1 / 0.529177210903
F = np.round(np.arange(0.90, 1.6001, 0.05), 2); I125 = int(np.argmin(abs(F - 1.25)))
ref = json.load(open(f'{R}/revgfnff_q15/q15_ref.json')); T = json.load(open(f'{R}/revgfnff_q16/q16_terms.json'))
CF = json.load(open(f'{R}/revgfnff_q16/q16_curves_final.json'))
ORDER = ['ch3nh_m', 'ch3nh2', 'ch3ph_m', 'ch3ph2', 'ch3o_m', 'ch3oh', 'ch3s_m', 'ch3sh', 'me2n_m', 'me2nh', 'n2h3_m', 'n2h4', 'vinylamide_m', 'vinylamine']
RAD = {'H': .32, 'C': .75, 'N': .71, 'O': .64, 'P': 1.09, 'S': 1.04}      # element_tables.h ATOMIC_RAD_ANGSTROM
U1, U2 = 0.20, 0.40
GRID = [(n, m) for m in range(2, 9) for n in range(3, 13) if n > m]
FLOOR = 0.05
CUT4 = ['ch3ph_m', 'ch3ph2', 'ch3s_m', 'ch3sh']

def lj(r, r0, D, n, m):
    x = r / r0
    return D * (m / (n - m) * x ** (-n) - n / (n - m) * x ** (-m))

def shape_metrics(E_kcal, dl):
    """E_kcal: 15 energies (kcal/mol). returns ratio, rms (Q15 definitions) against dl = DLPNO energies (kcal/mol)"""
    E = np.asarray(E_kcal); rise = E[I125] - E[:I125 + 1].min(); rd = dl[I125] - dl[:I125 + 1].min()
    ratio = rise / rd; r_eff = max(ratio, FLOOR)
    rms = float(np.sqrt(np.mean(((E - E.min()) - (dl - dl.min())) ** 2)))
    return {'ratio': float(ratio), 'lnabs': float(abs(np.log(r_eff))), 'rms': rms, 'floored': bool(ratio <= FLOOR), 'rise': float(rise)}

def ssm(t):
    t = min(1.0, max(0.0, t)); return t ** 3 * (10 + t * (-15 + 6 * t))

def strength_well(x, fc, alpha, D, dD, Rc, tail_match=False):
    """form-6 kernel of ff_workspace_gfnff.cpp (w = 1, no HB, no fading): E = (1-S)(Eg - dD) + S Em"""
    kb = abs(fc); a = np.sqrt(alpha * kb / D)
    if tail_match:
        xe = U2 * Rc; share = 1 - np.exp(-alpha * xe * xe); a = -np.log(1 - np.sqrt(share)) / xe
    Eg = fc * np.exp(-alpha * x * x); S = ssm((x / Rc - U1) / (U2 - U1)); y = np.exp(-min(max(a * x, -50), 200))
    Em = -D * (2 * y - y * y)
    return (1 - S) * (Eg - dD) + S * Em

dat = {}
for sp in ORDER:
    rr = ref['species'][sp]; dl = np.array(rr['E']) * K; re_ = rr['re']
    a_ = {'dl': dl, 're': re_, 'pair': ''.join(sorted([rr['sym_i'], rr['sym_j']])), 'sym': (rr['sym_i'], rr['sym_j'])}
    for arm in ('gfnff', 'b2', 'b2_gauss', 'b2_mg3'):
        fr = T[sp][arm]; a_[arm + '_tot'] = np.array([f['rows']['Total'] for f in fr]) * K
        a_[arm + '_st'] = [f.get('stretched') for f in fr]
    a_['tm_tot'] = np.array(CF[sp]['b2+X']['E']) * K
    dat[sp] = a_

# ---------- section 1: rebuild plausibility
print('Section 1: rebuilt model forms vs recorded arms (kcal/mol); dev = max over frames of |rebuilt - recorded| of the TOTAL; scale = E(1.6 or last) - E(0.9) span; n = 14 species')
rebuilt = {}; P1 = []
for sp in ORDER:
    d = dat[sp]; Rc = (RAD[d['sym'][0]] + RAD[d['sym'][1]]) * A2B; st = d['b2_st']
    fr0 = st[0]; fc, alpha = fr0['fc'], fr0['alpha']
    Eg0 = fc * np.exp(-alpha * (fr0['r'] - fr0['r0']) ** 2); dD = Eg0 - fr0['well']; D = abs(fc) + dD; g = D / abs(fc)     # f = 0.90 frame is below u1 (u<0)
    out = {}
    for name, arm in (('gauss', 'b2_gauss'), ('strength', 'b2'), ('tail_match', 'tm')):
        tot = d[arm + '_tot'].copy(); b2tot = d['b2_tot']
        if name == 'tail_match': ref_tot = d['tm_tot']
        else: ref_tot = d[arm + '_tot']
        new = b2tot.copy()
        for k, s in enumerate(d['b2_st']):
            if s is None: continue
            x = s['r'] - s['r0']; Dk = abs(s['fc']) * g; dDk = Dk - abs(s['fc'])     # g = depth factor of the bond (topology constant), fc may change per frame
            wl = {'gauss': s['fc'] * np.exp(-s['alpha'] * x * x),
                  'strength': strength_well(x, s['fc'], s['alpha'], Dk, dDk, Rc),
                  'tail_match': strength_well(x, s['fc'], s['alpha'], Dk, dDk, Rc, True)}[name]
            new[k] = b2tot[k] - s['well'] * K + wl * K
        out[name] = new; dv = new - ref_tot; dev = float(np.max(abs(dv - dv[0]))); span = float(np.max(ref_tot) - np.min(ref_tot))   # shape deviation: constant offset at f = 0.9 removed (other bonds' depth constants differ between arms)
        P1.append((sp, name, dev, span, dev / span, float(np.max(abs(dv)))))
    rebuilt[sp] = out; d['D6'] = D; d['g'] = g; d['dD'] = dD; d['Rc'] = Rc
print('max|dev| = max over frames of |(rebuilt - recorded) - (rebuilt - recorded)(f=0.9)|; raw = without removing the f=0.9 offset')
print(f'{"species":13s} {"form":11s} {"max|dev|":>10s} {"span":>9s} {"rel":>9s} {"raw":>8s}')
for sp, nm, dv, spn, rel, raw in P1: print(f'{sp:13s} {nm:11s} {dv:10.5f} {spn:9.2f} {rel:9.2e} {raw:8.3f}')
print('worst rel per form:', {nm: max(r[4] for r in P1 if r[1] == nm) for nm in ('gauss', 'strength', 'tail_match')})
print('n species with rel <= 1e-3 per form (of 14):', {nm: sum(r[4] <= 1e-3 for r in P1 if r[1] == nm) for nm in ('gauss', 'strength', 'tail_match')})
NEU = ['ch3nh2', 'ch3ph2', 'ch3oh', 'ch3sh', 'me2nh', 'n2h4', 'vinylamine']
print('neutrals (n=7) with rel <= 1e-3 per form:', {nm: [r[0] for r in P1 if r[1] == nm and r[0] in NEU and r[4] > 1e-3] for nm in ('gauss', 'strength', 'tail_match')}, '(listed = exceeding)')

# ---------- model arms metrics
def arm_metrics(getE):
    return {sp: shape_metrics(getE(sp), dat[sp]['dl']) for sp in ORDER}
MODEL = {'gfnff': arm_metrics(lambda s: dat[s]['gfnff_tot']), 'gauss': arm_metrics(lambda s: dat[s]['b2_gauss_tot']),
         'mg3': arm_metrics(lambda s: dat[s]['b2_mg3_tot']), 'strength': arm_metrics(lambda s: dat[s]['b2_tot']),
         'tail_match': arm_metrics(lambda s: dat[s]['tm_tot'])}
def med(M, key, sel=ORDER): return float(np.median([M[s][key] for s in sel]))
SEL10 = [s for s in ORDER if s not in CUT4]
print('\nSection 2: model forms against DLPNO (static): median |ln ratio|, median RMS_form kcal/mol, n in band 1/1.5..1.5; n = 14 (and 10 without S-C/P-C cut)')
for nm, M in MODEL.items():
    inb = sum(1 / 1.5 <= M[s]['ratio'] <= 1.5 for s in ORDER); inb10 = sum(1 / 1.5 <= M[s]['ratio'] <= 1.5 for s in SEL10)
    print(f'  {nm:11s} med|ln| {med(M,"lnabs"):.3f} (n10 {med(M,"lnabs",SEL10):.3f})  med RMS {med(M,"rms"):6.2f} (n10 {med(M,"rms",SEL10):6.2f})  in band {inb}/14 ({inb10}/10)  floored {sum(M[s]["floored"] for s in ORDER)}')

# ---------- LJ curves
def curve_A(sp, n, m, mode='curv'):
    d = dat[sp]; dl = d['dl']; i = int(np.argmin(dl[:I125 + 1])); i = min(max(i, 1), len(F) - 2)
    r = F * d['re']
    c = np.polyfit(r[i - 1:i + 2], dl[i - 1:i + 2], 2); r0 = -c[1] / (2 * c[0]); k = 2 * c[0]
    if mode == 'curv': D = k * r0 ** 2 / (n * m); return lj(r, r0, D, n, m), D, r0
    base = lj(r, r0, 1.0, n, m); D = float(np.dot(base - base.min(), dl - dl.min()) / np.dot(base - base.min(), base - base.min()))
    return D * base, D, r0
def curve_B(sp, n, m, mode='B1'):
    d = dat[sp]; tot = d['b2_tot'].copy(); r = F * d['re'] * A2B; last = None; Ds = []
    s0 = d['b2_st'][0]
    for k, s in enumerate(d['b2_st']):
        if s is not None: last = s
        s = last; r0 = s['r0']
        D = 2 * s['alpha'] * abs(s['fc']) * r0 ** 2 / (n * m) if mode == 'B1' else abs(s['fc']) * d['g']
        if d['b2_st'][k] is not None: tot[k] -= d['b2_st'][k]['well'] * K
        tot[k] += lj(r[k], r0, D, n, m) * K; Ds.append(D)
    return tot, Ds[0] * K
# plausibility of LJ normalisation
x = np.linspace(.5, 3, 2001); e = lj(x, 1.0, 1.0, 9, 4); assert abs(e.min() + 1) < 1e-6 and abs(x[np.argmin(e)] - 1) < 2e-3
for (n, m) in [(6, 3), (12, 6), (5, 2)]:
    h = 1e-4; ee = lambda z: lj(z, 1.0, 1.0, n, m); assert abs((ee(1 + h) - 2 * ee(1) + ee(1 - h)) / h ** 2 - n * m) < 1e-3
print('\nLJ normalisation and curvature D n m / r0^2 checked numerically.')

def metrics_for(kind, sp, n, m):
    if kind == 'A': E, *_ = curve_A(sp, n, m)
    elif kind == 'A2': E, *_ = curve_A(sp, n, m, 'ls')
    else: E, _ = curve_B(sp, n, m, kind)
    return shape_metrics(E, dat[sp]['dl'])
res = {}
for kind in ('A', 'A2', 'B1', 'B2'):
    res[kind] = {(n, m): {sp: metrics_for(kind, sp, n, m) for sp in ORDER} for (n, m) in GRID}
def score(kind, sp_list, nm):
    return np.mean([res[kind][nm][s]['lnabs'] for s in sp_list]), np.mean([res[kind][nm][s]['rms'] for s in sp_list])
def best(kind, sp_list, grid=GRID):
    return min(grid, key=lambda nm: (round(score(kind, sp_list, nm)[0], 9), score(kind, sp_list, nm)[1]))
TM = MODEL['tail_match']; out = {'model': MODEL}
def loso(kind, groups=None):
    """groups: None = all species pooled (a); else dict pair -> species (b): train within pair"""
    tests = {}; picks = {}
    for sp in ORDER:
        train = [s for s in ORDER if s != sp] if groups is None else [s for s in groups[dat[sp]['pair']] if s != sp]
        nm = best(kind, train); picks[sp] = nm; tests[sp] = res[kind][nm][sp]
    return tests, picks
def summarise(kind, tests, sel, tag):
    ln = float(np.median([tests[s]['lnabs'] for s in sel])); rm = float(np.median([tests[s]['rms'] for s in sel]))
    ln_t = float(np.median([TM[s]['lnabs'] for s in sel])); rm_t = float(np.median([TM[s]['rms'] for s in sel]))
    better = (ln < ln_t) and (rm <= rm_t)
    inb = sum(1 / 1.5 <= tests[s]['ratio'] <= 1.5 for s in sel)
    print(f'  {tag:34s} n={len(sel):2d}  LJ med|ln| {ln:.3f} vs tail_match {ln_t:.3f}; LJ med RMS {rm:6.2f} vs {rm_t:6.2f}; in band {inb}/{len(sel)}; floored {sum(tests[s]["floored"] for s in sel)}  -> better: {better}')
    return {'lnabs': ln, 'rms': rm, 'tm_lnabs': ln_t, 'tm_rms': rm_t, 'better': bool(better), 'n': len(sel), 'in_band': inb}
print('\nSection 3: (a) one (n,m) for all pairs, leave-one-species-out (13 train / 1 test), n = 14; training objective = mean |ln ratio|, tie mean RMS')
verdict = {}
for kind in ('A', 'B1', 'A2', 'B2'):
    tests, picks = loso(kind); vals = {s: picks[s] for s in ORDER}
    print(f' reading {kind}: picks per fold {dict(sorted({str(v): list(vals.values()).count(v) for v in set(vals.values())}.items()))}')
    verdict[kind] = {'all14': summarise(kind, tests, ORDER, f'{kind}(a) LOSO, all 14'), 'n10': summarise(kind, tests, SEL10, f'{kind}(a) LOSO, 10 without cut'),
                     'picks': {s: list(vals[s]) for s in ORDER}, 'tests': tests}
    full = best(kind, ORDER); sc = score(kind, ORDER, full)
    print(f'   in-sample best (n,m) all 14: {full}, mean|ln| {sc[0]:.3f}, mean RMS {sc[1]:.2f}  (information, not the test)')
    verdict[kind]['insample'] = {'nm': list(full), 'lnabs': float(sc[0]), 'rms': float(sc[1])}
print('\nSection 3b: (b) per element pair; n per pair: ' + str({p: sum(dat[s]['pair'] == p for s in ORDER) for p in sorted({dat[s]['pair'] for s in ORDER})}))
groups = {}
for s in ORDER: groups.setdefault(dat[s]['pair'], []).append(s)
for kind in ('A', 'B1'):
    nc = groups['CN']; tests = {}; picks = {}
    for sp in nc:
        nm = best(kind, [s for s in nc if s != sp]); picks[sp] = nm; tests[sp] = res[kind][nm][sp]
    print(f' reading {kind} N-C LOSO within pair (5 train/1 test), picks {sorted({str(v) for v in picks.values()})}')
    verdict[kind]['pairNC'] = summarise(kind, tests, nc, f'{kind}(b) N-C only')
    for p, sl in groups.items():
        if p == 'CN': continue
        nm = best(kind, sl); sc = score(kind, sl, nm)
        print(f'   pair {p} n={len(sl)}: in-sample best {nm}, mean|ln| {sc[0]:.3f}  (n<3: no statement)')
# fixed-(n,m) in-sample landscape for reference B1 and A
print('\nSection 4: best 5 fixed (n,m) in-sample (all 14), mean |ln ratio| / mean RMS')
for kind in ('A', 'B1'):
    rk = sorted(GRID, key=lambda nm: (score(kind, ORDER, nm)))[:5]
    print(f' {kind}: ' + '; '.join(f'{nm} {score(kind,ORDER,nm)[0]:.3f}/{score(kind,ORDER,nm)[1]:.2f}' for nm in rk))
nm_cmp = [(6, 3), (12, 6), (9, 6), (8, 4), (4, 2), (6, 4)]
print(' selected (n,m): ratio (rise/DLPNO) per species')
for kind in ('A', 'B1'):
    for nm in [best(kind, ORDER), (12, 6)]:
        print(f'  {kind} {nm}: ' + ' '.join(f'{res[kind][nm][s]["ratio"]:.2f}' for s in ORDER))
print('  tail_match   : ' + ' '.join(f'{TM[s]["ratio"]:.2f}' for s in ORDER)); print('  species order: ' + ' '.join(ORDER))
# implied depths B1 (kcal/mol) for the best fixed pair vs D6
nmB = best('B1', ORDER)
print(f'\nImplied LJ depth in B1 at the in-sample best {nmB} vs model strength depth D6 (kcal/mol; kJ/mol = x 4.184), per species:')
print('  ' + ' '.join(f'{s}:{curve_B(s,*nmB)[1]:.0f}/{dat[s]["D6"]*K:.0f}' for s in ORDER))
vv = {k: verdict[k]['all14']['better'] for k in ('A', 'B1')}
# ---------- diagnostics and late (post hoc) exploration
print('\nSection 5: curvature of the Gaussian core 2 alpha |k_b| (model, stretched bond, f=1.0 frame) against the DLPNO curvature at the minimum (3-point parabola), ratio, n = 14')
rat = []
for sp in ORDER:
    d = dat[sp]; i = min(max(int(np.argmin(d['dl'][:I125 + 1])), 1), len(F) - 2); r = F * d['re']
    c = np.polyfit(r[i - 1:i + 2], d['dl'][i - 1:i + 2], 2); kD = 2 * c[0]            # kcal/mol/A^2
    s1 = d['b2_st'][2]; kM = 2 * s1['alpha'] * abs(s1['fc']) * K / (0.529177210903 ** 2)
    rat.append(kM / kD); print(f'  {sp:13s} k_gauss {kM:6.0f}  k_DLPNO {kD:6.0f} kcal/mol/A^2  ratio {kM/kD:5.2f}')
print(f'  median ratio {np.median(rat):.2f}, min {min(rat):.2f}, max {max(rat):.2f}')

# model TOTAL curvature at its own minimum vs DLPNO (fairer than the Gaussian core alone)
print('\nSection 5b: curvature of the TOTAL curve at its grid minimum (3-point parabola, kcal/mol/A^2), model arm b2 and gfnff vs DLPNO; n = 14')
for arm in ('b2', 'gfnff'):
    q = []
    for sp in ORDER:
        d = dat[sp]; r = F * d['re']; kk = []
        for E in (d[arm + '_tot'], d['dl']):
            i = min(max(int(np.argmin(E[:I125 + 1])), 1), len(F) - 2); kk.append(2 * np.polyfit(r[i - 1:i + 2], E[i - 1:i + 2], 2)[0])
        q.append(kk[0] / kk[1])
    print(f'  {arm}: total-curve curvature ratio model/DLPNO median {np.median(q):.2f}, min {min(q):.2f}, max {max(q):.2f}')
print('\nSection 5c: reading A (4,2): implied well depth D = k r0^2/8 from the DLPNO curvature (kcal/mol), against the strength depth D6 of the model (n = 14)')
print('  ' + ' '.join(f'{sp}:{curve_A(sp,4,2)[1]:.0f}/{dat[sp]["D6"]*K:.0f}' for sp in ORDER))
print('  median implied/D6 ratio %.2f' % np.median([curve_A(sp, 4, 2)[1] / (dat[sp]['D6'] * K) for sp in ORDER]))
# control: Morse and Gaussian well in the A2 protocol (r0 = Re, curvature pinned to DLPNO, D least squares), in-sample (no (n,m) to select)
def ctrl(sp, kind):
    d = dat[sp]; dl = d['dl']; i = min(max(int(np.argmin(dl[:I125 + 1])), 1), len(F) - 2); r = F * d['re']
    c = np.polyfit(r[i - 1:i + 2], dl[i - 1:i + 2], 2); r0 = -c[1] / (2 * c[0]); k = 2 * c[0]; x = r - r0
    best_ = None
    for D in np.linspace(20, 600, 1161):
        if kind == 'morse': a = np.sqrt(k / (2 * D)); E = D * (1 - np.exp(-a * x)) ** 2
        else: E = -D * np.exp(-k / (2 * D) * x * x)
        sc = np.sum(((E - E.min()) - (dl - dl.min())) ** 2)
        if best_ is None or sc < best_[0]: best_ = (sc, E, D)
    return best_[1], best_[2]
print('\nSection 7 (POST HOC control, information only): Morse and Gaussian wells, r0 = DLPNO Re, curvature = DLPNO, one free D (least squares), vs LJ A2 (one free D, fixed (n,m)); n = 14')
for kind in ('morse', 'gauss'):
    mm = {sp: shape_metrics(ctrl(sp, kind)[0], dat[sp]['dl']) for sp in ORDER}
    print(f'  {kind:6s}: median |ln ratio| {med(mm,"lnabs"):.3f}, median RMS {med(mm,"rms"):.2f}, in band {sum(1/1.5<=mm[s]["ratio"]<=1.5 for s in ORDER)}/14; D median {np.median([ctrl(s,kind)[1] for s in ORDER]):.0f} kcal/mol')
for nm in [(4, 3), (4, 2)]:
    mm = {sp: metrics_for('A2', sp, *nm) for sp in ORDER}
    print(f'  LJ A2 {nm}: median |ln ratio| {med(mm,"lnabs"):.3f}, median RMS {med(mm,"rms"):.2f}, in band {sum(1/1.5<=mm[s]["ratio"]<=1.5 for s in ORDER)}/14; D median {np.median([curve_A(s,*nm,"ls")[1] for s in ORDER]):.0f} kcal/mol')
print('\nSection 6 (POST HOC, not in PREREG, information only): reading A with m = 1 allowed (n = 2..12, n > m), in-sample over all 14 and LOSO')
GRID2 = [(n, m) for m in range(1, 9) for n in range(2, 13) if n > m]
resA2 = {nm: {sp: metrics_for('A', sp, *nm) for sp in ORDER} for nm in GRID2}
sc2 = lambda sl, nm: (np.mean([resA2[nm][s]['lnabs'] for s in sl]), np.mean([resA2[nm][s]['rms'] for s in sl]))
top = sorted(GRID2, key=lambda nm: sc2(ORDER, nm))[:6]
print('  best 6 in-sample (mean|ln|/mean RMS): ' + '; '.join(f'{nm} {sc2(ORDER,nm)[0]:.3f}/{sc2(ORDER,nm)[1]:.2f}' for nm in top))
print('  fixed (n,m) in-sample, reading A, selected: ' + '; '.join(f'{nm} {sc2(ORDER,nm)[0]:.3f}/{sc2(ORDER,nm)[1]:.2f}' for nm in [(4, 2), (6, 3), (12, 6), (9, 6), (8, 4), (3, 2), (2, 1), (3, 1), (4, 1)]))
pk = {sp: min(GRID2, key=lambda nm: sc2([s for s in ORDER if s != sp], nm)) for sp in ORDER}
tl = np.median([resA2[pk[s]][s]['lnabs'] for s in ORDER]); print(f'  LOSO picks {sorted({str(v) for v in pk.values()})}, median |ln| {tl:.3f}')
print('\nVerdict by the pre-registered rule (all 14 LOSO):', vv, '=>', 'yes' if all(vv.values()) else ('only in reading ' + ','.join(k for k, v in vv.items() if v) if any(vv.values()) else 'no'))
json.dump({'model': MODEL, 'verdict': {k: {kk: vv_ for kk, vv_ in v.items() if kk != 'tests'} for k, v in verdict.items()}}, open(f'{HERE}/q18_results.json', 'w'), indent=1)
