#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q29). Evaluation exactly after PREREG.md (definitions D1-D8, section 3 reproduction, section 4 verdict rules).
# usage: python3 evaluate.py > evaluate.out   (writes evaluate.json)
import os, re, json, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); EV = os.path.abspath(f'{HERE}/../revgfnff_q2b_evb')
EH = 627.509474; KJ = 4.184; SEED = 20261213
TERMS = ['Bond', 'Angle', 'Dihedral', 'Inversion', 'sTors', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)', 'Coulomb', 'H-bonds', 'X-bonds',
         'ATM (3-body)', 'BATM', 'OverCoord']
GROUPS = {'Bond': ['Bond'], 'AngTors': ['Angle', 'Dihedral', 'Inversion', 'sTors'], 'Coulomb': ['Coulomb'], 'Disp': ['Dispersion', 'ATM (3-body)', 'BATM'],
          'Rep': ['Repulsion (bonded)', 'Repulsion (nonbond)'], 'HBXB': ['H-bonds', 'X-bonds'], 'Rest': ['OverCoord']}
GN = list(GROUPS)
out = []
def P(s=''): print(s); out.append(s)
def kj(x): return f'{x:.2f} ({x*KJ:.1f})'

def parse(arm, jid):
    s = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{HERE}/runs_{arm}/{jid}/out.log', errors='replace').read())
    E = float(re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s).group(1)); dec = s.split('Energy Decomposition')[-1]
    r = {t: (float(re.search(r'\[RESULT\]\s+' + re.escape(t) + r'\s+([+-]\d+\.\d+)', dec).group(1)) if re.search(r'\[RESULT\]\s+' + re.escape(t) + r'\s+([+-]\d+\.\d+)', dec) else 0.0) for t in TERMS}
    r['E'] = E; r['gate'] = abs(sum(r[t] for t in TERMS) - E); return r
man = json.load(open(f'{HERE}/manifest.json'))
f14 = json.load(open(f'{EV}/f14_species_table.json'))['species']
H = {1: json.load(open(f'{EV}/f115_holdout_eval.json'))['species'], 2: json.load(open(f'{EV}/f117_holdout2_eval.json'))['species'],
     3: json.load(open(f'{EV}/f124_holdout3_eval.json'))['species']}
f110 = json.load(open(f'{EV}/f110_esp_followup.json'))
# ---------------------------------------------------------------- new runs -> species rows
def species_rows(arm):
    R = []; gmax = 0
    for s in f14:
        a, b = parse(arm, s['ion_job']), parse(arm, s['neutral_job']); gmax = max(gmax, a['gate'], b['gate'])
        R.append(dict(label=s['label'], el=s['element'], role=s['role'], set='train', pa_dlpno=s['pa_dlpno'], pa=(b['E'] - a['E']) * EH,
                      dT={g: sum(b[t] - a[t] for t in GROUPS[g]) * EH for g in GN}, dTraw={t: (b[t] - a[t]) * EH for t in TERMS}))
    for k in (1, 2, 3):
        for s in H[k]:
            a, b = parse(arm, s['job_A']), parse(arm, s['job_HA']); gmax = max(gmax, a['gate'], b['gate'])
            R.append(dict(label=s['label'], el=s['element'], role='anion', set=f'h{k}', pa_dlpno=s['pa_dlpno'], pa=(b['E'] - a['E']) * EH,
                          dT={g: sum(b[t] - a[t] for t in GROUPS[g]) * EH for g in GN}, dTraw={t: (b[t] - a[t]) * EH for t in TERMS}))
    for r in R: r['err'] = r['pa'] - r['pa_dlpno']; r['chk'] = r['pa'] - sum(r['dT'].values())
    return R, gmax
RUN = {}
for arm in ('def', 'v1a'): RUN[arm], g = species_rows(arm); P(f'arm {arm}: {len(RUN[arm])} species rows, max |sum(rows)-E| = {g:.1e} Eh, max |PA - sum dT| = {max(abs(r["chk"]) for r in RUN[arm]):.1e} kcal/mol')
P(f'binary md5 of the run: {man["md5"]}; md5 now: {subprocess.run(["md5sum", man["binary"]], capture_output=True, text=True).stdout.split()[0]}; runs {man["n_runs"]}, nonzero rc {sum(1 for v in man["rc"].values() if v)}')

# ---------------------------------------------------------------- helpers
def mad(x): return float(np.mean(np.abs(x)))
def consts(rows, key): 
    d = {}
    for r in rows: d.setdefault(r['el'], []).append(key(r))
    return {e: float(np.mean(v)) for e, v in d.items()}
def loo(rows, key, mode='err'):
    """per element leave-one-out residual of  key(r) - mean(key(others)); elements with >= 2 members. returns residual list"""
    res = []
    for e in sorted({r['el'] for r in rows}):
        sub = [r for r in rows if r['el'] == e]
        if len(sub) < 2: continue
        v = np.array([key(r) for r in sub])
        for i in range(len(v)): res.append(v[i] - np.delete(v, i).mean())
    return np.array(res)
def within(rows, f):
    """within-element centred arrays of f(r)"""
    out = np.zeros(len(rows)); 
    for e in {r['el'] for r in rows}:
        ix = [i for i, r in enumerate(rows) if r['el'] == e]; v = np.array([f(rows[i]) for i in ix]); out[ix] = v - v.mean()
    return out
def pooled_r(rows, fx, fy):
    x, y = within(rows, fx), within(rows, fy); d = np.sqrt((x @ x) * (y @ y)); return (float(x @ y / d) if d > 0 else float('nan')), x, y

# ---------------------------------------------------------------- 3. reproduction on stored (old b2) data
P(); P('=== 3. Reproduction on the stored old-b2 data (md5 a8c2bedf) ===')
st = {s['label']: s for s in f14}
rows_old = []
for r in f110['aprime_rows']:
    s = st[r['label']]; rows_old.append(dict(label=r['label'], el=r['el'], role=r['role'], err=r['err_b2'], dT=r['dT'], pa_dlpno=s['pa_dlpno'], pa=s['pa_b2']))
def dTg(r, g): return sum(r['dT'][t] for t in GROUPS[g])
def variants(rows):
    return {'M0 (full model)': lambda r: r['err'], 'element constant only (model ignored)': lambda r: -r['pa_dlpno'],  # sign fixed below
            }
for role in ('anion', 'cation'):
    rs = [r for r in rows_old if r['role'] == role]
    cnt = {e: sum(1 for r in rs if r['el'] == e) for e in {r['el'] for r in rs}}
    rs2 = [r for r in rs if cnt[r['el']] >= 2]
    P(f'-- stored data, {role}, LOO within element (elements with >= 2 members), n = {len(rs2)} (of {len(rs)}):')
    V = [('M0 full model', lambda r: r['err']), ('element constant on the PA only', lambda r: r['pa_dlpno']),
         ('Bond removed, Coulomb x 1', lambda r: r['err'] - dTg(r, 'Bond')), ('Bond kept, Coulomb x 0.4', lambda r: r['err'] - 0.6 * dTg(r, 'Coulomb')),
         ('Bond removed, Coulomb x 0.4 (fixed)', lambda r: r['err'] - dTg(r, 'Bond') - 0.6 * dTg(r, 'Coulomb'))]
    for nm, f in V: P(f'   {nm:42s} MAD {kj(mad(loo(rs2, f)))}')
    rr = []
    for nm, g in (('Bond', 'Bond'), ('Coulomb', 'Coulomb')):
        r_, x, y = pooled_r(rs2, lambda r: dTg(r, g), lambda r: r['pa_dlpno']); P(f'   within-element r({nm}, DLPNO) = {r_:+.2f}, sd(term) {np.sqrt(x@x/len(x)):.1f}, sd(DLPNO) {np.sqrt(y@y/len(y)):.1f}, scale b = {x@y/(x@x):.2f}')
# (b) lambda factor on the whole PA, holdouts, old b2
tra = [s for s in f14 if s['role'] == 'anion']
byel = {}
for s in tra: byel.setdefault(s['element'], []).append(s)
mm = {e: np.mean([s['pa_b2'] for s in v]) for e, v in byel.items()}; rm = {e: np.mean([s['pa_dlpno'] for s in v]) for e, v in byel.items()}
num = sum(sum((s['pa_b2'] - mm[e]) * (s['pa_dlpno'] - rm[e]) for s in v) for e, v in byel.items() if len(v) > 1); den = sum(sum((s['pa_b2'] - mm[e]) ** 2 for s in v) for e, v in byel.items() if len(v) > 1)
lam = num / den; P(f'-- lambda (35 training anions, within-element slope DLPNO~model) = {lam:.3f} (review: 0.288)')
def pm(s, k): return s['pa_model'] if k < 3 else s['pa_model']['off']
rb = {}
for k in (1, 2, 3):
    sp = H[k]; e1 = np.array([rm[s['element']] + (pm(s, k) - mm[s['element']]) - s['pa_dlpno'] for s in sp]); eL = np.array([rm[s['element']] + lam * (pm(s, k) - mm[s['element']]) - s['pa_dlpno'] for s in sp])
    e0 = np.array([rm[s['element']] - s['pa_dlpno'] for s in sp])
    P(f'   hold-out {k} n = {len(sp)}: MAD lambda=1 {kj(mad(e1))}, lambda={lam:.3f} {kj(mad(eL))}, ratio {mad(eL)/mad(e1):.3f}; lambda=0 (constants from 35, model ignored) {kj(mad(e0))}')
# (c) hold-out 3 constants variants, old b2 stored
P('-- Hold-out 3 "element constant" variants (stored old-b2 data, n = 20, N 12 / P 8); PA = DLPNO reference, constant on the PA (model ignored) and constant on the error (M0 / V1a):')
ho3 = H[3]; t35 = [dict(el=s['element'], pa=s['pa_dlpno'], err=s['pa_b2'] - s['pa_dlpno']) for s in tra]
ho12 = [dict(el=s['element'], pa=s['pa_dlpno'], err=(s['err'])) for k in (1, 2) for s in H[k]]
def cvar(trainrows, key): return consts(trainrows, key)
d3 = json.load(open(f'{EV}/f124_holdout3_eval.json'))
def resid_const(sp, getval, cdict): return np.array([getval(s) - cdict[s['element']] for s in sp])
res = {}
for nm, getval in (('PA only (model ignored)', lambda s: s['pa_dlpno']), ('M0 = b2 old error', lambda s: s['err']['off']), ('V1a error', lambda s: s['err']['V1a'])):
    if nm.startswith('PA'): key = lambda r: r['pa']
    else: key = lambda r: r['err']
    c35 = cvar(t35, key); c69 = cvar(t35 + ho12, key) if not nm.startswith('V1a') else None
    c_in = consts([dict(el=s['element'], v=getval(s)) for s in ho3], lambda r: r['v'])
    loo_r = np.array([getval(s) - np.mean([getval(t) for t in ho3 if t['element'] == s['element'] and t is not s]) for s in ho3])
    row = {'train35': mad(resid_const(ho3, getval, c35)) if not nm.startswith('V1a') else None, 'tune69': mad(resid_const(ho3, getval, c69)) if c69 else None,
           'in_sample_h3': mad(resid_const(ho3, getval, c_in)), 'loo_h3': mad(loo_r)}
    res[nm] = row
    P(f'   {nm:26s} (i) train35 {row["train35"] if row["train35"] is None else round(row["train35"],2)} | (ii) tune69 {row["tune69"] if row["tune69"] is None else round(row["tune69"],2)} | (iii) in-sample H3 {row["in_sample_h3"]:.2f} | (iv) LOO H3 {row["loo_h3"]:.2f}')
P(f'   stored in f124 JSON: MAD off {d3["criteria"]["mad_off"]:.2f}, V1a {d3["criteria"]["mad_v"]:.2f} (constants from the 69 tuning anions on the error)')
# V1a with 69 from stored role constants
c69v = d3['constants']['V1a']; P(f'   V1a on error with the stored 69-constants: MAD {mad([s["err"]["V1a"] - c69v[s["element"]] for s in ho3]):.2f} (V1a constants for N/P were frozen from the 69 tuning anions of the V1a arm, not from the old-b2 error)')
# mean offsets N,P
for e in ('N', 'P'):
    a = [s['pa_dlpno'] for s in ho3 if s['element'] == e]; b = [r['pa'] for r in t35 + ho12 if r['el'] == e]; c = [r['pa'] for r in t35 if r['el'] == e]
    P(f'   mean DLPNO PA {e}: hold-out 3 {np.mean(a):.2f} (n={len(a)}, sd {np.std(a, ddof=1):.2f}); train35 {np.mean(c):.2f} (n={len(c)}, sd {np.std(c, ddof=1):.2f}); tune69 {np.mean(b):.2f} (n={len(b)}, sd {np.std(b, ddof=1):.2f})')
rep = {'loo_a': None}

# ---------------------------------------------------------------- 2. new b2: hold-out term tables
def block(arm):
    R = RUN[arm]; TRN = [r for r in R if r['set'] == 'train' and r['role'] == 'anion']; HO = [r for r in R if r['set'] != 'train']
    return TRN, HO
def crit(arm, boot=5000):
    TRN, HO = block(arm)
    c_err = consts(TRN, lambda r: r['err']); c_pa = consts(TRN, lambda r: r['pa_dlpno'])
    f_removed = lambda r: r['err'] - r['dT']['Bond'] - 0.6 * r['dT']['Coulomb']
    c_rem = consts(TRN, f_removed)
    e_m0 = np.array([r['err'] - c_err[r['el']] for r in HO]); e_pa = np.array([r['pa_dlpno'] - c_pa[r['el']] for r in HO]); e_t = np.array([f_removed(r) - c_rem[r['el']] for r in HO])
    rg = np.random.default_rng(SEED); n = len(HO); idx = rg.integers(0, n, (boot, n))
    R1 = np.array([np.mean(np.abs(e_t[i])) / np.mean(np.abs(e_pa[i])) for i in idx]); R2 = np.array([np.mean(np.abs(e_t[i])) / np.mean(np.abs(e_m0[i])) for i in idx])
    out = dict(n=n, mad_m0=mad(e_m0), mad_pa=mad(e_pa), mad_t=mad(e_t), R1=mad(e_t) / mad(e_pa), R2=mad(e_t) / mad(e_m0), R1ci=[float(np.percentile(R1, 2.5)), float(np.percentile(R1, 97.5))],
               R2ci=[float(np.percentile(R2, 2.5)), float(np.percentile(R2, 97.5))], per={})
    for nm, sel in (('h1', lambda r: r['set'] == 'h1'), ('h2', lambda r: r['set'] == 'h2'), ('h3', lambda r: r['set'] == 'h3')) + tuple((e, (lambda e: lambda r: r['el'] == e)(e)) for e in 'CNOPS'):
        ix = [i for i, r in enumerate(HO) if sel(r)]
        out['per'][nm] = dict(n=len(ix), m0=mad(e_m0[ix]), pa=mad(e_pa[ix]), t=mad(e_t[ix]), R1=mad(e_t[ix]) / mad(e_pa[ix]), R2=mad(e_t[ix]) / mad(e_m0[ix]))
    return out, (TRN, HO, c_err, c_pa, c_rem, e_m0, e_pa, e_t)
CR = {}
for arm in ('def', 'v1a'):
    cr, ctx = crit(arm); CR[arm] = cr
    P(); P(f'=== 4. New b2 (md5 {man["md5"][:8]}), arm {arm}: criterion on the pooled hold-out, n = {cr["n"]}, constants from the 35 training anions (new b2) ===')
    P(f'   MAD M0 {kj(cr["mad_m0"])}; MAD element constant on the PA {kj(cr["mad_pa"])}; MAD "Bond removed, Coulomb x 0.4" {kj(cr["mad_t"])}')
    P(f'   R1 = term/constant = {cr["R1"]:.3f} [95 % {cr["R1ci"][0]:.3f}, {cr["R1ci"][1]:.3f}] (threshold 0.85); R2 = term/M0 = {cr["R2"]:.3f} [95 % {cr["R2ci"][0]:.3f}, {cr["R2ci"][1]:.3f}] (threshold 0.6)')
    for nm, v in cr['per'].items(): P(f'   {nm:3s} n={v["n"]:2d}: M0 {v["m0"]:.2f}, const {v["pa"]:.2f}, term {v["t"]:.2f}; R1 {v["R1"]:.2f}, R2 {v["R2"]:.2f}')
    ok1, ok2 = cr['R1'] <= 0.85, cr['R2'] <= 0.6
    if not (ok1 and ok2): v = 'NOT PASSED'
    elif cr['R1ci'][1] > 0.85 or cr['R2ci'][1] > 0.6: v = 'NOT DECIDABLE (point estimates pass, upper 95 % limit above threshold)'
    else: v = 'PASSED'
    cr['verdict'] = v; P(f'   VERDICT (prereg section 4): {v}  [R1 {"ok" if ok1 else "fail"}, R2 {"ok" if ok2 else "fail"}]')
    CR[arm]['ctx'] = None
# training under new b2: LOO term check
for arm in ('def', 'v1a'):
    TRN = [r for r in RUN[arm] if r['set'] == 'train']
    for role in ('anion', 'cation'):
        rs = [r for r in TRN if r['role'] == role]; cnt = {e: sum(1 for r in rs if r['el'] == e) for e in {r['el'] for r in rs}}; rs2 = [r for r in rs if cnt[r['el']] >= 2]
        P(f'-- new b2 arm {arm}, training {role}, LOO (n = {len(rs2)}): M0 {kj(mad(loo(rs2, lambda r: r["err"])))}; constant on PA {kj(mad(loo(rs2, lambda r: r["pa_dlpno"])))}; Bond removed Coulomb x0.4 {kj(mad(loo(rs2, lambda r: r["err"] - r["dT"]["Bond"] - 0.6 * r["dT"]["Coulomb"])))}')
# lambda on whole PA under new b2
for arm in ('def', 'v1a'):
    TRN, HO = block(arm); mmn = consts(TRN, lambda r: r['pa']); rmn = consts(TRN, lambda r: r['pa_dlpno'])
    el2 = [e for e in mmn if sum(1 for r in TRN if r['el'] == e) > 1]
    nu = sum((r['pa'] - mmn[r['el']]) * (r['pa_dlpno'] - rmn[r['el']]) for r in TRN if r['el'] in el2); de = sum((r['pa'] - mmn[r['el']]) ** 2 for r in TRN if r['el'] in el2); lm = nu / de
    s = f'-- new b2 arm {arm}: lambda (training) = {lm:.3f}; hold-out ratio MAD(lambda)/MAD(1): '
    for k in (1, 2, 3):
        sp = [r for r in HO if r['set'] == f'h{k}']; e1 = np.array([rmn[r['el']] + (r['pa'] - mmn[r['el']]) - r['pa_dlpno'] for r in sp]); eL = np.array([rmn[r['el']] + lm * (r['pa'] - mmn[r['el']]) - r['pa_dlpno'] for r in sp])
        s += f'h{k} {mad(eL)/mad(e1):.3f} (n={len(sp)}; {mad(e1):.2f} -> {mad(eL):.2f}); '
    P(s)

# ---------------------------------------------------------------- term table (per term, per element, pooled)
P(); P('=== 5. Term table, hold-out (new b2, arm def), dT = T(HA) - T(A-), kcal/mol; sd/r/b within element ===')
def termtable(arm, rows, title):
    P(f'-- {title} (arm {arm})')
    P('   group    | pooled n | sd(dT) | sd(DLPNO) | sd ratio | r(dT,DLPNO) | b = cov/var | 1/b   | mean dT')
    TT = {}
    for g in GN:
        r_, x, y = pooled_r(rows, lambda r: r['dT'][g], lambda r: r['pa_dlpno']); sx, sy = np.sqrt(x @ x / (len(x) - len({r['el'] for r in rows}))), np.sqrt(y @ y / (len(y) - len({r['el'] for r in rows})))
        b = (x @ y / (x @ x)) if x @ x > 1e-12 else float('nan')
        TT[g] = dict(r=r_, sdx=sx, sdy=sy, b=b); P(f'   {g:8s} | {len(rows):3d}      | {sx:6.2f} | {sy:6.2f}    | {sx/sy:6.2f}   | {r_:+.2f}        | {b:+.2f}        | {1/b if abs(b)>1e-9 else float("nan"):+.2f} | {np.mean([r["dT"][g] for r in rows]):+.1f}')
    return TT
HOd = [r for r in RUN['def'] if r['set'] != 'train']
TT_all = termtable('def', HOd, 'hold-out 1-3 pooled, n = 54')
for k in (1, 2, 3): termtable('def', [r for r in HOd if r['set'] == f'h{k}'], f'hold-out {k}, n = {sum(1 for r in HOd if r["set"] == f"h{k}")}')
P('-- per element, groups Bond / Coulomb / Other (= everything else), hold-out pooled:')
P('   el | n | sd DLPNO | r(Bond) sd(Bond) | r(Coul) sd(Coul) b(Coul) | r(Other) sd(Other)')
for e in 'CNOPS':
    rs = [r for r in HOd if r['el'] == e]
    if len(rs) < 3: continue
    d_ = lambda r: r['pa'] - r['dT']['Bond'] - r['dT']['Coulomb']  # Other
    ys = np.array([r['pa_dlpno'] for r in rs]); 
    def stat(f):
        x = np.array([f(r) for r in rs]); xc, yc = x - x.mean(), ys - ys.mean(); return (xc @ yc) / np.sqrt((xc @ xc) * (yc @ yc)) if xc @ xc > 0 else float('nan'), np.sqrt(xc @ xc / (len(x) - 1)), (xc @ yc) / (xc @ xc) if xc @ xc > 0 else float('nan')
    rb, sb, _ = stat(lambda r: r['dT']['Bond']); rc, sc, bc = stat(lambda r: r['dT']['Coulomb']); ro, so, _ = stat(d_)
    P(f'   {e}  | {len(rs):2d} | {ys.std(ddof=1):6.2f} | {rb:+.2f} {sb:6.2f} | {rc:+.2f} {sc:6.2f} {bc:+.2f} | {ro:+.2f} {so:6.2f}')
P('   F, Cl, Br, I: n = 0 in the hold-outs (no halide anion among the 54); not evaluable.')
# training for comparison, new b2
TRNd = [r for r in RUN['def'] if r['set'] == 'train' and r['role'] == 'anion' and sum(1 for q in RUN['def'] if q['set'] == 'train' and q['role'] == 'anion' and q['el'] == r['el']) >= 2]
TT_tr = termtable('def', TRNd, f'training anions, new b2, n = {len(TRNd)} (elements with >= 2)')
# Other group
def other(r): return r['pa'] - r['dT']['Bond'] - r['dT']['Coulomb']
for nm, rows in (('hold-out 54', HOd), ('training 31', TRNd)):
    r_, x, y = pooled_r(rows, other, lambda r: r['pa_dlpno']); P(f'   {nm}: Other (all but Bond and Coulomb): r {r_:+.2f}, sd {np.sqrt(x@x/(len(x)-5)):.2f}, b {x@y/(x@x):+.2f}')
# stored old-b2 training for comparison to A
r_b, xb, yb = pooled_r([r for r in rows_old if r['role'] == 'anion' and r['el'] in 'CNOPS'], lambda r: dTg(r, 'Bond'), lambda r: r['pa_dlpno'])
# term claims
rb_h, rc_h, bc_h = TT_all['Bond']['r'], TT_all['Coulomb']['r'], TT_all['Coulomb']['b']
P(); P('=== 6. Term claims of review A on the hold-out (prereg section 4) ===')
P(f'   T1 Bond carries no correct signal, r(Bond) < +0.30: hold-out r = {rb_h:+.2f} (n = 54) -> {"confirmed" if rb_h < 0.30 else "not confirmed"}')
P(f'   T2 Coulomb signal but too strong, r >= +0.50 and b in [0.25, 0.60]: r = {rc_h:+.2f}, b = {bc_h:.2f} (1/b = {1/bc_h:.2f}) -> {"confirmed" if (rc_h >= 0.5 and 0.25 <= bc_h <= 0.60) else "not confirmed"}')
# extra: fitted Coulomb factor on training, applied to hold-out
for arm in ('def', 'v1a'):
    TRN, HO = block(arm); f = {}
    def fitf(rows):
        x = within(rows, lambda r: r['dT']['Coulomb']); y = within(rows, lambda r: r['pa_dlpno'] - (r['pa'] - r['dT']['Bond'] - r['dT']['Coulomb'])); return float(x @ y / (x @ x))
    TRNn = [r for r in TRN if sum(1 for q in TRN if q['el'] == r['el']) >= 2]; ff = fitf(TRNn)
    fn = lambda r: r['err'] - r['dT']['Bond'] - (1 - ff) * r['dT']['Coulomb']; c = consts(TRN, fn); c_pa = consts(TRN, lambda r: r['pa_dlpno'])
    e_ = np.array([fn(r) - c[r['el']] for r in HO]); e_pa = np.array([r['pa_dlpno'] - c_pa[r['el']] for r in HO])
    P(f'   extra (not counted), arm {arm}: Coulomb factor fitted on the training anions (Bond removed) f = {ff:.2f}; hold-out MAD {kj(mad(e_))} vs constant {kj(mad(e_pa))}, ratio {mad(e_)/mad(e_pa):.3f} (n = 54)')
    # other variants on hold-out
    c_err = consts(TRN, lambda r: r['err'])
    for nm, fn2 in (('Bond removed, Coulomb x1', lambda r: r['err'] - r['dT']['Bond']), ('Bond kept, Coulomb x0.4', lambda r: r['err'] - 0.6 * r['dT']['Coulomb']), ('Coulomb x0.4 and Bond x0.4 (not prereg)', lambda r: r['err'] - 0.6 * r['dT']['Coulomb'] - 0.6 * r['dT']['Bond'])):
        c2 = consts(TRN, fn2); e2 = np.array([fn2(r) - c2[r['el']] for r in HO]); P(f'   variant {nm:42s} arm {arm}: hold-out MAD {kj(mad(e2))} (n = 54)')
# new b2 vs stored old b2 PA shift
st_old = {}
for k in (1, 2): 
    for s in H[k]: st_old[s['label']] = s['pa_model']
for s in H[3]: st_old[s['label']] = s['pa_model']['off']
dd = [r['pa'] - st_old[r['label']] for r in RUN['def'] if r['set'] != 'train']; P(f'   PA new b2 (default arm) minus stored old b2 on the 54: median {np.median(dd):+.2f}, max |.| {np.max(np.abs(dd)):.2f} kcal/mol (n = 54)')
dd = [r['pa'] - st[r['label']]['pa_b2'] for r in RUN['def'] if r['set'] == 'train' and r['role'] == 'anion']; P(f'   same on the 35 training anions: median {np.median(dd):+.2f}, max |.| {np.max(np.abs(dd)):.2f} kcal/mol (n = 35)')
dd = [r['pa'] - st_old[r['label']] for r in RUN['v1a'] if r['set'] == 'h3']; P(f'   V1a arm hold-out 3 PA minus stored V1a PA: ' + f'{np.median([r["pa"] - s["pa_model"]["V1a"] for r, s in zip([q for q in RUN["v1a"] if q["set"]=="h3"], H[3])]):+.2f} median (n = 20)')

# ---------------------------------------------------------------- added after the first evaluation (not part of the prereg verdict; named in the report)
P(); P('=== 7. Added tables (after first look; descriptive) ===')
P('-- per element, all term groups, hold-out pooled 54, arm def: r(dT, DLPNO) / sd(dT) / sd ratio sd(dT)/sd(DLPNO) (sample sd within element)')
for e in 'CNOPS':
    rs = [r for r in HOd if r['el'] == e]; ys = np.array([r['pa_dlpno'] for r in rs]); sy = ys.std(ddof=1); line = f'   {e} n={len(rs):2d} sd(DLPNO) {sy:5.2f} | '
    for g in GN:
        x = np.array([r['dT'][g] for r in rs]); xc, yc = x - x.mean(), ys - ys.mean(); sx = np.sqrt(xc @ xc / (len(x) - 1))
        rr_ = (xc @ yc) / np.sqrt((xc @ xc) * (yc @ yc)) if xc @ xc > 1e-12 else float('nan'); line += f'{g} r{rr_:+.2f} sd{sx:5.2f} x{sx/sy:4.2f} | '
    P(line)
P('-- model PA itself per element (arm def and v1a), hold-out: r(PA_model, DLPNO), sd ratio')
for arm in ('def', 'v1a'):
    for e in 'CNOPS':
        rs = [r for r in RUN[arm] if r['set'] != 'train' and r['el'] == e]; x = np.array([r['pa'] for r in rs]); y = np.array([r['pa_dlpno'] for r in rs]); xc, yc = x - x.mean(), y - y.mean()
        P(f'   {arm} {e} n={len(rs):2d}: r {(xc@yc)/np.sqrt((xc@xc)*(yc@yc)):+.2f}, sd model {np.sqrt(xc@xc/(len(x)-1)):.2f}, sd DLPNO {np.sqrt(yc@yc/(len(x)-1)):.2f}')
# post hoc: V1a arm training LOO of the variant that is best on the hold-out
TRNv = [r for r in RUN['v1a'] if r['set'] == 'train' and r['role'] == 'anion']; cnt = {e: sum(1 for r in TRNv if r['el'] == e) for e in {r['el'] for r in TRNv}}; TRNv2 = [r for r in TRNv if cnt[r['el']] >= 2]
P(f'-- post hoc: arm v1a, training anions LOO (n = {len(TRNv2)}): Bond kept, Coulomb x0.4: {kj(mad(loo(TRNv2, lambda r: r["err"] - 0.6 * r["dT"]["Coulomb"])))}; constant on PA {kj(mad(loo(TRNv2, lambda r: r["pa_dlpno"])))}')
# per-species CSV
import csv
with open(f'{HERE}/holdout_terms.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['set', 'element', 'label', 'arm', 'pa_dlpno', 'pa_model', 'err'] + [f'dT_{g}' for g in GN])
    for arm in ('def', 'v1a'):
        for r in RUN[arm]:
            if r['set'] != 'train': w.writerow([r['set'], r['el'], r['label'], arm, f"{r['pa_dlpno']:.3f}", f"{r['pa']:.3f}", f"{r['err']:.3f}"] + [f"{r['dT'][g]:.3f}" for g in GN])
P('per-species table: holdout_terms.csv (54 species x 2 arms)')
json.dump({'criterion': CR, 'rows': {a: [{k: v for k, v in r.items() if k != 'dTraw'} for r in RUN[a]] for a in RUN}, 'h3_variants_old_b2': res, 'lambda_old': float(lam)}, open(f'{HERE}/evaluate.json', 'w'), indent=1, default=float)
