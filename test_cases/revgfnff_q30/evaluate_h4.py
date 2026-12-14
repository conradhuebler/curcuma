#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q31 hold-out 4). Evaluation exactly after docs/REV_GFNFF_Q30_HOLDOUT4_PREREG_2026-12-13.md sections 1, 4.
# Inputs: _q0_orca job results (H14_*, X_dlpno_H14_*), runs_def/ runs_v1a/ from run_model.py, power.json (frozen constants of the 89 anions).
# usage: python3 evaluate_h4.py > evaluate_h4.out   (writes evaluate_h4.json, holdout4_terms.csv)
import os, re, json, hashlib, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); Q = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca'
EH = 627.509474; KJ = 4.184; SEED = 20261213; BOOT = 5000
TERMS = ['Bond', 'Angle', 'Dihedral', 'Inversion', 'sTors', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)', 'Coulomb', 'H-bonds', 'X-bonds', 'ATM (3-body)', 'BATM', 'OverCoord']
GROUPS = {'Bond': ['Bond'], 'AngTors': ['Angle', 'Dihedral', 'Inversion', 'sTors'], 'Coulomb': ['Coulomb'], 'Disp': ['Dispersion', 'ATM (3-body)', 'BATM'],
          'Rep': ['Repulsion (bonded)', 'Repulsion (nonbond)'], 'HBXB': ['H-bonds', 'X-bonds'], 'Rest': ['OverCoord']}
COV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'P': 1.07, 'S': 1.05}   # Cordero 2008, Angstrom
out = []
def P(s=''): print(s); out.append(s)
def mad(x): return float(np.mean(np.abs(x)))
def kj(x): return f'{x:.2f} ({x * KJ:.1f})'
def strip(s): return re.sub(r'\x1b\[[0-9;]*m', '', s)

species = json.load(open(f'{HERE}/species.json')); SP = {s['id']: s for s in species}
pairs = json.load(open(f'{Q}/p14_species.json'))['pairs']
man = json.load(open(f'{HERE}/model_manifest.json'))
md5 = hashlib.md5(open(man['binary'], 'rb').read()).hexdigest()
P(f'Binary {man["binary"]} md5 {md5} (registered af2ddea1: {"match" if md5.startswith("af2ddea1") else "MISMATCH"}); model runs {man["n_runs"]}, nonzero rc {sum(1 for v in man["rc"].values() if v)}')

# ---------------------------------------------------------------- reference side
def res(jid):
    p = f'{Q}/jobs/{jid}/result.json'
    return json.load(open(p)) if os.path.exists(p) else None
def bonds(el, X):
    n = len(el); return {(i, j) for i in range(n) for j in range(i + 1, n) if np.linalg.norm(X[i] - X[j]) < 1.25 * (COV[el[i]] + COV[el[j]])}
def read_xyz(path):
    L = open(path).read().splitlines(); n = int(L[0]); el = [l.split()[0] for l in L[2:2 + n]]; X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]); return el, X
def dihedral(a, b, c, d):
    b0, b1, b2 = b - a, c - b, d - c; n1, n2 = np.cross(b0, b1), np.cross(b1, b2)
    return math.degrees(math.atan2(np.dot(np.cross(n1, n2), b1 / np.linalg.norm(b1)), np.dot(n1, n2)))
def syn_angle(el, X, site):
    s = [i for i, e in enumerate(el) if e == site and any(el[j] == 'H' and np.linalg.norm(X[i] - X[j]) < 1.5 for j in range(len(el)))][0]
    h = [j for j, e in enumerate(el) if e == 'H' and np.linalg.norm(X[s] - X[j]) < 1.5][0]
    c = [j for j, e in enumerate(el) if e == 'C' and np.linalg.norm(X[s] - X[j]) < 1.9 and any(el[k] == 'O' and k != s and np.linalg.norm(X[j] - X[k]) < 1.3 for k in range(len(el)))][0]
    o = [k for k, e in enumerate(el) if e == 'O' and k != s and np.linalg.norm(X[c] - X[k]) < 1.3][0]
    return dihedral(X[h], X[s], X[c], X[o])
def t1(jid):
    p = f'{Q}/jobs/{jid}/out.log'
    if not os.path.exists(p): return None
    m = re.search(r'T1 diagnostic\s+\.\.\.\s+([0-9.]+)', open(p, errors='replace').read()); return float(m.group(1)) if m else None
def trip_share(jid):
    s = open(f'{Q}/jobs/{jid}/out.log', errors='replace').read()
    t = re.search(r'Triples Correction \(T\)\s+\.\.\.\s+(-?[0-9.]+)', s); c = re.search(r'Final correlation energy\s+\.\.\.\s+(-?[0-9.]+)', s)
    return float(t.group(1)) if t else None
def conv(jid):
    s = open(f'{Q}/jobs/{jid}/out.log', errors='replace').read()
    return ('The Coupled-Cluster iterations have converged' in s, s.count('SCF NOT CONVERGED') + s.count('WARNING: the SCF'), 'ORCA TERMINATED NORMALLY' in s)

excl = []; REF = {}
for p in pairs:
    s = SP[p['id']]; why = []; row = {'id': p['id']}
    for role, suf in (('A', 'anion_job'), ('HA', 'acid_job')):
        jid = p[suf]; r = res(jid); x = res('X_dlpno_' + jid)
        if r is None or not r.get('ok'): why.append(f'{role}: Opt+Freq not ok'); continue
        if r.get('n_imag') not in (0,): why.append(f'{role}: {r.get("n_imag")} imaginary modes after final optimisation')
        if x is None or not x.get('ok'): why.append(f'{role}: DLPNO not ok'); continue
        g = r['geometry']; el = [a[0] for a in g]; X = np.array([a[1:] for a in g], float)
        e0, X0 = read_xyz(f'{HERE}/structures/{s["id"]}_{role}/xtbopt.xyz')
        if el != e0: why.append(f'{role}: atom order/elements differ from start')
        elif bonds(el, X) != bonds(e0, X0): why.append(f'{role}: connectivity differs from xtb start')
        if role == 'HA' and p['id'] in ('O6', 'O7', 'S6'):
            ang = syn_angle(el, X, s['site']); row['syn_angle'] = ang
            if abs(ang) >= 90: why.append(f'HA: acid not syn (|H-X-C=O| = {abs(ang):.0f} deg)')
        row[role] = dict(job=jid, e_dlpno=x['energy_eh'], e_r2=r['energy_eh'], t1=t1('X_dlpno_' + jid), conv=conv('X_dlpno_' + jid), reopt=jid.startswith('H14b'), wall=x.get('wall_s'))
        row[role]['geom_nheavy'] = sum(1 for e in el if e != 'H')
    row['why'] = why
    if not why: row['pa_dlpno'] = (row['HA']['e_dlpno'] - row['A']['e_dlpno']) * EH
    REF[p['id']] = row
    if why: excl.append((p['id'], why))

# ---------------------------------------------------------------- model side
def parse(arm, jid):
    s = strip(open(f'{HERE}/runs_{arm}/{jid}/out.log', errors='replace').read())
    E = float(re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s).group(1)); dec = s.split('Energy Decomposition')[-1]; r = {}
    for t in TERMS:
        m = re.search(r'\[RESULT\]\s+' + re.escape(t) + r'\s+([+-]\d+\.\d+)', dec); r[t] = float(m.group(1)) if m else 0.0
    r['E'] = E; r['gate'] = abs(sum(r[t] for t in TERMS) - E); return r
rows = {'def': [], 'v1a': []}; gmax = 0
for p in pairs:
    r = REF[p['id']]
    if r['why']: continue
    for arm in ('def', 'v1a'):
        try:
            a, b = parse(arm, p['anion_job']), parse(arm, p['acid_job'])
        except Exception as e:
            r['why'].append(f'model {arm}: {e!r}'); excl.append((p['id'], r['why'])); break
        gmax = max(gmax, a['gate'], b['gate'])
        d = dict(id=p['id'], el=SP[p['id']]['site'], tag=SP[p['id']]['tag'], pa_dlpno=r['pa_dlpno'], pa=(b['E'] - a['E']) * EH,
                 dT={g: sum(b[t] - a[t] for t in GROUPS[g]) * EH for g in GROUPS})
        d['err'] = d['pa'] - d['pa_dlpno']; d['chk'] = d['pa'] - sum(d['dT'].values()); rows[arm].append(d)
ev = sorted({d['id'] for d in rows['def']} & {d['id'] for d in rows['v1a']}); rows = {a: [d for d in rows[a] if d['id'] in ev] for a in rows}
P(f'species registered 38; evaluable {len(ev)}; excluded {len(excl)}: ' + '; '.join(f'{i}: {", ".join(w)}' for i, w in excl))
P(f'gates: max |sum of term rows - E| = {gmax:.1e} Eh; max |PA - sum dT| = {max(abs(d["chk"]) for a in rows for d in rows[a]):.1e} kcal/mol')
cnt = {e: sum(1 for d in rows['def'] if d['el'] == e) for e in 'NOPS'}
P(f'evaluable per element: {cnt}')

# ---------------------------------------------------------------- arms and constants
FR = json.load(open(f'{HERE}/power.json'))['frozen_constants_89']
ARMS = {  # name: (run, q, frozen-key)
    'H-a':      ('v1a', lambda r: r['err'] - 0.6 * r['dT']['Coulomb'], 'H-a  V1a, Bond kept, Coulomb x 0.4'),
    'H-b 0.3':  ('v1a', lambda r: r['err'] - 0.7 * r['dT']['Coulomb'], 'H-b  V1a, Bond kept, Coulomb x 0.3'),
    'H-b 0.5':  ('v1a', lambda r: r['err'] - 0.5 * r['dT']['Coulomb'], 'H-b  V1a, Bond kept, Coulomb x 0.5'),
    'M0':       ('def', lambda r: r['err'], 'M0   default b2, element constant'),
    'V1a':      ('v1a', lambda r: r['err'], 'V1a  alone, element constant'),
    'K':        ('def', lambda r: -r['pa_dlpno'], 'K    element constant on the PA'),
    'A':        ('def', lambda r: r['err'] - r['dT']['Bond'] - 0.6 * r['dT']['Coulomb'], 'A    default, Bond removed, Coul x0.4'),
    'D':        ('def', lambda r: r['err'] - 0.6 * r['dT']['Coulomb'], 'D    default, Bond kept, Coul x0.4'),
}
# constants from the 35 training anions only (Q29 setting): from the stored Q29 rows
Q29 = json.load(open(f'{HERE}/../revgfnff_q29/evaluate.json'))['rows']
def c35(name):
    run, q, _ = ARMS[name]; v = {}
    for r in Q29[run]:
        if r['role'] == 'anion' and r['set'] == 'train': v.setdefault(r['el'], []).append(q(r))
    return {e: float(np.mean(x)) for e, x in v.items()}
RES = {}; RES35 = {}
byid = {a: {d['id']: d for d in rows[a]} for a in rows}
order = ev
for name, (run, q, key) in ARMS.items():
    c = FR[key]; RES[name] = np.array([q(byid[run][i]) - c[byid[run][i]['el']] for i in order])
    c3 = c35(name); RES35[name] = np.array([q(byid[run][i]) - c3[byid[run][i]['el']] for i in order])
EL = np.array([byid['def'][i]['el'] for i in order]); n = len(order)
TAG = np.array([byid['def'][i]['tag'] for i in order])

def boot(E, num, den, B=BOOT):
    rg = np.random.default_rng(SEED); idx = rg.integers(0, n, (B, n))
    r = np.array([np.mean(np.abs(E[num][i])) / np.mean(np.abs(E[den][i])) for i in idx]); return [float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))]
R1 = mad(RES['H-a']) / mad(RES['K']); R2 = mad(RES['H-a']) / mad(RES['M0'])
R1ci = boot(RES, 'H-a', 'K'); R2ci = boot(RES, 'H-a', 'M0')
guard = {}
for e in 'NOPS':
    m = EL == e
    if m.sum() >= 6: guard[e] = (mad(RES['H-a'][m]), mad(RES['K'][m]), mad(RES['H-a'][m]) > 1.10 * mad(RES['K'][m]))
C1 = R1 <= 0.85; C2 = R1ci[1] < 1.00; C3 = R2 <= 0.60; C4 = not any(v[2] for v in guard.values())
refuted = (R1 >= 0.95) or (R1ci[0] > 0.85)
report_only = n < 30 or any(cnt[e] < 6 for e in 'NOPS')
verdict = 'REPORT ONLY (fewer than 30 evaluable or fewer than 6 in a site element)' if report_only else ('PASSED' if (C1 and C2 and C3 and C4) else ('REFUTED' if refuted else 'NOT DECIDABLE'))
P(); P(f'=== Counted criteria (H-a, constants frozen from 89 anions, n = {n}) ===')
P(f'MAD kcal/mol (kJ/mol): ' + '; '.join(f'{k} {kj(mad(v))}' for k, v in RES.items()))
P(f'R1 = MAD(H-a)/MAD(K) = {R1:.3f}  95 % paired bootstrap [{R1ci[0]:.3f}, {R1ci[1]:.3f}] ({BOOT} draws, seed {SEED})  C1 (<= 0.85): {"met" if C1 else "not met"}; C2 (upper < 1.00): {"met" if C2 else "not met"}')
P(f'R2 = MAD(H-a)/MAD(M0) = {R2:.3f}  95 % [{R2ci[0]:.3f}, {R2ci[1]:.3f}]  C3 (<= 0.60): {"met" if C3 else "not met"}')
P('C4 element guard (elements with >= 6 evaluable): ' + '; '.join(f'{e} n={cnt[e]} MAD H-a {v[0]:.2f}, K {v[1]:.2f}, ratio {v[0]/v[1]:.2f} -> {"TRIPPED" if v[2] else "ok"}' for e, v in guard.items()) + f'  => C4 {"met" if C4 else "not met"}')
P(f'Refuted rule (R1 >= 0.95 or lower limit > 0.85): {"yes" if refuted else "no"}')
P(f'VERDICT: {verdict}')

P(); P('=== Reported, not counted ===')
P('R1/R2 with constants from the 35 training anions only (Q29 setting): R1 = %.3f [%s], R2 = %.3f' % (mad(RES35['H-a']) / mad(RES35['K']), ', '.join(f'{x:.3f}' for x in boot(RES35, 'H-a', 'K')), mad(RES35['H-a']) / mad(RES35['M0'])))
P('MAD with 35-training constants: ' + '; '.join(f'{k} {mad(v):.2f}' for k, v in RES35.items()))
P('Ratios to K (frozen constants): ' + '; '.join(f'{k} {mad(v)/mad(RES["K"]):.3f}' for k, v in RES.items()))
P('-- per element: n, MAD H-a / K / M0 / V1a, R1, R2, bias H-a (mean signed residual)')
for e in 'NOPS':
    m = EL == e
    if m.sum(): P(f'   {e} n={m.sum():2d}: H-a {mad(RES["H-a"][m]):7.2f}  K {mad(RES["K"][m]):7.2f}  M0 {mad(RES["M0"][m]):7.2f}  V1a {mad(RES["V1a"][m]):7.2f}  R1 {mad(RES["H-a"][m])/mad(RES["K"][m]):.2f}  R2 {mad(RES["H-a"][m])/mad(RES["M0"][m]):.2f}  bias {RES["H-a"][m].mean():+.2f}')
P('-- per class (n < 3: listed only): n, MAD H-a / K / M0, R1, bias')
for t in sorted(set(TAG)):
    m = TAG == t; P(f'   {t:14s} n={m.sum():2d}: H-a {mad(RES["H-a"][m]):7.2f}  K {mad(RES["K"][m]):7.2f}  M0 {mad(RES["M0"][m]):7.2f}  R1 {mad(RES["H-a"][m])/mad(RES["K"][m]):.2f}  bias {RES["H-a"][m].mean():+.2f}' + ('  (n < 3, descriptive)' if m.sum() < 3 else ''))
def ranks(x):
    o = np.argsort(x); r = np.empty(len(x)); i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[o[j + 1]] == x[o[i]]: j += 1
        r[o[i:j + 1]] = (i + j) / 2 + 1; i = j + 1
    return r
def spearman(a, b):
    ra, rb = ranks(np.array(a)), ranks(np.array(b)); ra -= ra.mean(); rb -= rb.mean(); return float(ra @ rb / np.sqrt((ra @ ra) * (rb @ rb)))
PRED = np.array([byid['v1a'][i]['pa'] for i in order]); DL = np.array([byid['v1a'][i]['pa_dlpno'] for i in order])
# prediction of H-a: PA_model - (q-based correction) = DLPNO + residual -> PA_pred = PA_DLPNO + res(H-a)
PRED_Ha = DL - (-0) + RES['H-a']   # residual = q - c = error of the corrected prediction
P(f'Spearman rho(H-a prediction, PA_DLPNO): pooled {spearman(PRED_Ha, DL):+.2f}; within element ' + '; '.join(f'{e} {spearman(PRED_Ha[EL == e], DL[EL == e]):+.2f} (n={int((EL == e).sum())})' for e in 'NOPS' if (EL == e).sum() >= 4))
P(f'Spearman rho(raw V1a PA, PA_DLPNO): pooled {spearman(PRED, DL):+.2f}; within element ' + '; '.join(f'{e} {spearman(PRED[EL == e], DL[EL == e]):+.2f}' for e in 'NOPS' if (EL == e).sum() >= 4))
d = np.abs(RES['H-a']) - np.abs(RES['K']); o = np.argsort(-d)
P('-- ranking by |err(H-a)| - |err(K)| (positive = H-a worse than the constant), worst 8 and best 5:')
for k in list(o[:8]) + list(o[-5:]): P(f'   {order[k]:4s} {EL[k]} {TAG[k]:12s} H-a {RES["H-a"][k]:+8.2f}  K {RES["K"][k]:+8.2f}  M0 {RES["M0"][k]:+8.2f}  diff {d[k]:+8.2f}')
P('-- five largest |err(H-a)|: ' + '; '.join(f'{order[k]} {RES["H-a"][k]:+.1f}' for k in np.argsort(-np.abs(RES['H-a']))[:5]))
P(f'-- H-a wins over K in {int((d < 0).sum())} of {n} species')
# T1 / convergence
P(); P('=== DLPNO reference safety ===')
t1s = {i: (REF[i]['A']['t1'], REF[i]['HA']['t1']) for i in order}; mx = max(max(v) for v in t1s.values() if None not in v)
flag = [i for i, v in t1s.items() if v[0] is None or v[1] is None or max(v) > 0.03]
P(f'T1 diagnostic: max {mx:.4f}; median {np.median([x for v in t1s.values() for x in v]):.4f}; pairs with T1 > 0.03 (flag, kept): {len(flag)} {flag}')
nc = [(i, r) for i in order for r in ('A', 'HA') if not (REF[i][r]['conv'][0] and REF[i][r]['conv'][2]) or REF[i][r]['conv'][1]]
P(f'DLPNO jobs with CC not converged / abnormal termination / SCF warning: {len(nc)} {nc}')
reopt = [(i, r) for i in order for r in ('A', 'HA') if REF[i][r]['reopt']]
P(f'structures from a re-optimisation (one re-optimisation along an imaginary mode): {len(reopt)} {reopt}')
if flag:
    m = np.array([i not in flag for i in order])
    if m.sum() >= 3: P(f'sensitivity (not counted): without flagged pairs n = {int(m.sum())}: R1 {mad(RES["H-a"][m])/mad(RES["K"][m]):.3f}, R2 {mad(RES["H-a"][m])/mad(RES["M0"][m]):.3f}')
r2s = np.array([(REF[i]['HA']['e_r2'] - REF[i]['A']['e_r2']) * EH for i in order])
P(f'r2SCAN-3c vs DLPNO PA difference (a cross-check of the reference, not used): median {np.median(r2s - DL):+.2f}, max |.| {np.max(np.abs(r2s - DL)):.2f} kcal/mol, sd {np.std(r2s - DL, ddof=1):.2f}')
P(f'DLPNO PA per element (mean, sd, n): ' + '; '.join(f'{e} {DL[EL == e].mean():.2f}, {DL[EL == e].std(ddof=1) if (EL == e).sum() > 1 else float("nan"):.2f}, {int((EL == e).sum())}' for e in 'NOPS' if (EL == e).sum()))
P('mean DLPNO PA of the 89-anion constant: ' + '; '.join(f'{e} {-FR[ARMS["K"][2]][e]:.2f}' for e in 'NOPS'))
# term table csv
with open(f'{HERE}/holdout4_terms.csv', 'w') as f:
    f.write('id,el,class,pa_dlpno,pa_def,pa_v1a,err_def,err_v1a,res_Ha,res_K,res_M0,' + ','.join('dT_def_' + g for g in GROUPS) + ',' + ','.join('dT_v1a_' + g for g in GROUPS) + '\n')
    for k, i in enumerate(order):
        a, b = byid['def'][i], byid['v1a'][i]
        f.write(f'{i},{a["el"]},{a["tag"]},{a["pa_dlpno"]:.3f},{a["pa"]:.3f},{b["pa"]:.3f},{a["err"]:.3f},{b["err"]:.3f},{RES["H-a"][k]:.3f},{RES["K"][k]:.3f},{RES["M0"][k]:.3f},' + ','.join(f'{a["dT"][g]:.3f}' for g in GROUPS) + ',' + ','.join(f'{b["dT"][g]:.3f}' for g in GROUPS) + '\n')
json.dump(dict(n=n, order=order, R1=R1, R1ci=R1ci, R2=R2, R2ci=R2ci, C=dict(C1=bool(C1), C2=bool(C2), C3=bool(C3), C4=bool(C4)), verdict=verdict, mad={k: mad(v) for k, v in RES.items()},
               guard={e: list(map(float, v[:2])) + [bool(v[2])] for e, v in guard.items()}, excluded=excl, t1=t1s, md5=md5), open(f'{HERE}/evaluate_h4.json', 'w'), indent=1, default=str)
