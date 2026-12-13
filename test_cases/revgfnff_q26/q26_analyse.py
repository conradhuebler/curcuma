#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q26; AI-generated, machine-run only, not reviewed).
"""Q26 analysis exactly as PREREG.md. usage: q26_analyse.py PRIMARY_LEVEL (R1|R2) -> q26_analyse.out (stdout), q26_results.json"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
KC, KJ = 627.5094740631, 2625.4996394799
KB = 0.0019872041  # kcal/mol/K
F = json.load(open(f'{HERE}/q26_frames.json')); G = np.array([1.30, 1.35] + F['grid']); NC = len(F['clusters'])  # 1.30, 1.35: late extension (kinetic reading only)
M = {(r['id'], r['arm']): r for r in json.load(open(f'{HERE}/q26_models.json'))}
LV = sys.argv[1] if len(sys.argv) > 1 else 'R1'
REF = {l: json.load(open(f'{HERE}/q26_ref_{l}.json')) for l in ('R1', 'R2') if os.path.exists(f'{HERE}/q26_ref_{l}.json')}


def curve(src, c, arm=None):
    out = []
    for r in G:
        t = f'c{c}_r{r:.2f}'
        if arm is None:
            v = REF[src].get(t, {}).get('E'); out.append(np.nan if v is None else v * KC)
        else:
            m = M[(t, arm)]; out.append(m['FINAL'] * KC if m['FINAL'] is not None and m['nfrag'] == 6 else np.nan)
    return np.array(out)


def at(E, r): return E[int(round((r - 1.30) / 0.05))]


def emin(E):
    i = int(np.nanargmin(E)); edge = i in (0, len(E) - 1)
    if edge or np.isnan(E[i - 1]) or np.isnan(E[i + 1]): return E[i], G[i], edge
    a, b, c = E[i - 1], E[i], E[i + 1]; d = a - 2 * b + c
    off = 0.5 * (a - c) / d; return b - 0.25 * (a - c) * off, G[i] + off * 0.05, False


def turning(E, kT15):
    em, rm, _ = emin(E)
    for k in range(len(E) - 1):
        if G[k] > rm and not np.isnan(E[k]) and not np.isnan(E[k + 1]) and E[k] - em < kT15 <= E[k + 1] - em:
            return G[k] + 0.05 * (kT15 - (E[k] - em)) / (E[k + 1] - E[k])
    return np.nan


def curv(E): return (at(E, 1.45) - 2 * at(E, 1.50) + at(E, 1.55)) / 0.05 ** 2


def stat(x):
    x = np.array(x, float); return f'median {np.nanmedian(x):.3f} range [{np.nanmin(x):.3f}, {np.nanmax(x):.3f}] n={int(np.sum(~np.isnan(x)))}'


res = {'primary': LV, 'clusters': []}
print(f'primary reference level {LV}; levels present: {list(REF)}; clusters n={NC}')
for l in REF:
    ok = [(c, r) for c in range(NC) for r in G if REF[l].get(f'c{c}_r{r:.2f}', {}).get('E') is not None]
    T1 = [REF[l][f'c{c}_r{r:.2f}'].get('T1') or 0 for c, r in ok]; W = [REF[l][f'c{c}_r{r:.2f}'].get('wall') or 0 for c, r in ok]
    print(f'{l}: {len(ok)} of {len(G) * NC} points with energy; not-ok {sum(not REF[l][f"c{c}_r{r:.2f}"]["ok"] for c, r in ok)}; scf-not-conv {sum(REF[l][f"c{c}_r{r:.2f}"]["scf_not_conv"] for c, r in ok)}; '
          f'T1 max {max(T1):.4f}, points T1>0.03: {sum(t > 0.03 for t in T1)}; wall total {sum(W) / 3600:.2f} core h, mean {np.mean(W) / 60:.1f} min')
rows = []
for c in range(NC):
    m = F['clusters'][c]; d = {'cluster': c, 'T': m['T'], 'seed': m['seed'], 'frame': m['frame'], 'n_HN': m['n_HN'], 'r0': m['r0']}
    cv = {'ref': curve(LV, c), 'A': curve(None, c, 'A'), 'B': curve(None, c, 'B')}
    if LV != 'R2' and 'R2' in REF: cv['R2'] = curve('R2', c)
    for k, E in cv.items():
        d[k] = {'rise170': at(E, 1.70) - at(E, 1.50), 'rise160': at(E, 1.60) - at(E, 1.50), 'rise180': at(E, 1.80) - at(E, 1.50), 'curv150': curv(E)}
        em, rm, edge = emin(E); d[k].update(emin=em, rmin=rm, edge=edge, dE170=at(E, 1.70) - em, turn800=turning(E, 1.5 * KB * 800), turn1000=turning(E, 1.5 * KB * 1000))
        d[k]['E'] = [None if np.isnan(x) else float(x - np.nanmin(E)) for x in E]
    ref = cv["ref"]; ok = ~np.isnan(ref) & (G >= 1.40)
    if ok.sum() >= 6:
        cf = np.polyfit(G[ok], ref[ok], 3); d['ref']['smooth_max'] = float(np.max(np.abs(ref[ok] - np.polyval(cf, G[ok]))))
    rows.append(d)
res['clusters'] = rows
print('\nM1 rise E(1.70)-E(1.50), kcal/mol (kJ/mol), per cluster')
print('cl  T   n_HN  ref            B0 (A)        V1a (B)       rhoA   rhoB   B/A    ' + ('R2          R2/ref' if 'R2' in REF and LV != 'R2' else ''))
rA, rB = [], []
for d in rows:
    R, A, B = d['ref']['rise170'], d['A']['rise170'], d['B']['rise170']; rA.append(A / R); rB.append(B / R)
    s = f"{d['cluster']}  {d['T']:4d} {d['n_HN']}   {R:6.2f} ({R * KJ / KC:6.2f}) {A:6.2f} ({A * KJ / KC:6.2f}) {B:6.2f} ({B * KJ / KC:6.2f}) {A / R:5.2f}  {B / R:5.2f}  {B / A:5.2f}"
    if 'R2' in d: s += f"  {d['R2']['rise170']:6.2f}  {d['R2']['rise170'] / R:5.2f}"
    print(s)
rA, rB = np.array(rA), np.array(rB); band = lambda x: int(np.sum((x < 1 / 1.5) | (x > 1.5)))
below = lambda x: int(np.sum(x < 1 / 1.5)); above = lambda x: int(np.sum(x > 1.5))
print(f'rhoA {stat(rA)}; outside band {band(rA)} of {len(rA)} (below {below(rA)}, above {above(rA)})')
print(f'rhoB {stat(rB)}; outside band {band(rB)} of {len(rB)} (below {below(rB)}, above {above(rB)})')
print(f'ref rise170 {stat([d["ref"]["rise170"] for d in rows])}; A {stat([d["A"]["rise170"] for d in rows])}; B {stat([d["B"]["rise170"] for d in rows])}; B/A {stat([d["B"]["rise170"] / d["A"]["rise170"] for d in rows])}')
for k in ('rise160', 'rise180'):
    print(f'info {k}: ref {stat([d["ref"][k] for d in rows])}; A {stat([d["A"][k] for d in rows])}; B {stat([d["B"][k] for d in rows])}')
    print(f'   ratio A/ref {stat([d["A"][k] / d["ref"][k] for d in rows])}; B/ref {stat([d["B"][k] / d["ref"][k] for d in rows])}')
print('\nM2 curvature at 1.50 (kcal/mol/A^2): ' + '; '.join(f'{k} {stat([d[k]["curv150"] for d in rows])}' for k in ('ref', 'A', 'B')))
print('   ratio A/ref ' + stat([d['A']['curv150'] / d['ref']['curv150'] for d in rows]) + '; B/ref ' + stat([d['B']['curv150'] / d['ref']['curv150'] for d in rows]))
print('\nM3/M4 kinetic reading: dE(1.70) = E(1.70) - Emin (kcal/mol), against 1.5kT = %.2f (800 K), %.2f (1000 K)' % (1.5 * KB * 800, 1.5 * KB * 1000))
for k in ('ref', 'A', 'B'):
    print(f'{k}: dE170 {stat([d[k]["dE170"] for d in rows])}; edge-min clusters {sum(d[k]["edge"] for d in rows)}; rmin {stat([d[k]["rmin"] for d in rows])}; '
          f'turning 800K {stat([d[k]["turn800"] for d in rows])}; 1000K {stat([d[k]["turn1000"] for d in rows])}')
    print('   dE170 per cluster: ' + ' '.join(f'{d[k]["dE170"]:.2f}' for d in rows) + ' | dE170/1.5kT(800): ' + ' '.join(f'{d[k]["dE170"] / (1.5 * KB * 800):.1f}' for d in rows))
print('ref smoothness max |E - cubic| per cluster (kcal/mol): ' + ' '.join(f'{d["ref"].get("smooth_max", float("nan")):.3f}' for d in rows))
verdict = 'no defect shown'
bA, bB = band(rA), band(rB)
if bB >= 4 and bA <= 2: verdict = 'V1a stretch is a defect against the reference'
elif bB >= 4 and bA >= 4: verdict = 'both outside'
elif bB >= 4 and bA == 3: verdict = 'undecided'
print(f'\nRULE: arm B outside {bB}/6, arm A outside {bA}/6 -> {verdict}')
res.update(verdict=verdict, rhoA=rA.tolist(), rhoB=rB.tolist(), outsideA=bA, outsideB=bB)
json.dump(res, open(f'{HERE}/q26_results.json', 'w'), indent=1, default=float)
