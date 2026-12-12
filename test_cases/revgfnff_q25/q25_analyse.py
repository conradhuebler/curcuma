#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q25; AI-generated, machine-run only, not reviewed).
"""Q25 analysis with the pre-registered quantities (PREREG.md): scan term split D_T(r), H1/H2 rules, H3/H4 numbers, MD of B' vs Q24 A/B.
usage: python3 q25_analyse.py > q25_analyse.out (writes q25_results.json)"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q19'))
import q19_analyse as QA  # noqa: E402
K = 627.5094740631; KJ = 4.184
TERMS = ['Bond', 'Angle', 'Dihedral', 'Inversion', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)', 'Coulomb', 'H-bonds',
         'HB cooperativity', 'BATM', 'OverCoord', 'Total', 'FINAL']
GRID = [round(1.50 + 0.05 * k, 2) for k in range(9)]
Q24 = os.path.join(HERE, '..', 'revgfnff_q24', 'runs_a')


def scan():
    d = json.load(open(f'{HERE}/q25_scan.json')); frames = d['frames']
    E = {(r['id'], r['r'], r['arm']): r for r in d['rows']}
    out = {'frames': frames}
    bad = [(k[0], k[1], k[2], v['nfrag']) for k, v in E.items() if v['nfrag'] != 26]
    mism = [(k, (v.get('Total', 0) - v['FINAL'])) for k, v in E.items() if abs(v.get('Total', 0) - v['FINAL']) > 1e-6]
    print(f'(a) {len(frames)} frames, {len(E)} points; points with fragment count != 26: {len(bad)} {bad[:6]}')
    print(f'    points with |table Total - Final| > 1e-6 Eh: {len(mism)}', [(k, round(x * K, 3)) for k, x in mism[:6]])
    nvar = {(f['id'], arm): E[(f['id'], 1.6, arm)]['nvar'] for f in frames for arm in ('A', 'B', 'Bk')}
    print('    variants at 1.60 A (A/B/Bk) per frame:', {f['id']: (nvar[(f['id'], 'A')], nvar[(f['id'], 'B')], nvar[(f['id'], 'Bk')]) for f in frames})
    nvar_all = {arm: sorted({E[(f['id'], r, arm)]['nvar'] for f in frames for r in GRID}) for arm in ('A', 'B', 'Bk')}
    print('    variant counts seen over all points:', nvar_all)

    def dE(fid, r, arm, t):
        a, b = E[(fid, r, arm)], E[(fid, 1.5, arm)]
        if a['nfrag'] != 26 or b['nfrag'] != 26: return np.nan
        return (a.get(t, 0.0) - b.get(t, 0.0)) * K
    D = {}
    for other in ('B', 'Bk'):
        for t in TERMS:
            for r in GRID:
                D[(other, t, r)] = np.array([dE(f['id'], r, 'A', t) - dE(f['id'], r, other, t) for f in frames])
    rise = {(arm, r): np.array([dE(f['id'], r, arm, 'FINAL') for f in frames]) for arm in ('A', 'B', 'Bk') for r in GRID}
    print('    frame-mean rise dE_Total(r) - dE(1.50) per arm, kcal/mol (n = 10):')
    for r in GRID: print(f'      r {r:.2f}  A {np.nanmean(rise[("A", r)]):7.2f}  B {np.nanmean(rise[("B", r)]):7.2f}  Bk {np.nanmean(rise[("Bk", r)]):7.2f}')
    for other in ('B', 'Bk'):
        print(f'    D_T(1.70) = dE_T,A - dE_T,{other}, kcal/mol (kJ/mol), over n = 10 frames: mean, median, min, max; share of mean D_Total')
        tot = np.nanmean(D[(other, 'FINAL', 1.7)])
        for t in TERMS:
            x = D[(other, t, 1.7)]
            if np.nanmax(np.abs(x)) < 5e-4: continue
            print(f'      {t:20s} {np.nanmean(x):+7.3f} ({np.nanmean(x) * KJ:+7.2f})  med {np.nanmedian(x):+7.3f}  [{np.nanmin(x):+7.3f}, {np.nanmax(x):+7.3f}]  '
                  f'share {np.nanmean(x) / tot:+6.2f}')
        print(f'      D_Total over r: ' + ' '.join(f'{r:.2f}:{np.nanmean(D[(other, "FINAL", r)]):+.2f}' for r in GRID))
        print(f'      D_Bond  over r: ' + ' '.join(f'{r:.2f}:{np.nanmean(D[(other, "Bond", r)]):+.2f}' for r in GRID))
    s_bond = float(np.nanmean(D[('B', 'Bond', 1.7)]) / np.nanmean(D[('B', 'FINAL', 1.7)]))
    s_coul = float(np.nanmean(D[('B', 'Coulomb', 1.7)]) / np.nanmean(D[('B', 'FINAL', 1.7)]))
    s_bond_tab = float(np.nanmean(D[('B', 'Bond', 1.7)]) / np.nanmean(D[('B', 'Total', 1.7)]))
    # (b) H topology
    dt = D[('B', 'FINAL', 1.7)]
    lab = np.array([nvar[(f['id'], 'B')] >= 2 for f in frames]); how = 'variants of B at 1.60 A (1 vs >= 2)'
    if lab.all() or (~lab).all():
        nh = np.array([f['n_HN'] for f in frames]); med = np.median(nh); lab = nh >= med; how = f'fallback n_HN >= median ({med})'
    if lab.all() or (~lab).all():
        h2 = None; gm = (None, None)
    else:
        gm = (float(np.nanmean(dt[~lab])), float(np.nanmean(dt[lab])))
        h2 = abs(gm[1] - gm[0]) > 0.5 * abs(np.nanmean(dt))
    print(f'(b) grouping: {how}; group sizes {int((~lab).sum())} / {int(lab.sum())}; group means D_Total(1.70) {gm}; overall {np.nanmean(dt):+.3f}; '
          f'CV {np.nanstd(dt) / abs(np.nanmean(dt)):.2f}; per frame ' + ' '.join(f'{x:+.2f}' for x in dt))
    print('    n_HN per frame', [f['n_HN'] for f in frames])
    # H4 curvature fit of frame-mean total rise over 1.50-1.70
    rr = np.array([r for r in GRID if r <= 1.70001])
    kfit = {arm: 2 * np.polyfit(rr, [np.nanmean(rise[(arm, r)]) for r in rr], 2)[0] for arm in ('A', 'B', 'Bk')}
    print(f'    curvature 2c of the frame-mean total rise over 1.50-1.70 A (kcal/mol/A^2): ' + ', '.join(f'{a} {v:.1f}' for a, v in kfit.items()))
    out.update(s_bond=s_bond, s_bond_table=s_bond_tab, s_coul=s_coul, h2=None if h2 is None else bool(h2), h2_groups=gm, grouping=how, kfit=kfit,
               D17={o: {t: D[(o, t, 1.7)].tolist() for t in TERMS} for o in ('B', 'Bk')})
    return out


def md():
    res = {}
    for arm, base in (('B0', Q24), ('V1a', Q24), ('V1aK', f'{HERE}/runs_md')):
        for T in (800, 1000):
            for s in range(100, 110):
                wd = f'{base}/mamide_w25_{arm}_s{s}_nvt{T}'
                g = QA.geo(wd); tr = f'{wd}/input.snapshots/input.trj.xyz'
                R = [float(np.linalg.norm(X[0] - X[1])) for _, X in QA.frames(tr)]
                c, _ = QA.classify(open(f'{wd}/nvt.log', errors='replace').read(), [a[0] for a in QA.Q.read_xyz(f'{wd}/input.xyz')])
                rc = json.load(open(f'{wd}/done.json'))['rc']
                res[(arm, T, s)] = dict(rmax=g['rnc_max'], std=float(np.std(R[50:])), mean=float(np.mean(R[50:])), plan=c['total'], nho=c['NHO'], rc=rc, nfr=len(R))
    rng = np.random.default_rng(1)
    print('(c) MD CH3NH- + 25 H2O, seeds 100-109 (n = 10 per arm and T); A/B from Q24 runs, Bk = B\' new')
    summ = {}
    for T in (800, 1000):
        for arm in ('B0', 'V1a', 'V1aK'):
            x = [res[(arm, T, s)] for s in range(100, 110)]
            n17 = sum(1 for v in x if not (v['rmax'] <= 1.7)); bad = sum(1 for v in x if v['rc'] != 0 or v['nfr'] < 201)
            summ[(arm, T)] = n17
            print(f'  {T} K {arm:5s} >1.7 A: {n17}/10  r max median {np.median([v["rmax"] for v in x]):.3f} max {max(v["rmax"] for v in x):.3f}  '
                  f'r mean(t>=0.5ps) median {np.median([v["mean"] for v in x]):.3f}  std median {np.median([v["std"] for v in x]):.4f}  '
                  f'plan changes median {np.median([v["plan"] for v in x]):.0f} (N...H-O {np.median([v["nho"] for v in x]):.0f})  rc!=0/short {bad}')
        for arm in ('V1a', 'V1aK'):
            d = np.array([res[(arm, T, s)]['rmax'] - res[('B0', T, s)]['rmax'] for s in range(100, 110)])
            bs = [rng.choice(d, 10).mean() for _ in range(20000)]
            print(f'    paired r max {arm} - A: {d.mean():+.3f} A [{np.percentile(bs, 2.5):+.3f}, {np.percentile(bs, 97.5):+.3f}]')
    h1c = all(summ[('V1aK', T)] <= summ[('B0', T)] + 1 for T in (800, 1000))
    sA = np.median([res[('B0', T, s)]['std'] for T in (800, 1000) for s in range(100, 110)])
    sB = np.median([res[('V1a', T, s)]['std'] for T in (800, 1000) for s in range(100, 110)])
    return res, summ, h1c, float(sB / sA)


def main():
    o = scan(); res, summ, h1c, sratio = md()
    pred = float(np.sqrt(o['kfit']['A'] / o['kfit']['B']))
    print(f'RULES: H1 (i) s_bond(1.70) = {o["s_bond"]:.3f} (table Total basis {o["s_bond_table"]:.3f}) > 0.70: {o["s_bond"] > 0.70}; '
          f'(ii) B\' > 1.7 A count <= A + 1 at both T: {h1c} -> H1 supported: {o["s_bond"] > 0.70 and h1c}')
    print(f'       H2 supported: {o["h2"]} (None = not testable)')
    print(f'       H3 Coulomb share {o["s_coul"]:.3f}; H4 std ratio B/A (median over 20 runs each) {sratio:.3f} vs sqrt(kA/kB) {pred:.3f} '
          f'-> ratio {sratio / pred:.2f} (consistent if 0.8-1.2)')
    o['md'] = {f'{a}_{T}_{s}': v for (a, T, s), v in res.items()}; o['md_count'] = {f'{a}_{T}': v for (a, T), v in summ.items()}
    json.dump(o, open(f'{HERE}/q25_results.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
