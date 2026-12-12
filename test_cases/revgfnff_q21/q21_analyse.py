#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, Q21; AI-generated, machine-run only, not reviewed).
"""Q21 analysis (PREREG.md): Cl-O formations B0 vs B0Xh over seeds 100-129, paired tests, bootstrap CI. Writes q21_results.json."""
import glob, json, os, re, statistics as st, sys
import numpy as np
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q12')); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13'))
import q12_events as QE  # noqa: E402
import q13_md as Q  # noqa: E402
K = 627.5094740631
JUMP = re.compile(r'REACT rebuild #\d+: \d+ bonds, dE_jump = (-?[\d.]+(?:e[-+]?\d+)?) Eh')


def epot(d):
    f = glob.glob(f'{d}/**/*.md.csv', recursive=True)
    if not f: return None
    rows = [x for x in (l.split(';') for l in open(f[0], encoding='utf-8-sig').read().splitlines()[1:]) if len(x) >= 3]
    return np.array([[float(x[1]), float(x[2])] for x in rows])


def load(arm):
    out = {}
    for f in sorted(glob.glob(f'{HERE}/runs_{arm}/s*/md_results_q9.json')):
        for r in json.load(open(f)):
            c = QE.analyse(r['dir'])['c']
            txt = open(f"{r['dir']}/md.log", errors='replace').read()
            j = [float(x) * K for x in JUMP.findall(txt)]
            out[r['seed']] = dict(clo=int(c[('begin', 'Cl-O')]), collapse=bool(r['collapse']), t_end=r['t_end_ps'], rc=r['rc'], nan=r['nan'],
                                  nreb=len(j), sumj=sum(j), sumabs=sum(abs(x) for x in j), e=epot(r['dir']))
    return out


def first_diff(a, b):
    if a is None or b is None: return None
    n = min(len(a), len(b)); d = np.nonzero(np.abs(a[:n, 1] - b[:n, 1]) > 1e-8)[0]
    return float(a[d[0], 0]) if len(d) else None


def sign_p(p, n):
    """exact two-sided binomial sign test, ties dropped"""
    m = p + n
    if m == 0: return float('nan')
    k = min(p, n); return min(1.0, 2 * sum(comb(m, i) for i in range(k + 1)) / 2 ** m)


def wilcoxon_p(d):
    """exact two-sided signed-rank test by sign-flip enumeration (DP over doubled mid-ranks), zeros already dropped"""
    if len(d) == 0: return float('nan')
    r2 = np.rint(2 * stats_rank(np.abs(d))).astype(int); tot = int(r2.sum())
    ways = {0: 1}
    for r in r2:
        new = dict(ways)
        for s, c in ways.items(): new[s + int(r)] = new.get(s + int(r), 0) + c
        ways = new
    obs = int(r2[d > 0].sum()); n = 2 ** len(d)
    lo = sum(c for s, c in ways.items() if s <= min(obs, tot - obs))
    return min(1.0, 2 * lo / n)


def stats_rank(x):
    o = np.argsort(x, kind='mergesort'); r = np.empty(len(x)); i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[o[j + 1]] == x[o[i]]: j += 1
        r[o[i:j + 1]] = (i + j) / 2 + 1; i = j + 1
    return r


def dist(x):
    return f'median {st.median(x):.1f} max {max(x)} share>=1 {sum(v >= 1 for v in x)}/{len(x)} sum {sum(x)} mean {np.mean(x):.2f}'


if __name__ == '__main__':
    A, B = load('B0'), load('B0Xh'); seeds = sorted(set(A) & set(B))
    print('n seeds B0', len(A), 'B0Xh', len(B), 'paired', len(seeds))
    a = [A[s]['clo'] for s in seeds]; b = [B[s]['clo'] for s in seeds]; d = np.array(b) - np.array(a)
    print('Cl-O B0  ', dist(a)); print('Cl-O B0Xh', dist(b))
    print('collapse B0', sum(A[s]['collapse'] for s in seeds), 'B0Xh', sum(B[s]['collapse'] for s in seeds), 'of', len(seeds))
    pos, neg, tie = int((d > 0).sum()), int((d < 0).sum()), int((d == 0).sum())
    sp = sign_p(pos, neg)
    wp = wilcoxon_p(d[d != 0])
    rng = np.random.default_rng(1); bs = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(20000)])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f'paired d = B0Xh - B0: +{pos} -{neg} ={tie}; sign test p {sp:.4g}; Wilcoxon p {wp:.4g}; mean d {d.mean():+.3f} 95% CI [{lo:+.3f}, {hi:+.3f}] (20000, seed 1)')
    for k, lab in (('nreb', 'rebuilds'), ('sumj', 'sum dE_jump'), ('sumabs', 'sum |dE_jump|')):
        x = np.array([A[s][k] for s in seeds]); y = np.array([B[s][k] for s in seeds])
        print(f'{lab:14s} B0 median {np.median(x):.1f} mean {x.mean():.1f}  B0Xh median {np.median(y):.1f} mean {y.mean():.1f}  paired median diff {np.median(y - x):+.1f}')
    fd = [first_diff(A[s]['e'], B[s]['e']) for s in seeds]
    nd = [v for v in fd if v is not None]
    print(f'first Epot difference B0Xh vs B0 (ps): differs in {len(nd)}/{len(seeds)} runs, median {np.median(nd) if nd else float("nan"):.3f}')
    bad = [s for s in seeds if A[s]['rc'] != 0 or B[s]['rc'] != 0 or A[s]['collapse'] or B[s]['collapse']]
    print('collapsed/aborted seeds:', [(s, A[s]['collapse'], B[s]['collapse'], A[s]['t_end'], B[s]['t_end']) for s in bad])
    verdict = hi <= 1.0 and sum(B[s]['collapse'] for s in seeds) <= sum(A[s]['collapse'] for s in seeds)
    print('rule: upper bound', f'{hi:+.3f}', '<= 1.0 and collapses B0Xh <= B0 ->', 'not worse' if verdict else 'worse')
    json.dump(dict(seeds=seeds, clo_B0=a, clo_B0Xh=b, d_mean=float(d.mean()), ci=[float(lo), float(hi)], sign_p=sp, wilcoxon_p=wp,
                   verdict='not worse' if verdict else 'worse'), open(f'{HERE}/q21_results.json', 'w'), indent=1)
