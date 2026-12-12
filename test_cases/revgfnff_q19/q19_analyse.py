#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q19; AI-generated, machine-run only, not reviewed).
"""Q19 analysis of runs_a, runs_b, runs_bgas, runs_c, runs_d with the pre-registered metrics (docs/REV_GFNFF_Q19_SKIP_H_MD_2026-12-25.md).
Writes q19_results.json and prints the tables.  usage: python3 q19_analyse.py [a b c d]"""
import glob, json, os, re, statistics as st, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13')); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q12'))
import q13_md as Q  # noqa: E402
import q12_events as QE  # noqa: E402
K = 627.5094740631
STRIP = re.compile(r'\x1b\[[0-9;]*m')
RCOV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.64, 'Cl': 1.00}
ARMS = ['B0', 'B0Xh', 'V1a', 'V1aXh', 'V1aXhS']
PARTNER = {'B0Xh': 'B0', 'V1aXh': 'V1a', 'V1aXhS': 'V1aXh'}
PC = re.compile(r'FRAGENS plan change #\d+: (\d+) -> (\d+) variant\(s\), dE_jump = (\S+) Eh[^;]*;(.*)$')
VAR = re.compile(r'\[a,([0-9,]+)\|q,([-0-9,]+) w ([0-9.]+)\]')


def frames(fn):
    L = open(fn).read().splitlines(); k = 0
    while k < len(L) and L[k].strip():
        n = int(L[k]); rows = [l.split() for l in L[k + 2:k + 2 + n]]
        if len(rows) < n: return
        yield [r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows]); k += n + 2


def heavy_bonds(sym, X):
    out = []
    for i in range(len(sym)):
        for j in range(i + 1, len(sym)):
            if sym[i] != 'H' and sym[j] != 'H':
                rc = RCOV[sym[i]] + RCOV[sym[j]]; r = float(np.linalg.norm(X[i] - X[j]))
                if r < 1.25 * rc: out.append((i, j, r, rc))
    return out


def geo(wd):
    """u_geo statistics, break events, r(N1-C2) max over the trajectory frames."""
    tr = glob.glob(f'{wd}/**/*.trj.xyz', recursive=True)
    sym, X0 = Q.read_xyz(f'{wd}/input.xyz'), None
    s0 = [a[0] for a in sym]; X0 = np.array([a[1:] for a in sym])
    hb = heavy_bonds(s0, X0)
    res = dict(nframes=0, frac_u20=0.0, u_max=0.0, events=0, broken_end=0, rnc_max=float('nan'), bonds=len(hb))
    if not tr or not hb: return res
    U = []; rnc = []
    for s, X in frames(tr[0]):
        U.append([(np.linalg.norm(X[i] - X[j]) - r0) / rc for i, j, r0, rc in hb])
        rnc.append(float(np.linalg.norm(X[0] - X[1])))
    U = np.array(U)
    if not len(U): return res
    br = U > 0.60; ev = 0
    for b in range(br.shape[1]):
        run = 0; inev = False
        for f in br[:, b]:
            run = run + 1 if f else 0
            if run >= 5 and not inev: ev += 1; inev = True
            if not f: inev = False
    res.update(nframes=len(U), frac_u20=float(np.mean(U.max(axis=1) > 0.20)), u_max=float(U.max()), events=ev,
               broken_end=int(br[-1].sum()), rnc_max=max(rnc))
    return res


def parts(key):
    a, q, w = key; return [int(x) for x in a.split(',')], float(w)


def classify(log, sym):
    """plan changes split heavy / N...H-O / other H; returns counts and largest |dE_jump| (kcal/mol)."""
    heavy = [i for i, s in enumerate(sym) if s != 'H']
    cnt = {'total': 0, 'heavy': 0, 'NHO': 0, 'otherH': 0}; mx = 0.0; prev = None
    for line in log.splitlines():
        m = PC.search(line)
        if not m: continue
        vs = [(list(map(int, a.split(','))), float(w)) for a, q, w in VAR.findall(m.group(4))]
        cnt['total'] += 1
        if m.group(3) != 'n/a':
            try: mx = max(mx, abs(float(m.group(3))) * K)
            except ValueError: pass
        cur = {tuple(a) for a, w in vs}
        old = set() if prev is None else {tuple(a) for a, w in prev}
        diff = (cur ^ old) or cur
        lead = max(prev, key=lambda v: v[1])[0] if prev else max(vs, key=lambda v: v[1])[0]

        def hpart(a):
            g = {}
            for i in heavy: g.setdefault(a[i], set()).add(i)
            return sorted(tuple(sorted(x)) for x in g.values())
        if any(hpart(list(a)) != hpart(lead) for a in diff):
            cnt['heavy'] += 1
        else:
            nho = False
            for a in diff:
                for i, s in enumerate(sym):
                    if s == 'H' and a[i] != lead[i]:
                        fa = {sym[k] for k in heavy if a[k] == a[i]}; fb = {sym[k] for k in heavy if lead[k] == lead[i]}
                        if ('N' in fa and 'O' in fb) or ('O' in fa and 'N' in fb): nho = True
            cnt['NHO' if nho else 'otherH'] += 1
        prev = vs
    return cnt, mx


def epot(wd):
    f = glob.glob(f'{wd}/**/*.md.csv', recursive=True)
    if not f: return None
    rows = [x for x in (l.split(';') for l in open(f[0], encoding='utf-8-sig').read().splitlines()[1:]) if len(x) >= 16]
    return np.array([[float(x[1]) * 1000.0, float(x[2]), float(x[6])] for x in rows])


def first_diff(e1, e2):
    if e1 is None or e2 is None: return float('nan')
    n = min(len(e1), len(e2)); d = np.nonzero(np.abs(e1[:n, 1] - e2[:n, 1]) > 0)[0]
    if len(d): return float(e1[d[0], 0])
    return float('inf') if len(e1) == len(e2) else float(e1[n - 1, 0])


def nvt_run(d):
    r = json.load(open(f'{d}/done.json'))
    r = Q.analyse(r)
    log = STRIP.sub('', open(f'{d}/nvt.log', errors='replace').read())
    sym = [a[0] for a in Q.read_xyz(f'{d}/input.xyz')]
    c, mx = classify(log, sym); r.update(plan=c, plan_max=mx, **geo(d))
    r['epot'] = epot(d)
    return r


def fmt(x, f='{:.2f}'):
    return '-' if x is None or (isinstance(x, float) and np.isnan(x)) else (('inf' if x == float('inf') else f.format(x)))


def nvt_part(out, label):
    runs = {}
    for d in sorted(glob.glob(f'{HERE}/{out}/*/done.json')):
        r = nvt_run(os.path.dirname(d)); runs[(r['sys'], r['arm'], r['seed'], r['nvt'])] = r
    for k, r in runs.items():
        p = PARTNER.get(r['arm'])
        r['div_fs'] = first_diff(r['epot'], runs[(k[0], p, k[2], k[3])]['epot']) if p and (k[0], p, k[2], k[3]) in runs else None
    print(f'\n== part {label} ({out}) ==')
    print(f'{"system":11s} {"arm":7s} {"T":>5s} {"seed":>4s} {"coll":>4s} {"t_end":>6s} {"dmin":>5s} {"rNC":>6s} {"u_max":>5s} {"f_u20":>5s} {"brk":>3s} '
          f'{"end":>3s} {"plan":>5s} {"heavy":>5s} {"NHO":>5s} {"othH":>5s} {"plmax":>7s} {"div_fs":>7s}')
    for k in sorted(runs, key=lambda k: (k[0], ARMS.index(k[1]) if k[1] in ARMS else 9, k[3], k[2])):
        r = runs[k]; c = r['plan']
        print(f'{k[0]:11s} {k[1]:7s} {k[3]:5d} {k[2]:4d} {str(r["collapse"])[0]:>4s} {r.get("t_end_fs", 0):6.0f} {r["dmin"]:5.2f} {fmt(r["rnc_max"], "{:.3f}"):>6s} '
              f'{r["u_max"]:5.2f} {r["frac_u20"]:5.3f} {r["events"]:3d} {r["broken_end"]:3d} {c["total"]:5d} {c["heavy"]:5d} {c["NHO"]:5d} {c["otherH"]:5d} '
              f'{r["plan_max"]:7.2f} {fmt(r["div_fs"], "{:.1f}"):>7s}')
    return runs


def nve_part():
    res = []
    for d in sorted(glob.glob(f'{HERE}/runs_c/*/done.json')):
        r = Q.analyse(json.load(open(d)))
        e = epot(os.path.join(os.path.dirname(d), 'nve'))
        r['net'] = float(abs(e[-1, 2] - e[0, 2]) * K / ((e[-1, 0] - e[0, 0]) / 1000.0)) if e is not None and len(e) > 2 else float('nan')
        r['epot'] = e; res.append(r)
    by = {(r['sys'], r['arm'], r['seed']): r for r in res}
    for r in res:
        p = PARTNER.get(r['arm'])
        r['div_fs'] = first_diff(r['epot'], by[(r['sys'], p, r['seed'])]['epot']) if p and (r['sys'], p, r['seed']) in by else None
    print('\n== part c (runs_c, NVE 1 ps) ==')
    for r in sorted(res, key=lambda r: (r['sys'], ARMS.index(r['arm']), r['seed'])):
        print(f'{r["sys"]:11s} {r["arm"]:7s} {r["seed"]:4d} coll {str(r["collapse"])[0]} t_end {r.get("t_end_fs", 0):6.1f} drift {r.get("drift", float("nan")):+6.2f} '
              f'net {r["net"]:5.2f} rowjmp {r.get("max_row_jump", float("nan")):5.2f} plan {r["plan_changes"]:4d} div {fmt(r["div_fs"], "{:.1f}")}')
    print('medians (n = 3 per cell): drift, |median drift| - |B0|, net change, net - B0')
    summ = {}
    for s in ('amide_w30', 'mamide_w25'):
        R0 = [r for r in res if r['sys'] == s and r['arm'] == 'B0']
        d0 = st.median(r['drift'] for r in R0); n0 = st.median(r['net'] for r in R0)
        for arm in ARMS:
            R = [r for r in res if r['sys'] == s and r['arm'] == arm]
            if not R: continue
            dm = st.median(r['drift'] for r in R if 'drift' in r); nm = st.median(r['net'] for r in R)
            summ[(s, arm)] = (dm, nm)
            print(f'  {s:11s} {arm:7s} n = {len(R)} drift {dm:+6.2f} (d|.| {abs(dm) - abs(d0):+5.2f})  net {nm:5.2f} ({nm - n0:+5.2f})  '
                  f'collapse {sum(r["collapse"] for r in R)}/{len(R)}')
    return res


def clw_part():
    out = []
    for d in sorted(glob.glob(f'{HERE}/runs_d/*/md_results_q9.json')):
        for r in json.load(open(d)):
            e = QE.analyse(r['dir']); c = e['c']
            out.append(dict(sys=r['sys'], arm=r['arm'], seed=r['seed'], collapse=r['collapse'], clo=c[('begin', 'Cl-O')],
                            reb=r['n_rebuild'], absj=None, t_end=r.get('t_end_ps')))
    print('\n== part d (runs_d, cl_w30 / h3o_w30 2000 K NVT) ==')
    for arm in ARMS:
        R = [r for r in out if r['arm'] == arm]
        if not R: continue
        clo = [r['clo'] for r in sorted(R, key=lambda r: r['seed']) if r['sys'] == 'cl_w30']
        print(f'  {arm:7s} n = {len(R)} collapses {sum(r["collapse"] for r in R)}  Cl-O formations (cl s42/43/44) {"/".join(map(str, clo))} sum {sum(clo)}  '
              f'rebuilds {sum(r["reb"] for r in R)}')
    return out


def strip(o):
    if isinstance(o, dict): return {str(k): strip(v) for k, v in o.items() if k != 'epot'}
    if isinstance(o, list): return [strip(v) for v in o]
    return o


if __name__ == '__main__':
    want = sys.argv[1:] or ['a', 'b', 'c', 'd']
    R = {}
    if 'a' in want: R['a'] = list(nvt_part('runs_a', 'a').values())
    if 'b' in want:
        R['b'] = list(nvt_part('runs_b', 'b boxes').values()); R['bgas'] = list(nvt_part('runs_bgas', 'b gas').values())
    if 'c' in want: R['c'] = nve_part()
    if 'd' in want: R['d'] = clw_part()
    json.dump(strip(R), open(f'{HERE}/q19_results_{"".join(want)}.json', 'w'), indent=1, default=str)
