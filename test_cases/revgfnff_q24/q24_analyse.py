#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, Q24; AI-generated, machine-run only, not reviewed).
"""Q24 analysis per PREREG.md: M2-rep (runs_a) and M3-rep (runs_c), arms A = B0 (skip_h by preset b2), B = V1a. Writes q24_results.json."""
import glob, json, os, re, statistics as st, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
Q19 = os.path.join(HERE, '..', 'revgfnff_q19')
sys.path.insert(0, Q19); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13'))
import q19_analyse as A19  # noqa: E402
import q13_md as Q  # noqa: E402
K = 627.5094740631
JUMP = re.compile(r'REACT rebuild #\d+: \d+ bonds, dE_jump = (-?[\d.]+(?:e[-+]?\d+)?) Eh')
NAME = {'B0': 'A', 'V1a': 'B'}


def boot(d, n=20000):
    d = np.asarray(d, float); rng = np.random.default_rng(1)
    bs = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(n)])
    return float(d.mean()), [float(x) for x in np.percentile(bs, [2.5, 97.5])]


def wilson(k, n, z=1.959964):
    p = k / n; den = 1 + z * z / n; c = (p + z * z / (2 * n)) / den; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return float(c - h), float(c + h)


def rank(x):
    return A19.__dict__.get('rank') or None


def spearman(x, y):
    from math import isnan
    def rk(v):
        o = np.argsort(v, kind='mergesort'); r = np.empty(len(v)); i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]: j += 1
            r[o[i:j + 1]] = (i + j) / 2 + 1; i = j + 1
        return r
    return float(np.corrcoef(rk(np.asarray(x)), rk(np.asarray(y)))[0, 1])


def part_a():
    runs = {}
    for d in sorted(glob.glob(f'{HERE}/runs_a/*/done.json')):
        r = A19.nvt_run(os.path.dirname(d)); runs[(r['arm'], r['nvt'], r['seed'])] = r
    out = {}; res = {}
    for T in (800, 1000):
        seeds = sorted(s for (a, t, s) in runs if a == 'B0' and t == T and ('V1a', T, s) in runs)
        row = {}
        for arm in ('B0', 'V1a'):
            R = [runs[(arm, T, s)] for s in seeds]
            ok = [bool((not r['collapse']) and r['rnc_max'] <= 1.7) for r in R]
            dis = [r['rnc_max'] > 3.0 for r in R]
            pc = {k: sum(r['plan'][k] for r in R) for k in ('total', 'heavy', 'NHO', 'otherH')}
            ks = sum(ok); w = wilson(ks, len(ok))
            row[arm] = dict(n=len(R), k=ks, wilson=w, dis=int(sum(dis)), coll=int(sum(r['collapse'] for r in R)),
                            rmax=[r['rnc_max'] for r in R], rmax_max=max(r['rnc_max'] for r in R), rmax_med=float(np.median([r['rnc_max'] for r in R])),
                            plan=pc, plan_max=max(r['plan_max'] for r in R), ok=ok,
                            over17=[(s, round(r['rnc_max'], 3)) for s, r in zip(seeds, R) if r['rnc_max'] > 1.7 or r['collapse']])
        dif = [int(b) - int(a) for a, b in zip(row['B0']['ok'], row['V1a']['ok'])]
        m, ci = boot(dif)
        dr = [runs[('V1a', T, s)]['rnc_max'] - runs[('B0', T, s)]['rnc_max'] for s in seeds]
        mr, cir = boot(dr)
        c_i = row['V1a']['k'] >= 28; c_ii = row['V1a']['dis'] == 0; c_iii = ci[0] > -0.15
        row['diff'] = dict(mean=m, ci=ci, rmax_diff=mr, rmax_ci=cir, pos=sum(x > 0 for x in dif), neg=sum(x < 0 for x in dif), tie=sum(x == 0 for x in dif))
        row['rule'] = dict(i=c_i, ii=c_ii, iii=c_iii, met=c_i and c_ii and c_iii)
        out[T] = row
        print(f'\n== M2-rep {T} K, n = {len(seeds)} paired seeds ==')
        for arm in ('B0', 'V1a'):
            x = row[arm]
            print(f'  arm {NAME[arm]} ({arm}): <=1.7 A {x["k"]}/{x["n"]} Wilson [{x["wilson"][0]:.3f}, {x["wilson"][1]:.3f}]  >3 A (dissoc) {x["dis"]}  collapses {x["coll"]}  '
                  f'r max: median {x["rmax_med"]:.3f}, max {x["rmax_max"]:.3f}  plan changes total/heavy/NHO/otherH {x["plan"]["total"]}/{x["plan"]["heavy"]}/{x["plan"]["NHO"]}/{x["plan"]["otherH"]} largest |dE_jump| {x["plan_max"]:.2f} kcal/mol')
            print(f'     runs > 1.7 A or collapsed (seed, r max): {x["over17"]}')
        print(f'  share diff B-A: mean {m:+.3f} CI [{ci[0]:+.3f}, {ci[1]:+.3f}] (+{row["diff"]["pos"]} -{row["diff"]["neg"]} ={row["diff"]["tie"]}); r max diff mean {mr:+.4f} A CI [{cir[0]:+.4f}, {cir[1]:+.4f}]')
        print(f'  rule: (i) B >= 28/30: {c_i}; (ii) no dissociation in B: {c_ii}; (iii) CI lower > -0.15: {c_iii} -> M2 {"met" if row["rule"]["met"] else "NOT met"}')
    return out


def jumps(wd):
    txt = open(f'{wd}/nve/nve.log', errors='replace').read(); txt = A19.STRIP.sub('', txt)
    j = [float(x) * K for x in JUMP.findall(txt)]
    return len(j), sum(abs(x) for x in j)


def part_c():
    runs = {}
    for d in sorted(glob.glob(f'{HERE}/runs_c/*/done.json')):
        r = Q.analyse(json.load(open(d))); r['nreb'], r['S'] = jumps(r['dir']); runs[(r['sys'], r['arm'], r['seed'])] = r
    out = {}
    for sysn in ('amide_w30', 'mamide_w25'):
        seeds = sorted(s for (x, a, s) in runs if x == sysn and a == 'B0' and (sysn, 'V1a', s) in runs)
        row = {}
        for arm in ('B0', 'V1a'):
            R = [runs[(sysn, arm, s)] for s in seeds]
            dr = [r.get('drift', float('nan')) for r in R]
            row[arm] = dict(n=len(R), coll=int(sum(r['collapse'] for r in R)), drift=dr, absdrift_med=float(np.median(np.abs(dr))), drift_med=float(np.median(dr)),
                            absmed=abs(float(np.median(dr))), S=[r['S'] for r in R], nreb=[r['nreb'] for r in R], S_med=float(np.median([r['S'] for r in R])),
                            Splan=[r['plan_dEjump_abs'] for r in R], plan_n=[r['plan_changes'] for r in R])
        d = [abs(b) - abs(a) for a, b in zip(row['B0']['drift'], row['V1a']['drift'])]
        m, ci = boot(d)
        dS = [b - a for a, b in zip(row['B0']['S'], row['V1a']['S'])]
        mS, ciS = boot(dS)
        q19d = row['V1a']['absmed'] - row['B0']['absmed']
        dd = [b - a for a, b in zip(row['B0']['drift'], row['V1a']['drift'])]
        pool_d = np.abs(row['B0']['drift'] + row['V1a']['drift']); pool_S = np.array(row['B0']['S'] + row['V1a']['S'])
        sp = spearman(pool_d, pool_S); pe = float(np.corrcoef(pool_d, pool_S)[0, 1])
        spd = spearman(d, dS); ped = float(np.corrcoef(d, dS)[0, 1])
        met = ci[1] <= 0.3
        expl = abs(sp) >= 0.7 and np.sign(mS) == np.sign(m)
        row['stat'] = dict(d_mean=m, d_ci=ci, q19_style=q19d, S_diff=mS, S_ci=ciS, spearman_pool=sp, pearson_pool=pe, spearman_diff=spd, pearson_diff=ped,
                           met=bool(met), explained=bool(expl), pos=sum(x > 0 for x in d), neg=sum(x < 0 for x in d))
        out[sysn] = row
        print(f'\n== M3-rep {sysn}, n = {len(seeds)} paired seeds ==')
        for arm in ('B0', 'V1a'):
            x = row[arm]
            print(f'  arm {NAME[arm]} ({arm}): collapses {x["coll"]}  drift median {x["drift_med"]:+.3f}, |drift| median {x["absdrift_med"]:.3f}, max |drift| {np.max(np.abs(x["drift"])):.3f} kcal/mol/ps; '
                  f'S_master median {x["S_med"]:.2f} (mean {np.mean(x["S"]):.2f}) kcal/mol, rebuilds median {int(np.median(x["nreb"]))}')
        print(f'  d = |drift_B| - |drift_A|: mean {m:+.3f} CI [{ci[0]:+.3f}, {ci[1]:+.3f}] (+{row["stat"]["pos"]} -{row["stat"]["neg"]}); Q19-style |median B| - |median A| {q19d:+.3f}')
        print(f'  S_master diff B-A: mean {mS:+.2f} CI [{ciS[0]:+.2f}, {ciS[1]:+.2f}] kcal/mol; |drift| vs S: pooled n = 20 Spearman {sp:+.2f} Pearson {pe:+.2f}; paired differences n = 10 Spearman {spd:+.2f} Pearson {ped:+.2f}')
        print(f'  rule: upper CI {ci[1]:+.3f} <= 0.3 -> M3 {"met" if met else "NOT met"}; rebuild sum explains drift: {bool(expl)}')
    return out


if __name__ == '__main__':
    R = dict(a=part_a(), c=part_c())
    json.dump(R, open(f'{HERE}/q24_results.json', 'w'), indent=1, default=str)
