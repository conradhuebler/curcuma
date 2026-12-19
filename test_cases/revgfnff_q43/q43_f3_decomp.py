#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q43 F3; AI-generated, machine-run only, not reviewed).
"""Per-call decomposition of the plan-change dE_jump from verbosity-3 logs (gfnff_frag_charge.cpp:1389-1420):
dE = D + N - Lv, D = sum_persist (a_now - a_prev) X_v(now), N = sum_enter a_now X_v(now), Lv = sum_leave a_prev X_v(prev),
X_v = E_v - E(reference rule) of the same call in kcal/mol (constant shifts cancel because sum a = 1 in both calls).
Also D at calls without a plan change (never logged). usage: q43_f3_decomp.py LOG [LOG ...]"""
import re, sys, json, statistics as st
ANSI = re.compile(r'\x1b\[[0-9;]*m')
VL = re.compile(r'variant (\S+)\s+weight ([0-9.]+)\s+E - E\(reference rule\) = ([-+0-9.]+) kcal/mol')
PL = re.compile(r'FRAGENS plan change #\d+: \d+ -> \d+ variant\(s\), dE_jump = (\S+) Eh')
EH = 627.5094740631


def calls(path):
    cur, pending, out = None, None, []
    for line in open(path, errors='replace'):
        if 'FRAGENS plan change' in line or 'variant ' in line or 'blended E' in line:
            line = ANSI.sub('', line)
        else:
            continue
        m = PL.search(line)
        if m:
            pending = float('nan') if m.group(1) == 'n/a' else float(m.group(1)) * EH; continue
        m = VL.search(line)
        if m:
            if cur is None: cur = {'v': {}, 'plan': pending}; pending = None
            cur['v'][m.group(1)] = (float(m.group(2)), float(m.group(3))); continue
        if 'blended E' in line and cur is not None:
            out.append(cur); cur = None
    return out


res = {}
for path in sys.argv[1:]:
    cs = calls(path)
    rows, drift_np = [], []
    for i in range(1, len(cs)):
        p, c = cs[i - 1]['v'], cs[i]['v']
        D = sum((c[k][0] - p[k][0]) * c[k][1] for k in c if k in p)
        N = sum(c[k][0] * c[k][1] for k in c if k not in p)
        Lv = sum(p[k][0] * p[k][1] for k in p if k not in c)
        # the weights of the PERSISTING keys at the previous call do not sum to 1 when keys left; X is relative to e_master(now)
        # for both sums, so the identity is exact only up to the e_master shift times (sum a_prev of leaving keys) - in residual
        if cs[i]['plan'] is not None:
            rows.append(dict(dE=cs[i]['plan'], D=D, N=N, Lv=Lv, res=cs[i]['plan'] - (D + N - Lv), wl=sum(p[k][0] for k in p if k not in c), we=sum(c[k][0] for k in c if k not in p)))
        elif set(p) == set(c):
            drift_np.append(abs(D))
    tot = sum(abs(r['dE']) for r in rows if r['dE'] == r['dE'])
    sD = sum(abs(r['D']) for r in rows); sNL = sum(abs(r['N'] - r['Lv']) for r in rows); sres = sum(abs(r['res']) for r in rows if r['res'] == r['res'])
    big = [r for r in rows if abs(r['dE']) >= 0.5]
    name = path.split('/')[-2]
    res[name] = dict(calls=len(cs), plan_lines=len(rows), sum_abs_dE=tot, sum_abs_D=sD, sum_abs_N_minus_Lv=sNL, sum_abs_residual=sres,
                     drift_noplan_n=len(drift_np), drift_noplan_sum=sum(drift_np), drift_noplan_median=st.median(drift_np) if drift_np else 0,
                     drift_noplan_p99=sorted(drift_np)[int(.99 * len(drift_np))] if drift_np else 0,
                     plan_D_median=st.median([abs(r['D']) for r in rows]) if rows else 0,
                     big=[{k: round(v, 3) for k, v in r.items()} for r in sorted(big, key=lambda r: -abs(r['dE']))[:8]])
    r = res[name]
    print(f"{name}: calls {r['calls']}, plan lines {r['plan_lines']}, sum|dE| {tot:.2f}, sum|D| {sD:.2f} ({100*sD/max(tot,1e-9):.0f}%), "
          f"sum|N-Lv| {sNL:.2f} ({100*sNL/max(tot,1e-9):.0f}%), sum|residual| {sres:.2f}; no-plan calls {r['drift_noplan_n']}: |D| median {r['drift_noplan_median']:.4f} "
          f"p99 {r['drift_noplan_p99']:.3f} sum {r['drift_noplan_sum']:.1f}; plan-call |D| median {r['plan_D_median']:.4f}")
    for b in r['big']: print('   ', b)
json.dump(res, open('q43_f3_results.json', 'w'), indent=1)
