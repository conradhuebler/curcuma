#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q6 gate G1, supplement; AI-generated, machine-tested only).
"""Q6 G1 supplement: (1) round trip forward + backward along the fine path in ONE carried react instance: does the
energy at each frame depend on the direction it was reached from (hysteresis), and does it return to the start value
(closed loop)? (2) grid refinement fine10 -> fine40: is the largest raw step on the fine path a step (stays) or a slope
(shrinks with the spacing)?  Reuses g1_carried_scan.py.  usage: python3 g1_roundtrip.py [--jobs 8]
"""
import argparse, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import g1_carried_scan as G

K = G.K


def interp(xyz, order, sub):
    frames, at = [], []
    for j, k in enumerate(order):
        if j > 0:
            p = order[j - 1]
            for t in range(1, sub):
                frames.append(xyz[p] + (xyz[k] - xyz[p]) * t / sub)
        at.append(len(frames)); frames.append(xyz[k])
    return frames, at


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', default=f'{G.REPO}/release_m/curcuma')
    ap.add_argument('--q0', default=os.path.normpath(f'{G.REPO}/../_q0_orca'))
    ap.add_argument('--out', default=f'{HERE}/g1_rt')
    ap.add_argument('--jobs', type=int, default=8)
    a = ap.parse_args()
    os.makedirs(f'{a.out}/logs', exist_ok=True); G.TMP = f'{a.out}/_tmp'; os.makedirs(G.TMP, exist_ok=True)
    ref = G.A.load_ref(a.q0)
    tasks = [(v, n, kind) for v in G.VARS for n in ref for kind in ('rt10', 'fine40_fwd', 'fine40_bwd')]

    def work(t):
        v, n, kind = t; r = ref[n]; N = len(r['xyz'])
        if kind == 'rt10':
            order = list(range(N)) + list(range(N - 2, -1, -1)); sub = 10
        else:
            order = list(range(N)) if kind.endswith('fwd') else list(range(N - 1, -1, -1)); sub = 40
        frames, at = interp(r['xyz'], order, sub)
        res = G.run(os.path.abspath(a.curcuma), G.VARS[v], r['sym'], frames, r['chg'], 'carried', f'{a.out}/logs/{v}_{n}_{kind}')
        return t, res, order, at

    with ThreadPoolExecutor(a.jobs) as ex:
        out = list(ex.map(work, tasks))
    R = {}
    for (v, n, kind), res, order, at in out:
        Ef = np.array([np.nan if e is None else e for e in res['E']]) * K
        o = {'rc': res['rc'], 'max_raw_step_path': float(np.nanmax(np.abs(np.diff(Ef))))}
        if kind == 'rt10':
            N = len(ref[n]['xyz'])
            first = {k: Ef[at[j]] for j, k in enumerate(order[:N])}
            second = {k: Ef[at[j]] for j, k in enumerate(order) if j >= N - 1}
            d = np.array([second[k] - first[k] for k in range(N)])
            o.update(max_abs_fwd_minus_bwd=float(np.abs(d).max()), at=int(np.abs(d).argmax()), return_to_start=float(d[0]))
        R.setdefault(v, {}).setdefault(n, {})[kind] = o
    json.dump(R, open(f'{a.out}/g1_rt_results.json', 'w'), indent=1)
    L = ['round trip (one instance, fine10 there and back): max |E_back - E_there| at the same frame (kcal/mol) @frame, '
         'E_back - E_there at the start frame; largest raw step on the fine10 round trip / fine40 fwd / fine40 bwd path']
    for v in R:
        L.append(f'== {v}')
        for n in ref:
            x = R[v][n]
            L.append(f'{n:8s} hyst {x["rt10"]["max_abs_fwd_minus_bwd"]:7.2f}@{x["rt10"]["at"]:<3d} return {x["rt10"]["return_to_start"]:8.4f}'
                     f'   step rt10 {x["rt10"]["max_raw_step_path"]:6.2f}  fine40 fwd {x["fine40_fwd"]["max_raw_step_path"]:6.2f}'
                     f'  bwd {x["fine40_bwd"]["max_raw_step_path"]:6.2f}')
    t = '\n'.join(L); open(f'{a.out}/g1_rt_tables.txt', 'w').write(t + '\n'); print(t)


if __name__ == '__main__':
    main()
