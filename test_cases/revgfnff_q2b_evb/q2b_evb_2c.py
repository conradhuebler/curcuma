#!/usr/bin/env python3
"""Claude Generated (Dec 6, 2026, RWP-Q Q2b stage 2c): diagonal term for the VB diabats of rev_vb_evb so that the EVB energy
along the symmetric stretch has its minimum at the r2SCAN-3c position.

Pre-registered (rules of the task; candidate list fixed in docs/REV_GFNFF_Q2B_EVB_STAGE2_2026-12-06.md, section Stage 2c,
before any test evaluation):
  base = the selected stage-2b model (R0 + R2 + R3 + R6 rev_vb_cn_exclude, coupling 'onesided', beta refit on the scans)
  candidates (diagonal terms; element data only from model quantities, at most ONE global parameter fitted on the 4 scans):
    C1 'rm'      rev_vb_rep_membership: forced-off pair pure non-bonded repulsion, forced bond pure bonded (no parameter)
    C2 'rm_nor2' C1 with the R2 Born-Mayer wall removed (its D_Z = 0; the model's own non-bonded wall replaces it; no param.)
    C3 'rho'     the R2 decay length rho as the one global parameter, fitted on the scan shape (grid 0.10-0.60 A), without C1
                 (C1 and C2 failed on the training scans before C3 was fixed; see the doc)
  training = the 4 symmetric r2SCAN-3c stretch scans A1_sym_F/Cl/Br/I (shape: one free constant per scan, 100 frames) and
  the 9 symmetric TS (h_Z from the DLPNO forward barrier, as in stage 2b); selection = minimum total scan-shape rms.
  test (evaluated once per candidate, all reported): K1 complexes n = 33, K3 n = 18 asymmetric TS, K4 LOEO (9 elements).
Usage: q2b_evb_2c.py train | test   (env Q2B_BIN, Q2B_WORKERS); cache rows_2c.json (E_A, E_B per variant and structure)."""
import json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q2b_evb_2b as B   # noqa: E402

CPATH = f'{HERE}/rows_2c.json'
BASE = ['-gfnff.rev_vb_cn_exclude', 'true', '-gfnff.rev_vb_evb_coupling', 'onesided']
RM = ['-gfnff.rev_vb_rep_membership', 'true']
NOR2 = ['-gfnff.rev_vb_contact_rep_table', ';'.join(f'{z}:0,1.5' for z in B.ZOF.values())]
RHO_GRID = [0.10, 0.15, 0.20, 0.25, 0.30, 0.345, 0.40, 0.50, 0.60]


def variants():
    v = {'base': BASE, 'rm': BASE + RM, 'rm_nor2': BASE + RM + NOR2}
    for r in RHO_GRID:
        v[f'rho{r}'] = BASE + ['-gfnff.rev_vb_contact_rep_rho', f'{r}']
    return v


def diabats(data, key, extra, names):
    cache = json.load(open(CPATH)) if os.path.exists(CPATH) else {}
    todo = [n for n in names if f'{key}|{n}' not in cache]
    if todo:
        with ThreadPoolExecutor(int(os.environ.get('Q2B_WORKERS', '14'))) as ex:
            for n, r in zip(todo, ex.map(lambda n: B.run(data.S[n], extra), todo)):
                cache[f'{key}|{n}'] = r
        json.dump(cache, open(CPATH, 'w'))
    bad = [n for n in names if cache[f'{key}|{n}']['EA'] is None]
    if bad:
        raise SystemExit(f'FAILED {key} {bad[:4]} {cache[f"{key}|{bad[0]}"].get("tail", "")[-400:]}')
    return {n: cache[f'{key}|{n}'] for n in names}


def train_names(data):
    return [n for X in data.scan for n in data.scan[X][0]] + [data.ts[f'{z}_{z}']['name'] for z in B.ELEM9]


def scan_summary(m):
    pr = m.scan_profiles()
    rms = np.sqrt(m.scan_rss(m.beta) / 100)
    am = {X: int(np.argmin(pr[X][0])) - int(np.argmin(pr[X][1])) for X in pr}
    aa = {X: int(np.argmin(pr[X][2])) - int(np.argmin(pr[X][1])) for X in pr}
    per = {X: float(np.std(pr[X][0] - pr[X][1])) for X in pr}
    step = {X: float(np.max(np.abs(np.diff(pr[X][0])))) for X in pr}
    return rms, am, aa, per, step


def main():
    os.makedirs(f'{HERE}/_tmp', exist_ok=True)
    data = B.Data()
    mode = sys.argv[1] if len(sys.argv) > 1 else 'train'
    V = variants()
    keys = sys.argv[2:] or list(V)
    if mode == 'train':
        for k in keys:
            E = diabats(data, k, V[k], train_names(data))
            m = B.Model(data, E, 'onesided')
            rms, am, aa, per, step = scan_summary(m)
            print(f'{k:12s} beta {m.beta:5.2f} shape rms {rms:6.3f} per scan ' + ' '.join(f'{X} {v:5.2f}' for X, v in per.items())
                  + f' | argmin EVB-r2 {am} E_A-r2 {aa} | max step ' + ' '.join(f'{v:.1f}' for v in step.values())
                  + ' | h ' + ', '.join(f'{z} {v:.1f}' for z, v in m.h.items()), flush=True)
    elif mode == 'test':
        for k in keys:
            print(f'=== candidate {k}: {" ".join(V[k])}')
            E = diabats(data, k, V[k], sorted(data.S))
            B.Model(data, E, 'onesided').report()
    elif mode == 'profile':
        for k in keys:
            E = diabats(data, k, V[k], train_names(data))
            m = B.Model(data, E, 'onesided')
            for X, (e, r2, ea) in m.scan_profiles().items():
                print(k, X, 'EVB-min', ' '.join(f'{v:5.1f}' for v in e - e.min()))
                print(k, X, 'r2 -min', ' '.join(f'{v:5.1f}' for v in r2 - r2.min()))
                print(k, X, 'E_A-min', ' '.join(f'{v:5.1f}' for v in ea - ea.min()))


if __name__ == '__main__':
    main()
