#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 7, 2026, RWP4 step F0.2; AI-generated, machine-tested only).
"""F0.2: the 7 relaxed proton-transfer scans of Q0 (key A2 of q0_summary.json) against curcuma variants.

For every system (donor D, transferred H, acceptor A = nearest other heavy atom of H in each frame) and every scan
point (r2SCAN-3c relaxed geometry from jobs/A2_relsp_<name>/result.json 'frames'; the geometries are NOT relaxed with
curcuma): curcuma -sp energies, Phase-2 charges (q0_holdout.run_sp, FIFO of -gfnff.dump_charges, ensemble blend) and
dipole against the r2SCAN-3c profile (relaxed_kcal), Hirshfeld charges and dipole (A2 of q0_summary.json).

Per variant and system: rms of (E - E_ref) after removing the constant offset (mean difference), position of the
maximum (index and r) and barrier forward/reverse relative to the lowest point left/right of the maximum, largest
neighbour step of the difference curve ("stairs"), charges of H, D, A against Hirshfeld (MAD, mean signed, range
over the scan), |dipole| against the reference. Shape comparison only: r2SCAN-3c is no reliable reference for anions
(mean |I| 10.83 kcal/mol in Q0).

usage: python3 a2_proton_transfer.py --curcuma BIN [--q0 DIR] [--out DIR] [--jobs 3]
Results are cached per variant and frame in OUT/sp_cache.json; OUT/a2_results.json holds all numbers.
"""
import argparse, json, os, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, f'{REPO}/scripts')
import q0_holdout as Q  # reused: run_sp, blend_charges, dipole_debye, VARIANTS, K, AU2D, ANG2BOHR, MASS, RCOV

K, AU2D = Q.K, Q.AU2D
# system -> (net charge, donor atom, transferred H atom), from the scan keyword of jobs/A2_relscan_<name>/inp.inp
SYSTEMS = {'clh2o': (-1, 0, 1), 'fh2o': (-1, 0, 1), 'h5o2': (1, 0, 4), 'h7o3': (1, 6, 7), 'h9o4': (1, 9, 11),
           'n2h7': (1, 0, 1), 'ohh2o': (-1, 2, 0)}
REACT = ['-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true']
VARS = {
    'b2': ['-method', 'revgfnff'],
    'b2_csr': ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true'],
    'gfnff': ['-method', 'gfnff'],
    'sqe': ['-method', 'revgfnff', '-gfnff.rev_charge_model', 'sqe'],
    'b0': ['-method', 'revgfnff', '-gfnff.rev_preset', 'b0'],
    'b2_react': ['-method', 'revgfnff'] + REACT,
    'b2_csr_react': ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true'] + REACT,
}


def load_ref(q0):
    S = json.load(open(f'{q0}/q0_summary.json'))['A2']; out = {}
    for name, (chg, d, h) in SYSTEMS.items():
        r = json.load(open(f'{q0}/jobs/A2_relsp_{name}/result.json'))
        sym, xyz = [], []
        for fr in r['frames']:
            L = [l.split() for l in fr.strip().split('\n')]
            sym = [l[0] for l in L]; xyz.append(np.array([l[1:4] for l in L], float))
        a = S[name]
        out[name] = dict(chg=chg, d=d, h=h, sym=sym, xyz=xyz, r=np.array(a['r']), E=np.array(a['relaxed_kcal']),
                         hirsh=np.array(a['hirshfeld']), dip=np.linalg.norm(np.array(a['dipole_au']), axis=1) * AU2D,
                         dipvec=np.array(a['dipole_au']))
        assert len(out[name]['xyz']) == len(out[name]['r']) == len(out[name]['hirsh']), name
    return out


def acceptor(sym, xyz, d, h):
    """nearest heavy atom to H other than the donor"""
    best = None
    for i, s in enumerate(sym):
        if s == 'H' or i == d:
            continue
        r = np.linalg.norm(xyz[i] - xyz[h])
        if best is None or r < best[0]:
            best = (r, i)
    return best[1]


def curve_shape(E):
    """index of the maximum, forward barrier (max - lowest point left of/at it), reverse barrier (max - lowest right/at)"""
    i = int(np.argmax(E)); return i, float(E[i] - E[:i + 1].min()), float(E[i] - E[i:].min())


def dip_origin(sym, xyz, q, origin):
    return float(np.linalg.norm((np.array(q)[:, None] * (xyz - origin) * Q.ANG2BOHR).sum(0)) * AU2D)


def run_all(binary, ref, cache, cpath, jobs):
    todo = [(v, n, k) for v in VARS for n in ref for k in range(len(ref[n]['xyz'])) if f'{v}|{n}|{k}|{" ".join(VARS[v])}' not in cache]
    print(f'{sum(len(r["xyz"]) for r in ref.values())} frames, {len(VARS)} variants, {len(todo)} single points to run', flush=True)

    def work(t):
        v, n, k = t; r = ref[n]; return t, Q.run_sp(binary, VARS[v], r['sym'], r['xyz'][k], r['chg'])
    with ThreadPoolExecutor(jobs) as ex:
        for j, ((v, n, k), res) in enumerate(ex.map(work, todo)):
            cache[f'{v}|{n}|{k}|{" ".join(VARS[v])}'] = res
            if j % 100 == 99:
                json.dump(cache, open(cpath, 'w'))
    json.dump(cache, open(cpath, 'w'))


def evaluate(ref, cache):
    R = {}
    for n, r in ref.items():
        N = len(r['xyz']); acc = [acceptor(r['sym'], r['xyz'][k], r['d'], r['h']) for k in range(N)]
        m = np.array([Q.MASS[s] for s in r['sym']])
        # origin check: does Hirshfeld about the frame origin or about the COM reproduce the ORCA dipole?
        dh0 = np.array([dip_origin(r['sym'], r['xyz'][k], r['hirsh'][k], np.zeros(3)) for k in range(N)])
        dhc = np.array([dip_origin(r['sym'], r['xyz'][k], r['hirsh'][k], (m[:, None] * r['xyz'][k]).sum(0) / m.sum()) for k in range(N)])
        qh_ref = r['hirsh'][:, r['h']]; qd_ref = r['hirsh'][np.arange(N), r['d']]; qa_ref = np.array([r['hirsh'][k, acc[k]] for k in range(N)])
        ri, rb_f, rb_r = curve_shape(r['E'])
        # geometric crossing of the H between donor and acceptor (r_DH = r_HA)
        cross = [float(np.linalg.norm(r['xyz'][k][r['h']] - r['xyz'][k][r['d']]) - np.linalg.norm(r['xyz'][k][r['h']] - r['xyz'][k][acc[k]])) for k in range(N)]
        cross_idx = next((k for k in range(N) if cross[k] > 0), None)
        o = {'n_points': N, 'charge': r['chg'], 'acceptor_atoms': sorted(set(acc)), 'r': r['r'].tolist(),
             'ref': {'imax': ri, 'r_max': float(r['r'][ri]), 'barrier_fwd': rb_f, 'barrier_rev': rb_r, 'Emax': float(r['E'][ri]),
                     'q_H_range': float(qh_ref[-1] - qh_ref[0]), 'dip_D_mean': float(r['dip'].mean()),
                     'first_point_where_rDH_gt_rHA': cross_idx,
                     'dip_hirsh_origin0_vs_orca_mae_D': float(np.abs(dh0 - r['dip']).mean()),
                     'dip_hirsh_COM_vs_orca_mae_D': float(np.abs(dhc - r['dip']).mean())},
             'variants': {}}
        for v in VARS:
            res = [cache[f'{v}|{n}|{k}|{" ".join(VARS[v])}'] for k in range(N)]
            if any(x.get('energy_eh') is None for x in res):
                o['variants'][v] = {'failed': [k for k, x in enumerate(res) if x.get('energy_eh') is None]}; continue
            E = np.array([x['energy_eh'] for x in res]) * K; E -= E.min()
            # offset: mean of E - E_ref over the scan (E already shifted by its own minimum; E_ref shifted by its minimum)
            diff = E - r['E']; diff -= diff.mean()
            ci, cf, cr = curve_shape(E)
            dstep = np.abs(np.diff(diff)); estep = np.abs(np.diff(E)); rstep = np.abs(np.diff(r['E']))
            q = np.array([x['q'] if x.get('q') else [np.nan] * len(r['sym']) for x in res])
            qh = q[:, r['h']]; qd = q[:, r['d']]; qa = np.array([q[k, acc[k]] for k in range(N)])
            dip_c = np.array([Q.dipole_debye(r['sym'], r['xyz'][k], q[k]) for k in range(N)])
            dip_0 = np.array([dip_origin(r['sym'], r['xyz'][k], q[k], np.zeros(3)) for k in range(N)])
            nv = [x.get('ens_variants') or 1 for x in res]
            sw = next((k for k in range(N) if nv[k] > 1), None); sw_end = next((k for k in reversed(range(N)) if nv[k] > 1), None)
            qjump = np.abs(np.diff(qh))
            o['variants'][v] = {
                'rms_after_offset': float(np.sqrt((diff ** 2).mean())), 'max_abs_diff': float(np.abs(diff).max()),
                'imax': ci, 'r_max': float(r['r'][ci]), 'dimax_vs_ref': ci - ri, 'barrier_fwd': cf, 'barrier_rev': cr,
                'Emax': float(E.max()), 'max_diff_step': float(dstep.max()), 'max_diff_step_at': int(dstep.argmax()),
                'n_diff_steps_gt_2': int((dstep > 2.0).sum()), 'max_step_cur': float(estep.max()), 'max_step_ref': float(rstep.max()),
                'q_H_mad': float(np.nanmean(np.abs(qh - qh_ref))), 'q_H_mean_signed': float(np.nanmean(qh - qh_ref)),
                'q_H_range': float(qh[-1] - qh[0]), 'q_H_max_jump': float(np.nanmax(qjump)), 'q_H_max_jump_at': int(np.nanargmax(qjump)),
                'q_D_mad': float(np.nanmean(np.abs(qd - qd_ref))), 'q_D_mean_signed': float(np.nanmean(qd - qd_ref)),
                'q_A_mad': float(np.nanmean(np.abs(qa - qa_ref))), 'q_A_mean_signed': float(np.nanmean(qa - qa_ref)),
                'q_D_range': float(qd[-1] - qd[0]), 'q_A_range': float(qa[-1] - qa[0]),
                'dip_COM_mean_diff_D': float(np.nanmean(dip_c - r['dip'])), 'dip_COM_mad_D': float(np.nanmean(np.abs(dip_c - r['dip']))),
                'dip_origin0_mean_diff_D': float(np.nanmean(dip_0 - r['dip'])), 'dip_origin0_mad_D': float(np.nanmean(np.abs(dip_0 - r['dip']))),
                'ens_first_multi': sw, 'ens_last_multi': sw_end, 'ens_variants': nv, 'q_modes': sorted(set(x.get('q_mode') for x in res)),
                'E_cur': E.tolist(), 'q_H': qh.tolist()}
        o['ref']['E'] = r['E'].tolist(); o['ref']['q_H'] = qh_ref.tolist(); o['ref']['q_D'] = qd_ref.tolist(); o['ref']['q_A'] = qa_ref.tolist()
        R[n] = o
    return R


def tables(R):
    L = []
    for n, o in R.items():
        ref = o['ref']
        L.append(f'\n{n} (n = {o["n_points"]}, charge {o["charge"]:+d}); ref r2SCAN-3c: max at idx {ref["imax"]} r = {ref["r_max"]:.2f}, '
                 f'fwd {ref["barrier_fwd"]:.1f} rev {ref["barrier_rev"]:.1f}, Emax {ref["Emax"]:.1f}; Hirsh q_H range {ref["q_H_range"]:+.3f}; '
                 f'rDH>rHA from idx {ref["first_point_where_rDH_gt_rHA"]}; dipole origin check MAE hirsh@0 {ref["dip_hirsh_origin0_vs_orca_mae_D"]:.2f} / @COM {ref["dip_hirsh_COM_vs_orca_mae_D"]:.2f} D')
        L.append(f'{"var":13s} {"rms":>6s} {"imax":>4s} {"fwd":>6s} {"rev":>6s} {"stepD":>6s} {"n>2":>3s} {"dqH":>6s} {"qHmad":>6s} {"qDmad":>6s} {"qAmad":>6s} {"dipCOMd":>8s} {"dip0d":>7s} {"ens":>7s}')
        for v, x in o['variants'].items():
            if 'failed' in x:
                L.append(f'{v:13s} FAILED {len(x["failed"])} points'); continue
            ens = f'{x["ens_first_multi"]}-{x["ens_last_multi"]}' if x['ens_first_multi'] is not None else '-'
            L.append(f'{v:13s} {x["rms_after_offset"]:6.2f} {x["imax"]:4d} {x["barrier_fwd"]:6.1f} {x["barrier_rev"]:6.1f} {x["max_diff_step"]:6.2f} {x["n_diff_steps_gt_2"]:3d}'
                     f' {x["q_H_max_jump"]:6.3f} {x["q_H_mad"]:6.3f} {x["q_D_mad"]:6.3f} {x["q_A_mad"]:6.3f} {x["dip_COM_mean_diff_D"]:+8.2f} {x["dip_origin0_mean_diff_D"]:+7.2f} {ens:>7s}')
    # summary over systems
    L.append('\nSUMMARY over systems (n = 7): median / max of rms, median q_H MAD, number of systems with |imax - ref| > 1')
    for v in VARS:
        xs = [o['variants'][v] for o in R.values() if 'failed' not in o['variants'][v]]
        if not xs:
            continue
        rms = [x['rms_after_offset'] for x in xs]
        L.append(f'{v:13s} n={len(xs)} rms med {np.median(rms):5.2f} max {max(rms):5.2f}  qH MAD med {np.median([x["q_H_mad"] for x in xs]):.3f}  '
                 f'|dimax|>1: {sum(abs(x["dimax_vs_ref"]) > 1 for x in xs)}  stairs(n>2) sum {sum(x["n_diff_steps_gt_2"] for x in xs)}')
    return '\n'.join(L)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', default=f'{REPO}/release_m/curcuma')
    ap.add_argument('--q0', default=os.path.normpath(f'{REPO}/../_q0_orca'))
    ap.add_argument('--out', default=f'{REPO}/test_cases/revgfnff_q4_a2')
    ap.add_argument('--jobs', type=int, default=3)
    a = ap.parse_args()
    os.makedirs(f'{a.out}/_tmp', exist_ok=True); Q.TMPROOT = f'{a.out}/_tmp'
    ref = load_ref(a.q0); cpath = f'{a.out}/sp_cache.json'
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    run_all(os.path.abspath(a.curcuma), ref, cache, cpath, a.jobs)
    R = evaluate(ref, cache); json.dump(R, open(f'{a.out}/a2_results.json', 'w'), indent=1)
    t = tables(R); open(f'{a.out}/a2_tables.txt', 'w').write(t); print(t)


if __name__ == '__main__':
    main()
