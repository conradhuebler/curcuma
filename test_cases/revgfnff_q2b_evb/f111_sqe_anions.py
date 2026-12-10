#!/usr/bin/env python3
# Claude Generated (Dec 10, 2026, RWP-Q F1.11, hypothesis B of docs/REV_GFNFF_FABLE_REVIEW_ESP_2026-12-10.md).
# Status: AI-generated, machine-run, not reviewed.
#
# Question: does the SQE charge model (-gfnff.rev_charge_model sqe, bond hardness kappa_ij = kappa0_ij / b_ij,
# kappa0_ij = (kappa_Zi + kappa_Zj)/2) with ONE uniform kappa shrink the substituent dependence of the model PA of the
# 64 ions of f14_species_table.json? Plan fixed in the task before any number was seen:
#   B1: kappa in {0.05, 0.1, 0.2, 0.4, 0.8} Eh (k = 5 values seen), b2 and b2 + CSR; per role (anion / cation):
#       (i)  sd ratio sd(PA_model)/sd(PA_DLPNO) pooled within element C, N, O, P, S (F1.10 A0 definition: b2 anions 1.80,
#            cations 2.41; the task calls it "var ratio", its quoted values are the sd ratio, both are printed),
#       (ii) M0 LOO-MAD (element constant, leave one species out; b2 anions 28.5, b2+CSR 33.7, cations 24.6 / 21.5),
#       (iii) span of err within element, (iv) series NH2- -> CH3NH- -> (CH3)2N- and OH- -> CH3O-.
#       Success (anions): M0 <= 0.85 x own-variant baseline AND sd ratio <= 1.3 AND |dPA_model(NH2- -> (CH3)2N-)| <= 40.
#   Controls: sqe kappa 0 == eeq (b2) on every single-fragment structure (12-digit energies of -dump_gradient);
#   FD gate of the fully assembled surface (-dump_gradient vs central differences) on 3 anions at the best kappa.
# kappa acts only on H, C, N, O, F, Cl (the six PARAMs rev_sqe_kappa_*; P, S, Br, I have kappa_Z = 0, so a P-H bond
# carries kappa/2 and P-P/S-S none) - a limit of the code, not of the plan.
# usage: systemd-run --user --scope -p MemoryMax=8G python3 f111_sqe_anions.py [--workers 4] [--skip-run]
import os, re, json, argparse, subprocess, shutil, tempfile
import numpy as np
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = os.path.abspath(f'{HERE}/../../../_q0_orca')
BIN = os.path.abspath(f'{HERE}/../../release_m/curcuma')
TMP = f'{HERE}/_tmp'
HK = 627.5094740631          # Eh -> kcal/mol (CODATA 2018, as units.h)
KAPPAS = [0.0, 0.05, 0.1, 0.2, 0.4, 0.8]
ELS_K = ['H', 'C', 'N', 'O', 'F', 'Cl']
VARIANTS = {'b2': [], 'b2_csr': ['-gfnff.rev_charge_state_ref', 'true']}
E_HDR = re.compile(r'#\s*energy\s*(-?\d+\.\d+)\s*Eh')


def cfg_args(var, model, kappa):
    a = ['-method', 'revgfnff', *VARIANTS[var]]
    if model == 'sqe':
        a += ['-gfnff.rev_charge_model', 'sqe']
        if kappa != 0.0:
            for e in ELS_K: a += [f'-gfnff.rev_sqe_kappa_{e}', repr(kappa)]
    return a


def geom(jid):
    return json.load(open(f'{Q0}/jobs/{jid}/result.json'))['geometry']


def write_xyz(p, g):
    open(p, 'w').write(f'{len(g)}\n\n' + ''.join(f'{a} {x:.10f} {y:.10f} {z:.10f}\n' for a, x, y, z in g))


def sp(g, charge, args):
    """One -sp in a fresh directory (no topo.json reuse); returns (E_Eh 12 digits, gradient rows Eh/A)."""
    d = tempfile.mkdtemp(prefix='f111_', dir=TMP)
    try:
        write_xyz(f'{d}/s.xyz', g)
        p = subprocess.run([BIN, '-sp', 's.xyz', *args, '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '1',
                            '-gradient', '-dump_gradient', 'g.grad'], cwd=d, capture_output=True, text=True, timeout=600)
        if p.returncode != 0 or not os.path.exists(f'{d}/g.grad'): return None, None
        e, rows = None, []
        for ln in open(f'{d}/g.grad'):
            m = E_HDR.search(ln)
            if m: e = float(m.group(1))
            if ln.startswith('#'): continue
            s = ln.split()
            if len(s) == 3: rows.append([float(x) for x in s])
        return e, rows
    finally:
        shutil.rmtree(d, ignore_errors=True)


def run_all(species, workers):
    todo = {}
    for s in species:
        todo[s['ion_job']] = s['charge']; todo.setdefault(s['neutral_job'], 0)
    cfgs = [(v, 'eeq', 0.0) for v in VARIANTS] + [(v, 'sqe', k) for v in VARIANTS for k in KAPPAS]
    jobs = [(c, j, q) for c in cfgs for j, q in sorted(todo.items())]
    G = {j: geom(j) for j in todo}
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda t: sp(G[t[1]], t[2], cfg_args(*t[0]))[0], jobs))
    E = {}
    for (c, j, q), e in zip(jobs, res): E.setdefault('|'.join(map(str, c)), {})[j] = e
    return E, len(todo)


def pa(s, E):
    ei, en = E.get(s['ion_job']), E.get(s['neutral_job'])
    if ei is None or en is None: return None
    return (en - ei) * HK if s['role'] == 'anion' else (en - ei) * HK  # anion: E(HA)-E(A-); cation: E(B)-E(BH+)


def m0_loo(g, y):
    r = np.full(len(y), np.nan)
    for G in np.unique(g):
        k = np.where(g == G)[0]
        if len(k) < 2: continue
        for i in k: r[i] = y[i] - (y[k].sum() - y[i]) / (len(k) - 1)
    return r


def metrics(species, P):
    out = {}
    for ro in ('anion', 'cation'):
        T = [s for s in species if s['role'] == ro]
        g = np.array([s['element'] for s in T]); pm = np.array([P[s['label']] for s in T]); pd = np.array([s['pa_dlpno'] for s in T])
        err = pm - pd; loo = m0_loo(g, err)
        ssm = ssd = 0.0; spans = {}
        for e in ('C', 'N', 'O', 'P', 'S'):
            k = g == e
            ssm += np.sum((pm[k] - pm[k].mean()) ** 2); ssd += np.sum((pd[k] - pd[k].mean()) ** 2)
            spans[e] = float(err[k].max() - err[k].min())
        out[ro] = {'n': len(T), 'n_loo': int(np.sum(~np.isnan(loo))), 'M0': float(np.nanmean(np.abs(loo))),
                   'sd_ratio': float(np.sqrt(ssm / ssd)), 'var_ratio': float(ssm / ssd), 'spans': spans,
                   'span_median': float(np.median(list(spans.values())))}
    L = {s['label']: s for s in species}
    d = lambda a, b, key: P[b] - P[a] if key == 'm' else L[b]['pa_dlpno'] - L[a]['pa_dlpno']
    out['series'] = {f'{a}->{b}': {'model': d(a, b, 'm'), 'dlpno': d(a, b, 'd')}
                     for a, b in (('NH2-', 'CH3NH-'), ('NH2-', '(CH3)2N-'), ('OH-', 'CH3O-'))}
    return out


def fd_gate(g, charge, args, h=5e-4):
    e0, ana = sp(g, charge, args)
    ana = np.array(ana); fd = np.zeros_like(ana)
    for i in range(len(g)):
        for c in range(3):
            ee = []
            for sgn in (1, -1):
                x = [list(a) for a in g]; x[i][c + 1] += sgn * h; ee.append(sp(x, charge, args)[0])
            fd[i, c] = (ee[0] - ee[1]) / (2 * h)
    return float(np.max(np.abs(fd - ana))), float(np.max(np.abs(ana)))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=4); ap.add_argument('--skip-run', action='store_true')
    a = ap.parse_args()
    os.makedirs(TMP, exist_ok=True)
    species = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    jf = f'{HERE}/f111_sqe_anions.json'
    md5 = subprocess.run(['md5sum', BIN], capture_output=True, text=True).stdout.split()[0]
    if a.skip_run:
        J = json.load(open(jf)); E = J['energies']; nstruct = J['n_structures']
    else:
        E, nstruct = run_all(species, a.workers)
    print(f'binary {BIN} md5 {md5}; {nstruct} unique structures x {len(E)} configurations; failed runs: '
          f'{sum(v is None for c in E.values() for v in c.values())}')
    # ---- control: sqe kappa 0 == eeq on single-fragment structures (all ions and neutrals here are single fragments)
    ctl = {}
    for v in VARIANTS:
        A, B = E[f'{v}|eeq|0.0'], E[f'{v}|sqe|0.0']
        dif = [abs(A[j] - B[j]) for j in A]
        ctl[v] = {'n': len(dif), 'max_abs_Eh': max(dif), 'n_identical': sum(x == 0.0 for x in dif)}
        print(f'control {v}: sqe(kappa 0) - eeq, n = {len(dif)}, max |dE| = {max(dif):.1e} Eh, bit-identical (12 digits) {ctl[v]["n_identical"]}')
    # ---- reproduction of f14
    rep = {v: max(abs(pa(s, E[f'{v}|eeq|0.0']) - s[f'pa_{v}']) for s in species) for v in VARIANTS}
    print(f'reproduction f14 PA (eeq): max |dPA| b2 {rep["b2"]:.1e}, b2_csr {rep["b2_csr"]:.1e} kcal/mol (n = {len(species)})')
    # ---- B1 table
    R = {}
    base = {}
    print('\nB1 | variant | kappa | role | n (LOO) | M0 LOO-MAD | /base | sd ratio (var) | span med (C,N,O,P,S) | N series NH2->CH3NH->Me2N | O series | pass')
    for v in VARIANTS:
        for model, k in [('eeq', 0.0)] + [('sqe', k) for k in KAPPAS[1:]]:
            key = f'{v}|{model}|{k}'
            P = {s['label']: pa(s, E[key]) for s in species}
            m = metrics(species, P); R[key] = m
            if model == 'eeq': base[v] = m
            for ro in ('anion', 'cation'):
                x = m[ro]; rr = x['M0'] / base[v][ro]['M0']
                sN1, sN2, sO = m['series']['NH2-->CH3NH-'], m['series']['NH2-->(CH3)2N-'], m['series']['OH-->CH3O-']
                ok = '' if ro == 'cation' else ('PASS' if (rr <= 0.85 and x['sd_ratio'] <= 1.3 and abs(sN2['model']) <= 40) else 'fail')
                if ro == 'anion': m['pass'] = ok == 'PASS'
                print(f"| {v} | {model} {k:g} | {ro} | {x['n']} ({x['n_loo']}) | {x['M0']:.1f} | {rr:.2f} | {x['sd_ratio']:.2f} ({x['var_ratio']:.2f}) | "
                      f"{x['span_median']:.0f} ({', '.join(f'{x['spans'][e]:.0f}' for e in 'CNOPS')}) | "
                      + (f"{sN1['model']:+.0f} / {sN2['model']:+.0f} (DLPNO {sN1['dlpno']:+.0f} / {sN2['dlpno']:+.0f}) | {sO['model']:+.0f} (DLPNO {sO['dlpno']:+.0f}) | {ok}"
                         if ro == 'anion' else '- | - | -'))
    passed = [k for k, m in R.items() if m.get('pass') and '|sqe|' in k]
    print(f'\nkappa values seen: {len(KAPPAS) - 1} (x 2 variants); configurations passing all three criteria: {passed or "none"}')
    # best kappa (lowest anion M0 among sqe runs, b2) for the FD gate - reported as "best of 5"
    best = min((k for k in KAPPAS[1:]), key=lambda k: R[f'b2|sqe|{k}']['anion']['M0'])
    print(f'best of 5 (b2, anion M0): kappa {best:g} -> M0 {R[f"b2|sqe|{best}"]["anion"]["M0"]:.1f}')
    fd = {}
    if not a.skip_run:
        L = {s['label']: s for s in species}
        for lab in ('CH3O-', '(CH3)2N-', 'CH3COO-'):
            s = L[lab]
            mx, gmax = fd_gate(geom(s['ion_job']), s['charge'], cfg_args('b2', 'sqe', best))
            fd[lab] = {'max_abs_dev_Eh_per_A': mx, 'max_abs_grad': gmax, 'kappa': best, 'h_A': 5e-4}
            print(f'FD gate {lab} (b2 sqe kappa {best:g}, h 5e-4 A): max |g - g_FD| = {mx:.1e} Eh/A (max |g| {gmax:.3f})')
    else:
        fd = json.load(open(jf)).get('fd_gate', {})
    json.dump({'meta': {'binary': BIN, 'md5': md5, 'kappas': KAPPAS, 'kappa_elements': ELS_K, 'hk': HK,
                        'criteria': 'anions: M0 <= 0.85 x own eeq baseline AND sd ratio <= 1.3 AND |dPA_model NH2- -> (CH3)2N-| <= 40'},
               'n_structures': nstruct, 'control_kappa0': ctl, 'reproduction_f14': rep, 'metrics': R, 'best_b2_kappa': best,
               'fd_gate': fd, 'energies': E}, open(jf, 'w'), indent=1)


main()
