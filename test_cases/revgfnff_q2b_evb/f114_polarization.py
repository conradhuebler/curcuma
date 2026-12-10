#!/usr/bin/env python3
# Claude Generated (Dec 11, 2026, RWP-Q F1.14). Offline test of hypothesis D (operator request after the Fable review ESP, item 4):
# induced atomic dipoles in the field of the model point charges supply the missing substituent effect of the PA error.
# Status: AI-generated (🤖), machine-run (⚙️), not reviewed. No curcuma run: geometries and b2 Phase-2 charges of both sides come from
# the F1.10 stage-A' single points (f110_sp/<job>/, release_m md5 a8c2bedf = /tmp/curcuma_frozen_f113), MK6 charges of the ions from f18.
# Model (no fitted parameter, fixed before the run):
#   alpha_i  = static D4 reference polarizability of the FREE NEUTRAL ATOM (dftd4 reference 1: refcovcn 0, hcount 0, refq 0),
#              alphaiw(iw = 0) parsed from src/core/energy_calculators/dispersion/d4_alphaiw_data.cpp (port of dftd4param.f90), bohr^3.
#   Thole    = exponential (AMOEBA) form, u = r / (alpha_i alpha_j)^(1/6), lambda3 = 1 - exp(-a u^3),
#              lambda5 = 1 - (1 + a u^3) exp(-a u^3), a = 0.39 (Thole, Chem. Phys. 59, 341 (1981); Ren & Ponder, J. Phys. Chem. B 107,
#              5933 (2003)); applied to the charge field (lambda3) and to the dipole tensor (lambda3, lambda5); no exclusions.
#   mu = alpha (E^q + T mu)  ->  (alpha^-1 - T) mu = E^q (direct solve), E_pol = -1/2 sum_i mu_i . E_i^q (Eh, atomic units).
#   anion pair:  PA_corr = PA_f14 + [E_pol(HA) - E_pol(A-)];  cation pair: PA_corr = PA_f14 + [E_pol(B) - E_pol(BH+)]
#   (f14 convention: anion PA = E(HA) - E(A-) = minus the conventional PA; derivation and toy check in the output).
# usage: systemd-run --user --scope -p MemoryMax=8G python3 f114_polarization.py [--perm 20000] [--boot 2000]
import os, re, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(f'{HERE}/../..')
SP = f'{HERE}/f110_sp'
KCAL = 627.509474; BOHR = 0.529177210903
ZNUM = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'P': 15, 'S': 16, 'Cl': 17, 'Br': 35, 'I': 53}
A_THOLE = 0.39
VARS = ('b2', 'b2_csr'); CSETS = ('q2', 'mk6'); ALPHA = 0.05 / 4
SERIES = {'N': ['NH2-', 'CH3NH-', '(CH3)2N-'], 'O': ['OH-', 'CH3O-', 'CH3COO-']}


def d4_free_atom_alpha():
    s = open(f'{REPO}/src/core/energy_calculators/dispersion/d4_alphaiw_data.cpp').read()
    t = open(f'{REPO}/src/core/energy_calculators/dispersion/d4_reference_data_fixed.cpp').read()
    def tab(name):
        b = t.split(f'std::vector<std::vector<double>> {name} = {{')[1].split('};')[0]
        return [[float(x) for x in r.split(',') if x.strip()] for r in re.findall(r'\{([^{}]*)\}', b)]
    refq, refh, refcov = tab('d4_refq'), tab('d4_refh'), tab('d4_refcovcn')
    al = {}
    for el, z in ZNUM.items():
        m = re.search(rf'd4_alphaiw_data\[{z - 1}\]\[0\] = \{{([^}}]*)\}}', s)
        assert refq[z - 1][0] == 0 and refh[z - 1][0] == 0 and refcov[z - 1][0] == 0, el   # reference 1 = free neutral atom
        al[el] = float(m.group(1).split(',')[0])
    return al


def read_struct(job):
    L = open(f'{SP}/{job}/s.xyz').read().split('\n'); n = int(L[0])
    el = [l.split()[0] for l in L[2:2 + n]]; R = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]) / BOHR
    dump = json.load(open(f'{SP}/{job}/charges_dump_N{n}.json'))
    assert [a['Z'] for a in dump['atoms']] == [ZNUM[e] for e in el]
    return el, R, np.array([a['q_phase2'] for a in dump['atoms']])


def epol(el, R, q, AL, a=A_THOLE, details=False):
    """Thole-damped induced dipoles in the field of point charges q; returns E_pol (Eh) and min eigenvalue of the response matrix."""
    n = len(el)
    if n == 1: return (0.0, np.inf) if not details else (0.0, np.inf, np.zeros((1, 3)))
    al = np.array([AL[e] for e in el]); E = np.zeros((n, 3)); M = np.zeros((3 * n, 3 * n))
    for i in range(n): M[3 * i:3 * i + 3, 3 * i:3 * i + 3] = np.eye(3) / al[i]
    for i in range(n):
        for j in range(n):
            if i == j: continue
            r = R[i] - R[j]; d = np.linalg.norm(r); u3 = a * (d / (al[i] * al[j]) ** (1 / 6)) ** 3; ex = np.exp(-u3)
            l3 = 1 - ex; l5 = 1 - (1 + u3) * ex
            E[i] += q[j] * l3 * r / d ** 3
            M[3 * i:3 * i + 3, 3 * j:3 * j + 3] = -(3 * l5 * np.outer(r, r) / d ** 5 - l3 * np.eye(3) / d ** 3)
    mu = np.linalg.solve(M, E.ravel()); ep = -0.5 * mu @ E.ravel()
    lmin = float(np.linalg.eigvalsh(M).min())
    return (float(ep), lmin) if not details else (float(ep), lmin, mu.reshape(n, 3))


def m0_loo(g, Y):
    """Element constant, leave-one-species-out; Y: (P, n). Returns residuals (P, n), NaN = singletons."""
    res = np.full(Y.shape, np.nan)
    for G in np.unique(g):
        k = np.where(g == G)[0]
        if len(k) < 2: continue
        S = Y[:, k].sum(1, keepdims=True); res[:, k] = Y[:, k] - (S - Y[:, k]) / (len(k) - 1)
    return res


def pooled_ss(g, v, els):
    return sum(((v[g == e] - v[g == e].mean()) ** 2).sum() for e in els)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--perm', type=int, default=20000); ap.add_argument('--boot', type=int, default=2000)
    a = ap.parse_args()
    AL = d4_free_atom_alpha()
    f14 = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    f15 = json.load(open(f'{HERE}/f15_descriptors.json'))
    f18 = {s['label']: s for s in json.load(open(f'{HERE}/f18_ref_charges2.json'))['species']}
    out = {'alpha_bohr3': AL, 'thole_a': A_THOLE, 'decisions': [], 'species': []}
    print('alpha (D4 free atom, bohr^3): ' + ', '.join(f'{k} {v:.2f}' for k, v in AL.items()))

    # ---- toy sign check: point charge -1 next to one polarizable C atom; neutral partner = no charge
    ep_toy, _, mu_toy = epol(['C', 'H'], np.array([[0, 0, 0], [0, 0, 4.0]]), np.array([0.0, -1.0]), AL, details=True)
    print(f'toy: q=-1 at 4 bohr from C: E_pol = {ep_toy * KCAL:.2f} kcal/mol (< 0 = stabilisation of the charged side), mu_C,z = {mu_toy[0, 2]:+.3f} '
          f'(points to -z, i.e. away from the negative charge: correct); neutral side E_pol = 0 -> dE_pol = 0 - E_pol(A-) > 0 -> f14 PA rises '
          f'= conventional PA falls (anion made less basic). Analytic undamped -alpha/2 /r^4 = {-0.5 * AL["C"] / 4 ** 4 * KCAL:.2f}')
    out['toy'] = {'epol_kcal': ep_toy * KCAL, 'undamped_kcal': -0.5 * AL['C'] / 4 ** 4 * KCAL}

    lmins = []; nq_dev = 0
    for s in f14:
        lab = s['label']
        eli, Ri, qi = read_struct(s['ion_job']); eln, Rn, qn = read_struct(s['neutral_job'])
        assert np.max(np.abs(qi - np.array(f15[lab]['q2']))) < 1e-6, lab
        assert abs(qi.sum() - s['charge']) < 1e-6 and abs(qn.sum()) < 1e-6
        mk = np.array(f18[lab]['levels']['PBE0/def2-TZVPD']['schemes']['mk6']['q'])
        assert len(mk) == len(eli) and abs(mk.sum() - s['charge']) < 1e-4, lab
        ei_q2, l1 = epol(eli, Ri, qi, AL); ei_mk, l2 = epol(eli, Ri, mk, AL); en_q2, l3 = epol(eln, Rn, qn, AL)
        lmins += [l1, l2, l3]
        t = {'label': lab, 'el': s['element'], 'role': s['role'], 'n_atoms': len(eli),
             'epol_ion_q2': ei_q2 * KCAL, 'epol_ion_mk6': ei_mk * KCAL, 'epol_neutral_q2': en_q2 * KCAL,
             'pa': {'b2': s['pa_b2'], 'b2_csr': s['pa_b2_csr'], 'dlpno': s['pa_dlpno']}, 'err': {v: s[f'err_{v}'] for v in VARS}}
        t['dE'] = {'q2': t['epol_neutral_q2'] - t['epol_ion_q2'], 'mk6': t['epol_neutral_q2'] - t['epol_ion_mk6']}
        out['species'].append(t)
    out['decisions'].append('mk6 charges exist only for the 64 ions (f18); the neutral side of the mk6 set uses the curcuma q2 charges (decided after seeing '
                            'the f18 layout, before any result)')
    out['decisions'].append('CSR is an energy offset (rev_charge_state_ref, constant per topology): the b2 q2 charges serve both error variants')
    print(f'min eigenvalue of (alpha^-1 - T) over 192 solves: {min(lmins):.3f} (> 0: no polarisation catastrophe)')
    D = out['species']

    # ---- D4 order of magnitude: span of dE_pol vs span of err within element
    print('\nD4 spans within element (kcal/mol): err b2 | dE_pol q2 | dE_pol mk6 | r(dE_q2, err b2) | median |E_pol| ion / neutral (q2)')
    print('| role | el | n | span err b2 | span dE q2 | span dE mk6 | r(dE q2, err) | r(dE mk6, err) | med E_pol ion | med E_pol neutral |')
    out['D4'] = []
    for ro in ('anion', 'cation'):
        for e in ('C', 'N', 'O', 'P', 'S'):
            T = [t for t in D if t['role'] == ro and t['el'] == e]
            er = np.array([t['err']['b2'] for t in T]); d2 = np.array([t['dE']['q2'] for t in T]); dm = np.array([t['dE']['mk6'] for t in T])
            row = {'role': ro, 'el': e, 'n': len(T), 'span_err': float(np.ptp(er)), 'span_dE_q2': float(np.ptp(d2)), 'span_dE_mk6': float(np.ptp(dm)),
                   'r_q2': float(np.corrcoef(d2, er)[0, 1]), 'r_mk6': float(np.corrcoef(dm, er)[0, 1]),
                   'med_ion': float(np.median([t['epol_ion_q2'] for t in T])), 'med_neu': float(np.median([t['epol_neutral_q2'] for t in T]))}
            out['D4'].append(row)
            print(f"| {ro} | {e} | {len(T)} | {row['span_err']:.0f} | {row['span_dE_q2']:.1f} | {row['span_dE_mk6']:.1f} | {row['r_q2']:+.2f} | "
                  f"{row['r_mk6']:+.2f} | {row['med_ion']:.1f} | {row['med_neu']:.2f} |")

    # ---- D3 counted tests and cation reports
    print('\nD3 (b fixed at 1; LOO within element; permutation of dE_pol within element)')
    print('| role | charges | variant | n (LOO) | M0 base | M0 corr | ratio | sd ratio base -> corr | p | pass (anions counted) |')
    out['D3'] = []
    for ro in ('anion', 'cation'):
        T = [t for t in D if t['role'] == ro]; els = sorted({t['el'] for t in T}); g = np.array([els.index(t['el']) for t in T])
        main5 = [els.index(e) for e in ('C', 'N', 'O', 'P', 'S')]
        for cs in CSETS:
            dE = np.array([t['dE'][cs] for t in T])
            for v in VARS:
                y = np.array([t['err'][v] for t in T]); pm = np.array([t['pa'][v] for t in T]); pd = np.array([t['pa']['dlpno'] for t in T])
                m0b = float(np.nanmean(np.abs(m0_loo(g, y[None]))))
                rng = np.random.default_rng(20261211)
                Xp = np.empty((a.perm + 1, len(T))); Xp[0] = dE
                idx = [np.where(g == G)[0] for G in np.unique(g)]
                for p in range(1, a.perm + 1):
                    for k in idx: Xp[p, k] = dE[rng.permutation(k)]
                mads = np.nanmean(np.abs(m0_loo(g, y[None] + Xp)), 1)
                pval = float((1 + np.sum(mads[1:] <= mads[0])) / (a.perm + 1))
                ssd = pooled_ss(g, pd, main5)
                sdb = float(np.sqrt(pooled_ss(g, pm, main5) / ssd)); sdc = float(np.sqrt(pooled_ss(g, pm + dE, main5) / ssd))
                n_loo = int(np.sum(~np.isnan(m0_loo(g, y[None])[0])))
                ok = mads[0] <= 0.85 * m0b and sdc <= 1.3 and pval < ALPHA
                row = {'role': ro, 'charges': cs, 'variant': v, 'n': len(T), 'n_loo': n_loo, 'M0_base': m0b, 'M0_corr': float(mads[0]),
                       'ratio': float(mads[0] / m0b), 'sd_base': sdb, 'sd_corr': sdc, 'p': pval, 'pass': bool(ok) if ro == 'anion' else None}
                out['D3'].append(row)
                print(f"| {ro} | {cs} | {v} | {len(T)} ({n_loo}) | {m0b:.1f} | {mads[0]:.1f} | {mads[0] / m0b:.2f} | {sdb:.2f} -> {sdc:.2f} | {pval:.3f} | "
                      f"{('yes' if ok else 'no') if ro == 'anion' else 'not counted'} |")

    # ---- series
    print('\nSeries, change relative to the first member (f14 convention, kcal/mol): model b2 | model b2 + dE_pol(q2) | + dE_pol(mk6) | DLPNO')
    out['series'] = {}
    lab = {t['label']: t for t in D}
    for k, S in SERIES.items():
        b = lab[S[0]]; rows = []
        for x in S[1:]:
            t = lab[x]
            r = {'to': x, 'model': t['pa']['b2'] - b['pa']['b2'], 'corr_q2': t['pa']['b2'] + t['dE']['q2'] - b['pa']['b2'] - b['dE']['q2'],
                 'corr_mk6': t['pa']['b2'] + t['dE']['mk6'] - b['pa']['b2'] - b['dE']['mk6'], 'dlpno': t['pa']['dlpno'] - b['pa']['dlpno']}
            rows.append(r)
            print(f"  {S[0]} -> {x} (n = 1 pair): {r['model']:+.1f} | {r['corr_q2']:+.1f} | {r['corr_mk6']:+.1f} | {r['dlpno']:+.1f}")
        out['series'][k] = rows

    # ---- post hoc: fitted slope b (err_corr = err + b dE), bootstrap within element
    print('\nPost hoc (not counted): fitted b in err + b dE_pol (within element, in-sample), bootstrap 95 % within element; b = +1 expected if D held')
    out['posthoc_b'] = []
    for ro in ('anion', 'cation'):
        T = [t for t in D if t['role'] == ro and t['el'] in ('C', 'N', 'O', 'P', 'S')]; els = sorted({t['el'] for t in T})
        g = np.array([els.index(t['el']) for t in T])
        for cs in CSETS:
            for v in VARS:
                y = np.array([t['err'][v] for t in T]); x = np.array([t['dE'][cs] for t in T])
                def fit(ii):
                    gg, xx, yy = g[ii], x[ii], y[ii]; xc = xx.copy(); yc = yy.copy()
                    for G in np.unique(gg): m = gg == G; xc[m] -= xx[m].mean(); yc[m] -= yy[m].mean()
                    return -float(xc @ yc / (xc @ xc))
                b0 = fit(np.arange(len(T))); rng = np.random.default_rng(7); bs = []
                idx = [np.where(g == G)[0] for G in np.unique(g)]
                for _ in range(a.boot): bs.append(fit(np.concatenate([rng.choice(k, len(k)) for k in idx])))
                lo, hi = np.percentile(bs, [2.5, 97.5])
                out['posthoc_b'].append({'role': ro, 'charges': cs, 'variant': v, 'n': len(T), 'b': b0, 'ci': [float(lo), float(hi)]})
                print(f'  {ro} {cs} {v} (n = {len(T)}): b = {b0:+.2f} [{lo:+.2f}, {hi:+.2f}]')
    json.dump(out, open(f'{HERE}/f114_polarization.json', 'w'), indent=1)


main()
