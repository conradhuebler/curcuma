#!/usr/bin/env python3
# Claude Generated (Dec 12, 2026, RWP-Q F1.15 hold-out evaluation). Status: AI-generated (🤖), machine-run (⚙️), not reviewed.
# Evaluation EXACTLY after docs/REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md (criterion, formulas, rules unchanged). Inputs: ORCA results of
# _q0_orca (jobs H11_*/H11b_* r2SCAN-3c Opt+Freq, X_dlpno_H11* DLPNO-CCSD(T)/aug-cc-pVTZ), frozen values f115_substituent.json,
# model side recomputed here with /tmp/curcuma_frozen_f113 (md5 a8c2bedf...) on the r2SCAN-3c geometries.
# Decisions where the pre-registration is silent (also in the .out): see DECISIONS below.
# usage: python3 f115_holdout_eval.py [--workers 4]  -> f115_holdout_eval.json / .out (stdout)
import os, re, json, math, hashlib, argparse, subprocess, shutil
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca'
KCAL = 627.509474; KJ = 4.184; BOHR = 0.529177210903
# pieces of the pre-registered prediction script (identical code: d4_free_atom_alpha, epol, read_xyz, bonds, constants), loaded, not retyped
_src = open(f'{HERE}/f115_holdout_predict.py').read().split('def prep(')[0]
exec(compile(_src, 'f115_holdout_predict_head', 'exec'))   # defines BIN, MD5, REPO, ZNUM, RCOV, SPECIES, d4_free_atom_alpha, epol, read_xyz, bonds
OUT = f'{HERE}/f115_holdout_eval_runs'   # after the exec (the prediction head defines its own OUT)


def spearmanr(a, b):
    """Spearman rho with average ranks for ties (no scipy on this machine); returns (rho, None)."""
    def rk(v):
        v = np.asarray(v, float); o = np.argsort(v, kind='mergesort'); r = np.empty(len(v)); i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]: j += 1
            r[o[i:j + 1]] = 0.5 * (i + j) + 1; i = j + 1
        return r
    ra, rb = rk(a), rk(b)
    return float(np.corrcoef(ra, rb)[0, 1]), None


MEAN_TRAIN_NH = {'C': 1.0, 'N': 1.0, 'O': 0.857, 'P': 1.0, 'S': 0.8}   # pre-registration (d), criterion 2
DECISIONS = [
 'Decision 1: "evaluable" = anion and acid both: opt job ok, 0 imaginary modes (after re-optimisation H11b if one exists), DLPNO ok, connectivity of the r2SCAN-3c minimum equal to that of the xtb start (bond rule 1.25 x sum of covalent radii). A pair failing any of this is excluded and listed, never replaced.',
 'Decision 2: the pre-registration names three outcomes; applied as: carries = S1 meets 1-3; refuted = hold-out MAD ratio S1/S0 >= 1.12 (section e); every other result (ratio 0.85-1.12, or ratio <= 0.85 with 2 or 3 failing) = not carried, not decidable. n < 12: report only.',
 'Decision 3: slope bootstrap and ratio bootstrap resample species with replacement, 2000 draws, seed 20261212, percentile 2.5/97.5 %; draws with sum(x*x) = 0 are discarded and counted.',
 'Decision 4: Spearman uses average ranks for ties (own implementation, no scipy installed); within-element rho centres err and pred per element, elements with one species drop out; reported, not counted.',
 'Decision 5: criterion 2 slope has no intercept (s_h = sum(xy)/sum(xx)), y = err - c_Z(S0) as written; x uses n_heavy of the r2SCAN-3c anion.',
 'Decision 6: S5 prediction = c_Z + s n_heavy + beta dE_pol with dE_pol = E_pol(HA) - E_pol(A-) on the r2SCAN-3c geometries (same code as the prediction script); the S5 beta sign is as in the prediction script (v += beta*dE).']


def jobres(jid):
    p = f'{Q0}/jobs/{jid}/result.json'
    return json.load(open(p)) if os.path.exists(p) else None


def chosen(k, suf):
    """H11b (re-optimisation) takes the place of H11 where it exists (ok or not: a failed re-optimisation excludes the species)."""
    b = f'H11b_{k}_{suf}'
    return b if jobres(b) is not None else f'H11_{k}_{suf}'


def model_run(tag, geo, charge):
    d = f'{OUT}/{tag}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(d)
    open(f'{d}/s.xyz', 'w').write(f'{len(geo)}\n{tag} r2SCAN-3c\n' + ''.join(f'{g[0]} {g[1]:.10f} {g[2]:.10f} {g[3]:.10f}\n' for g in geo))
    with open(f'{d}/out.log', 'w') as fo:
        rc = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '1',
                             '-gfnff.dump_charges', 'true'], cwd=d, stdout=fo, stderr=subprocess.STDOUT, timeout=900).returncode
    return rc


def read_sp(tag):
    d = f'{OUT}/{tag}'; s = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{d}/out.log').read())
    E = float(re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s).group(1))
    el, R = read_xyz(f'{d}/s.xyz'); dump = json.load(open(f'{d}/charges_dump_N{len(el)}.json'))
    assert [a['Z'] for a in dump['atoms']] == [ZNUM[e] for e in el]
    return E, el, R, np.array([a['q_phase2'] for a in dump['atoms']])


def mad(v): return float(np.mean(np.abs(v)))


def slope(x, y):
    sx = float(np.sum(x * x)); return float(np.sum(x * y) / sx) if sx > 0 else float('nan')


def within_rho(el, p, e):
    pc, ec = [], []
    for z in sorted(set(el)):
        ix = [i for i, a in enumerate(el) if a == z]
        if len(ix) < 2: continue
        pc += list(np.array(p)[ix] - np.mean(np.array(p)[ix])); ec += list(np.array(e)[ix] - np.mean(np.array(e)[ix]))
    if len(pc) < 3 or np.std(pc) == 0 or np.std(ec) == 0: return float('nan')
    return float(spearmanr(pc, ec)[0])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=4); a = ap.parse_args()
    md5 = hashlib.md5(open(BIN, 'rb').read()).hexdigest(); assert md5 == MD5, md5
    fr = json.load(open(f'{HERE}/f115_substituent.json'))['frozen_b2_anions']; AL = d4_free_atom_alpha()
    os.makedirs(OUT, exist_ok=True)
    recs, todo = [], []
    for lab, e, sa, sn, site, nh_exp, why in SPECIES:
        k = re.sub(r'[^A-Za-z0-9]+', '_', lab).strip('_'); rec = {'label': lab, 'element': e, 'site': site, 'n_heavy_expected': nh_exp, 'excluded': None}
        for role, suf in (('A', 'A'), ('HA', 'HA')):
            jid = chosen(k, suf); r = jobres(jid); x = jobres(f'X_dlpno_{jid}'); rec[f'job_{role}'] = jid
            if r is None or not r.get('ok'): rec['excluded'] = rec['excluded'] or f'{jid}: opt/freq not ok or not run'; continue
            if r.get('n_imag') not in (0,): rec['excluded'] = rec['excluded'] or f'{jid}: n_imag = {r.get("n_imag")} after final optimisation'; continue
            if x is None or not x.get('ok'): rec['excluded'] = rec['excluded'] or f'X_dlpno_{jid}: DLPNO not ok or not run'; continue
            rec[f'E_dlpno_{role}'] = x['energy_eh']; rec[f'E_r2scan_{role}'] = r['energy_eh']; rec[f'geo_{role}'] = r['geometry']; rec[f'reopt_{role}'] = jid.startswith('H11b')
            st = open(f'{HERE}/f115_holdout/{k}_{suf}/sp/s.xyz').read().split('\n'); n = int(st[0])
            e0 = [l.split()[0] for l in st[2:2 + n]]; R0 = np.array([[float(v) for v in l.split()[1:4]] for l in st[2:2 + n]])
            e1 = [g[0] for g in r['geometry']]; R1 = np.array([g[1:] for g in r['geometry']])
            rec[f'conn_{role}'] = (e0 == e1 and bonds(e0, R0) == bonds(e1, R1))
            if not rec[f'conn_{role}']: rec['excluded'] = rec['excluded'] or f'{jid}: connectivity changed against the xtb start'
        rec['key'] = k; recs.append(rec)
        if rec['excluded'] is None: todo += [(f'{k}_A', rec['geo_A'], -1), (f'{k}_HA', rec['geo_HA'], 0)]
    with ThreadPoolExecutor(a.workers) as ex: rcs = list(ex.map(lambda t: model_run(*t), todo))
    assert all(rc == 0 for rc in rcs), rcs
    ev = []
    for rec in recs:
        if rec['excluded']: continue
        k = rec['key']; e = rec['element']
        EA, elA, RA, qA = read_sp(f'{k}_A'); EH, elH, RH, qH = read_sp(f'{k}_HA')
        nh = sum(1 for i, j in bonds(elA, RA) if rec['site'] in (i, j) and elA[j if i == rec['site'] else i] != 'H')
        dE = (epol(elH, RH / BOHR, qH, AL) - epol(elA, RA / BOHR, qA, AL)) * KCAL
        pa_m = (EH - EA) * KCAL; pa_d = (rec['E_dlpno_HA'] - rec['E_dlpno_A']) * KCAL; err = pa_m - pa_d
        pred = {}
        for m in ('S0', 'S1', 'S2', 'S5'):
            c = fr[m]['c_Z_kcal'][e]; cf = fr[m]['coef']; s = cf.get(e, 0.0) if m == 'S2' else cf.get('s', 0.0)
            pred[m] = c + s * nh + (cf['beta'] * dE if m == 'S5' else 0.0)
        rec.update(n_heavy=nh, dE_pol=dE, pa_model=pa_m, pa_dlpno=pa_d, err=err, pred=pred, pa_r2scan=(rec['E_r2scan_HA'] - rec['E_r2scan_A']) * KCAL,
                   n_heavy_changed=(nh != rec['n_heavy_expected']))
        for key in ('geo_A', 'geo_HA'): rec.pop(key, None)
        ev.append(rec)
    n = len(ev); res = {'binary': BIN, 'md5': md5, 'n_total': len(recs), 'n_evaluable': n, 'decisions': DECISIONS,
                        'excluded': [{'label': r['label'], 'why': r['excluded']} for r in recs if r['excluded']], 'species': recs}
    out = []; P = out.append
    P(f'F1.15 hold-out evaluation: n = {n} evaluable of {len(recs)}; binary md5 {md5}')
    for r in res['excluded']: P(f'  EXCLUDED {r["label"]}: {r["why"]}')
    if n:
        err = np.array([r['err'] for r in ev]); els = [r['element'] for r in ev]; nhv = np.array([r['n_heavy'] for r in ev])
        P('| species | el | n_heavy (reg.) | reopt A/HA | PA_model | PA_DLPNO | err | S0 | S1 | S2 | S5 | dE_pol (kcal/mol) |')
        for r in ev:
            P(f"| {r['label']} | {r['element']} | {r['n_heavy']} ({r['n_heavy_expected']}) | {r['reopt_A']}/{r['reopt_HA']} | {r['pa_model']:.1f} | {r['pa_dlpno']:.1f} | {r['err']:.1f} | "
              f"{r['pred']['S0']:.1f} | {r['pred']['S1']:.1f} | {r['pred']['S2']:.1f} | {r['pred']['S5']:.1f} | {r['dE_pol']:+.2f} |")
        stat = {}
        for m in ('S0', 'S1', 'S2', 'S5'):
            p = np.array([r['pred'][m] for r in ev]); stat[m] = {'mad': mad(err - p), 'bias': float(np.mean(err - p))}
        for m in ('S1', 'S2', 'S5'): stat[m]['ratio_to_S0'] = stat[m]['mad'] / stat['S0']['mad']
        rng = np.random.default_rng(20261212); B = 2000; sh = []; rb = {m: [] for m in ('S1', 'S2', 'S5')}; disc = 0
        x = np.array([r['n_heavy'] - MEAN_TRAIN_NH[r['element']] for r in ev]); y = err - np.array([r['pred']['S0'] for r in ev])
        s_h = slope(x, y)
        for _ in range(B):
            ix = rng.integers(0, n, n)
            v = slope(x[ix], y[ix])
            if math.isnan(v): disc += 1
            else: sh.append(v)
            m0 = mad(err[ix] - np.array([ev[i]['pred']['S0'] for i in ix]))
            for m in rb: rb[m].append(mad(err[ix] - np.array([ev[i]['pred'][m] for i in ix])) / m0)
        ci = [float(np.percentile(sh, 2.5)), float(np.percentile(sh, 97.5))]
        for m in rb: stat[m]['ratio_ci95'] = [float(np.percentile(rb[m], 2.5)), float(np.percentile(rb[m], 97.5))]
        for m in ('S1', 'S2', 'S5'):
            p = [r['pred'][m] for r in ev]; stat[m]['spearman'] = float(spearmanr(p, err)[0]); stat[m]['spearman_within_element'] = within_rho(els, p, err)
        extrap = [i for i, r in enumerate(ev) if r['element'] == 'C']; rest = [i for i in range(n) if i not in extrap]
        sub = {nm: {m: mad(err[ix] - np.array([ev[i]['pred'][m] for i in ix])) for m in ('S0', 'S1', 'S2', 'S5')} for nm, ix in (('carbanions n_heavy 3', extrap), ('others', rest)) if ix}
        for nm, ix in (('carbanions n_heavy 3', extrap), ('others', rest)):
            if ix: sub[nm]['n'] = len(ix)
        c1 = stat['S1']['ratio_to_S0'] <= 0.85; c2 = s_h > 0; c3 = stat['S1']['spearman'] >= 0.5
        if n < 12: verdict = f'no verdict (n = {n} < 12), report only'
        elif c1 and c2 and c3: verdict = 'substituent term CARRIES (S1 meets 1-3)'
        elif stat['S1']['ratio_to_S0'] >= 1.12: verdict = 'substituent term REFUTED (ratio S1/S0 >= 1.12)'
        else: verdict = 'NOT CARRIED, NOT DECIDABLE (not all of 1-3 met, ratio below 1.12)'
        c1b = stat['S2']['ratio_to_S0'] <= 0.85 and stat['S2']['spearman'] >= 0.5 and c2
        res.update(stats=stat, subsets=sub, slope_hold_out=s_h, slope_ci95=ci, slope_boot_discarded=disc, criteria_S1={'1_ratio_le_0.85': bool(c1), '2_slope_positive': bool(c2), '3_spearman_ge_0.5': bool(c3)},
                   S2_meets_1_to_3_as_secondary=bool(c1b), verdict=verdict, units='kcal/mol; kJ/mol = x 4.184')
        P(''); P('| model | MAD kcal | MAD kJ | ratio to S0 | ratio 95% | bias kcal | Spearman | within-element |')
        for m in ('S0', 'S1', 'S2', 'S5'):
            s = stat[m]; P(f"| {m} | {s['mad']:.1f} | {s['mad'] * KJ:.1f} | {s.get('ratio_to_S0', 1.0):.3f} | {s.get('ratio_ci95', '-')} | {s['bias']:+.1f} | {s.get('spearman', '-')} | {s.get('spearman_within_element', '-')} |")
        P(f'hold-out slope s_h (x = n_heavy - training mean, y = err - c_Z(S0)): {s_h:+.2f} kcal/mol per heavy neighbour; bootstrap 95 % [{ci[0]:+.2f}, {ci[1]:+.2f}] (2000 draws, {disc} discarded); training s = +28.97')
        P('subsets (MAD kcal/mol): ' + json.dumps(sub)); P(f'S1 criteria: 1 ratio<=0.85 {c1}; 2 slope>0 {c2}; 3 rho>=0.5 {c3}; S2 as secondary meets 1-3: {c1b}')
        P('VERDICT: ' + verdict)
    P(''); [P(d) for d in DECISIONS]
    json.dump(res, open(f'{HERE}/f115_holdout_eval.json', 'w'), indent=1); print('\n'.join(out))


main()
