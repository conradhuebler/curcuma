#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q F1.17 hold-out 2 evaluation). Status: AI-generated (🤖), machine-run (⚙️), not reviewed.
# Evaluation EXACTLY after docs/REV_GFNFF_F117_HOLDOUT2_PREREG_2026-12-13.md (criteria A and B, decisions 1-7, reading table (f)).
# Inputs: ORCA results of _q0_orca (jobs H12_*/H12b_* r2SCAN-3c Opt+Freq, X_dlpno_H12* DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO); frozen values
# recomputed by f117_holdout2_predict.frozen_models (not retyped; checked against the table of the pre-registration below);
# criteria, criterion_B, perm_matrix, strat_boot_within, ranks/spearman imported from f117_holdout2_predict.py. Model side recomputed here
# with /tmp/curcuma_frozen_f113 (md5 a8c2bedf...) on the r2SCAN-3c geometries. Nothing refitted.
# Decisions where the pre-registration is silent: DECISIONS_EXTRA below (also in the .out).
# usage: python3 f117_holdout2_eval.py [--workers 4] > f117_holdout2_eval.out   (also writes f117_holdout2_eval.json)
import os, re, json, math, hashlib, argparse, subprocess, shutil, importlib.util
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca'
_spec = importlib.util.spec_from_file_location('f117p', f'{HERE}/f117_holdout2_predict.py'); P_ = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(P_)
KCAL, KJ, SEED = P_.KCAL, P_.KJ, P_.SEED
RUNS = f'{HERE}/f117_holdout2_eval_runs'
FLUORO = ['CF3CH2S-', 'CHF2CH2O-', 'CF3CH2NH-', 'CH2FCH2O-']; SILYL = ['(CH3)3SiO-', 'H3SiPH-', 'H3SiNH-']
# frozen table of the pre-registration (b): s, c_N, c_O, c_P, c_S for the check
PREREG = {'S0_49': (0, 1005.01, 995.89, 961.61, 957.72), 'S1_49': (32.181, 968.80, 966.93, 925.40, 929.56),
          'S0_35': (0, 998.78, 988.91, 956.93, 959.28), 'S1_35': (28.967, 969.82, 964.08, 927.96, 936.11),
          'S1_45': (28.850, 972.55, 969.93, 929.15, 932.47)}
DECISIONS_EXTRA = [
 'Extra 1 (silent in the pre-registration): S1_45 is reported against S0_45 (its own set-45 constants, slope 0) with the same counted-criterion code; the criterion-2 centring uses the set-45 means of n_heavy; reported only, never counted.',
 'Extra 2: the pre-registered "S1_35 against S0_35" control uses the set-35 means of n_heavy (table (b)) in criterion 2, as stated in (d).',
 'Extra 3: criterion B drops an element that has fewer than 2 species or only one n_heavy level among the evaluable species (perm_matrix gives it zero weight); with no element left B is not evaluable.',
 'Extra 4: pattern rule 7 counts only evaluable species: "3 of the 4 fluoro" and "all 3 silyl" are thresholds on the species of that subset that exist; an excluded fluoro species can make the fluoro rule unreachable (reported).',
 'Extra 5: bootstrap of the MAD ratio and of s_h resamples species jointly (one index vector per draw); the s_w interval is the stratified bootstrap (strat_boot_within) over (element, n_heavy) cells of N and P, same seed stream.',
 'Extra 6: the reading-table row is chosen by the rule printed at the end; where no row covers the combination, the line says so.']


def jobres(jid):
    p = f'{Q0}/jobs/{jid}/result.json'
    return json.load(open(p)) if os.path.exists(p) else None


def chosen(k, suf):
    b = f'H12b_{k}_{suf}'
    return b if jobres(b) is not None else f'H12_{k}_{suf}'


def model_run(tag, geo, charge):
    d = f'{RUNS}/{tag}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(d)
    open(f'{d}/s.xyz', 'w').write(f'{len(geo)}\n{tag} r2SCAN-3c\n' + ''.join(f'{g[0]} {g[1]:.10f} {g[2]:.10f} {g[3]:.10f}\n' for g in geo))
    with open(f'{d}/out.log', 'w') as fo:
        return subprocess.run([P_.BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '1'],
                              cwd=d, stdout=fo, stderr=subprocess.STDOUT, timeout=900).returncode


def read_E(tag):
    s = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{RUNS}/{tag}/out.log').read())
    return float(re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s).group(1))


def mad(v): return float(np.mean(np.abs(v)))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=4); a = ap.parse_args()
    md5 = hashlib.md5(open(P_.BIN, 'rb').read()).hexdigest(); assert md5 == P_.MD5, md5
    D = P_.training_49(); M = P_.frozen_models(D)
    for k, v in PREREG.items():   # frozen-value check against the pre-registration table (rounded there)
        m = M[k]; got = (m['s'], m['c_Z']['N'], m['c_Z']['O'], m['c_Z']['P'], m['c_Z']['S'])
        assert all(abs(g - w) < 0.006 for g, w in zip(got, v)), (k, got, v)
    os.makedirs(RUNS, exist_ok=True)
    recs, todo = [], []
    for i, (lab, e, sa, sn, site, nh_reg, tags, why) in enumerate(P_.SPECIES[:P_.N_CHOSEN], 1):
        k = P_.key(lab); rec = {'idx': i, 'label': lab, 'element': e, 'site': site, 'n_heavy_registered': nh_reg, 'tags': tags, 'excluded': None, 'key': k}
        for role in ('A', 'HA'):
            jid = chosen(k, role); r = jobres(jid); x = jobres(f'X_dlpno_{jid}'); rec[f'job_{role}'] = jid
            if r is None or not r.get('ok'): rec['excluded'] = rec['excluded'] or f'{jid}: opt/freq not ok or not run'; continue
            if r.get('n_imag') not in (0,): rec['excluded'] = rec['excluded'] or f'{jid}: n_imag = {r.get("n_imag")} after the final optimisation'; continue
            if x is None or not x.get('ok'): rec['excluded'] = rec['excluded'] or f'X_dlpno_{jid}: DLPNO not ok or not run'; continue
            rec[f'E_dlpno_{role}'] = x['energy_eh']; rec[f'E_r2scan_{role}'] = r['energy_eh']; rec[f'geo_{role}'] = r['geometry']; rec[f'reopt_{role}'] = jid.startswith('H12b')
            e0, R0 = P_.read_xyz(f'{P_.OUT}/{k}_{role}/sp/s.xyz'); e1 = [g[0] for g in r['geometry']]; R1 = np.array([g[1:] for g in r['geometry']])
            rec[f'conn_{role}'] = bool(e0 == e1 and P_.bonds(e0, R0) == P_.bonds(e1, R1))
            if not rec[f'conn_{role}']: rec['excluded'] = rec['excluded'] or f'{jid}: connectivity changed against the xtb start (1.25 x covalent radii)'
        recs.append(rec)
        if rec['excluded'] is None: todo += [(f'{k}_A', rec['geo_A'], -1), (f'{k}_HA', rec['geo_HA'], 0)]
    with ThreadPoolExecutor(a.workers) as ex: rcs = list(ex.map(lambda t: model_run(*t), todo))
    assert all(rc == 0 for rc in rcs), rcs
    ev = []
    for rec in recs:
        if rec['excluded']: continue
        k = rec['key']; e = rec['element']; EA = read_E(f'{k}_A'); EH = read_E(f'{k}_HA')
        elA, RA = P_.read_xyz(f'{RUNS}/{k}_A/s.xyz'); assert elA[rec['site']] == e
        nh = sum(1 for p, q in P_.bonds(elA, RA) if rec['site'] in (p, q) and elA[q if p == rec['site'] else p] != 'H')
        pa_m = (EH - EA) * KCAL; pa_d = (rec['E_dlpno_HA'] - rec['E_dlpno_A']) * KCAL
        rec.update(n_heavy=nh, n_heavy_changed=(nh != rec['n_heavy_registered']), pa_model=pa_m, pa_dlpno=pa_d, err=pa_m - pa_d, pred=P_.predict(M, e, nh),
                   pa_r2scan=(rec['E_r2scan_HA'] - rec['E_r2scan_A']) * KCAL)
        for q in ('geo_A', 'geo_HA'): rec.pop(q, None)
        ev.append(rec)
    n = len(ev)
    res = {'binary': P_.BIN, 'md5': md5, 'n_total': len(recs), 'n_evaluable': n, 'frozen': M, 'decisions_extra': DECISIONS_EXTRA,
           'excluded': [{'label': r['label'], 'why': r['excluded']} for r in recs if r['excluded']], 'species': recs, 'units': 'kcal/mol; kJ/mol = x 4.184'}
    out = []; P = out.append
    P(f'F1.17 hold-out 2 evaluation: n = {n} evaluable of {len(recs)}; binary md5 {md5}; err = curcuma b2 - DLPNO anion PA, kcal/mol (kJ/mol = x 4.184)')
    for r in res['excluded']: P(f'  EXCLUDED {r["label"]}: {r["why"]}')
    for r in recs:
        if r['excluded'] is None and (r.get('reopt_A') or r.get('reopt_HA')): P(f'  re-optimised (imaginary mode): {r["label"]} A {r["reopt_A"]} HA {r["reopt_HA"]}')
    for r in ev:
        if r['n_heavy_changed']: P(f'  n_heavy changed on the r2SCAN-3c anion: {r["label"]} {r["n_heavy_registered"]} -> {r["n_heavy"]} (species kept, new value used)')
    if n == 0: print('\n'.join(out)); return
    err = np.array([r['err'] for r in ev]); el = [r['element'] for r in ev]; nh = np.array([r['n_heavy'] for r in ev], float)
    pr = {m: np.array([r['pred'][m] for r in ev]) for m in M}
    P('| # | species | el | n_heavy | PA_model | PA_DLPNO | err kcal | err kJ | S0_49 | S1_49 | res S0_49 | res S1_49 | S1_35 | S1_45 |')
    for r in ev:
        p = r['pred']; P(f"| {r['idx']} | {r['label']} | {r['element']} | {r['n_heavy']} | {r['pa_model']:.1f} | {r['pa_dlpno']:.1f} | {r['err']:.1f} | {r['err'] * KJ:.1f} | "
                         f"{p['S0_49']:.1f} | {p['S1_49']:.1f} | {r['err'] - p['S0_49']:+.1f} | {r['err'] - p['S1_49']:+.1f} | {p['S1_35']:.1f} | {p['S1_45']:.1f} |")
    # ---- criterion A: primary, control, reported
    sets = {'49': ('S0_49', 'S1_49'), '35': ('S0_35', 'S1_35'), '45': ('S0_45', 'S1_45')}; crit = {}
    for nm, (k0, k1) in sets.items():
        crit[nm] = P_.criteria(el, nh, err, pr[k0], pr[k1], M[k1]['mean_n_heavy'], M[k0]['c_Z'])
        crit[nm].update(mad_S0=mad(err - pr[k0]), mad_S1=mad(err - pr[k1]), bias_S0=float(np.mean(err - pr[k0])), bias_S1=float(np.mean(err - pr[k1])))
    # bootstrap (primary): species with replacement, 2000 draws, seed
    rng = np.random.default_rng(SEED); B = 2000; ratios = []; shs = []; disc = 0
    x49 = nh - np.array([M['S1_49']['mean_n_heavy'][z] for z in el]); y49 = err - pr['S0_49']
    for _ in range(B):
        ix = rng.integers(0, n, n); sx = float(np.sum(x49[ix] ** 2))
        if sx == 0: disc += 1; continue
        shs.append(float(np.sum(x49[ix] * y49[ix]) / sx)); ratios.append(mad(err[ix] - pr['S1_49'][ix]) / mad(err[ix] - pr['S0_49'][ix]))
    ci_r = [float(np.percentile(ratios, 2.5)), float(np.percentile(ratios, 97.5))]; ci_s = [float(np.percentile(shs, 2.5)), float(np.percentile(shs, 97.5))]
    ca = crit['49']
    P(''); P('Criterion A (primary S1_49 vs S0_49; control S1_35 vs S0_35; reported S1_45 vs S0_45):')
    P('| set | MAD S0 kcal | MAD S1 kcal | MAD S0 kJ | MAD S1 kJ | ratio | ratio n_heavy 2 | ratio n_heavy 1 | s_h | Spearman | c1 / c2 / c3 | verdict |')
    for nm in ('49', '35', '45'):
        c = crit[nm]; P(f"| {nm} | {c['mad_S0']:.1f} | {c['mad_S1']:.1f} | {c['mad_S0'] * KJ:.1f} | {c['mad_S1'] * KJ:.1f} | {c['ratio']:.3f} | {c['ratio_n2']:.3f} | {c['ratio_n1']:.3f} | "
                        f"{c['slope_h']:+.2f} | {c['spearman']:.3f} | {c['c1']} / {c['c2']} / {c['c3']} | {c['verdict']}{' (control)' if nm == '35' else (' (reported only)' if nm == '45' else '')} |")
    P(f"bootstrap 95 % (species, {B} draws, seed {SEED}, {disc} discarded): ratio [{ci_r[0]:.3f}, {ci_r[1]:.3f}], s_h [{ci_s[0]:+.2f}, {ci_s[1]:+.2f}]; bias (err - S1_49) {ca['bias_S1']:+.1f}")
    # within-element rho (centred), reported
    def within_rho(p):
        pc, ec = [], []
        for z in sorted(set(el)):
            ix = [i for i, a_ in enumerate(el) if a_ == z]
            if len(ix) < 2: continue
            pc += list(p[ix] - p[ix].mean()); ec += list(err[ix] - err[ix].mean())
        return P_.spearman(pc, ec) if len(pc) >= 3 else float('nan')
    wr = within_rho(pr['S1_49']); P(f'within-element Spearman (S1_49 prediction vs err, centred per element, reported not counted): {wr:.3f}')
    if n < 12: verdict_A = 'no verdict (n < 12), report only'
    else: verdict_A = ca['verdict']
    # ---- criterion B
    nb = {z: sorted({int(nh[i]) for i in range(n) if el[i] == z}) for z in ('N', 'P')}
    cnt = {z: sum(1 for q in el if q == z) for z in ('N', 'P')}
    usable = [z for z in ('N', 'P') if cnt[z] >= 2 and len(nb[z]) >= 2]
    B_res = None
    if usable and max(nh) <= 2:
        PM = P_.perm_matrix(el, nh, elements=tuple(usable))
        # criterion_B uses perm_matrix(el, n) with default N,P; pass PM explicitly so dropped elements keep zero weight
        B_res = P_.criterion_B(el, nh, err, M['S1_49']['s'], PM)
        sw_ci = P_.strat_boot_within(el, nh, err, B, rng) if len(usable) == 2 else None
        if sw_ci is None:   # one element only: stratified bootstrap restricted to it (strat_boot_within loops over N, P and needs both with levels)
            sw_ci = P_.strat_boot_within([z if z in usable else 'X' for z in el], nh, err, B, rng)
        P(''); P(f"Criterion B (within-element slope N and P, no constants): elements used {usable} (species N {cnt['N']}, P {cnt['P']}; n_heavy levels N {nb['N']}, P {nb['P']})")
        P(f"s_w = {B_res['s_within']:+.2f} kcal/mol per heavy neighbour; one-sided exact permutation p = {B_res['p_perm_pos']:.4f} ({B_res['n_perm']} assignments) -> B {'PASSES' if B_res['B_pass'] else 'FAILS'}")
        P(f"two-sided exact p for s_w = s_49 ({M['S1_49']['s']:+.2f}): {B_res['p_perm_eq_sref']:.4f} -> {'consistent with s_49' if B_res['p_perm_eq_sref'] >= 0.05 else 'differs from s_49'}; stratified bootstrap 95 % of s_w [{sw_ci[0]:+.2f}, {sw_ci[1]:+.2f}]")
        B_res['s_w_ci95'] = sw_ci
    else:
        P(''); P('Criterion B: not evaluable (no element of N/P keeps both n_heavy levels, or n_heavy > 2 present).')
    # per-subset MAD ratios per element-level (reported)
    # ---- rule 7 patterns
    r49 = err - pr['S1_49']; lab = [r['label'] for r in ev]
    plain_ix = [i for i, l in enumerate(lab) if l not in FLUORO + SILYL]; thr = mad(r49[plain_ix]) if plain_ix else float('nan')
    pat = {}
    for nm, names, need in (('fluoro', FLUORO, 3), ('silyl', SILYL, 3)):
        ix = [i for i, l in enumerate(lab) if l in names]; pos = [i for i in ix if r49[i] > thr]; neg = [i for i in ix if r49[i] < -thr]
        k = max(len(pos), len(neg)); pat[nm] = {'n_evaluable': len(ix), 'n_pos': len(pos), 'n_neg': len(neg), 'needed': need, 'present': bool(k >= need),
                                                 'sign': ('+' if len(pos) >= len(neg) else '-') if k else None, 'residuals': {lab[i]: float(r49[i]) for i in ix}}
    P(''); P(f"Rule 7 patterns: threshold = MAD(err - S1_49) of the plain subset (n = {len(plain_ix)}) = {thr:.1f} kcal/mol ({thr * KJ:.1f} kJ/mol)")
    for nm in ('fluoro', 'silyl'):
        q = pat[nm]; P(f"  {nm}: evaluable {q['n_evaluable']} of {len(FLUORO) if nm == 'fluoro' else len(SILYL)}; larger than threshold: + {q['n_pos']}, - {q['n_neg']}, needed {q['needed']} -> "
                       f"{'PATTERN (' + q['sign'] + ')' if q['present'] else 'no pattern'}; residuals " + ', '.join(f'{l} {v:+.1f}' for l, v in q['residuals'].items()))
    ofs = {'CH2FCH2O-': 1, 'CHF2CH2O-': 2}
    P('  O fluorine series, residual err - S1_35 (hold-out 1: CF3CH2O- = +49.3 at F count 3):  ' + ', '.join(
        f"F{ofs[r['label']]} {r['label']} {r['err'] - r['pred']['S1_35']:+.1f}" for r in ev if r['label'] in ofs) or 'none evaluable')
    # ---- per-element / subset tables
    P(''); P('residual err - S1_49 by element and n_heavy (kcal/mol): mean (n)')
    for z in ('N', 'O', 'P', 'S'):
        for k in (1, 2):
            ix = [i for i in range(n) if el[i] == z and nh[i] == k]
            if ix: P(f'  {z} n_heavy {k}: err mean {np.mean(err[ix]):.1f}, res S0_49 {np.mean(err[ix] - pr["S0_49"][ix]):+.1f}, res S1_49 {np.mean(r49[ix]):+.1f} (n = {len(ix)})')
    # ---- reading table
    bB = bool(B_res and B_res['B_pass']); consistent = bool(B_res and B_res['p_perm_eq_sref'] >= 0.05)
    below = bool(B_res and B_res['s_within'] < M['S1_49']['s'] and B_res['p_perm_eq_sref'] < 0.05)
    fs = pat['fluoro']['present'] or pat['silyl']['present']; rows = []
    if n < 12: rows.append('fewer than 12 evaluable: report only')
    elif verdict_A == 'carries':
        if bB and consistent and not fs: rows.append('A carries, B passes, s_w consistent with s_49, no F/Si pattern -> n_heavy carries at O/N/S/P without acceptors; build as opt-in, global slope + element constants (refit on all evaluated anions, operator release)')
        elif bB and below: rows.append('A carries, B passes, s_w below s_49 (p < 0.05) -> slope real but inflated by the acceptor carbanions; opt-in only with the S1_45-type slope; refit decision by the operator')
        elif bB and not fs: rows.append('A carries, B passes, s_w ABOVE s_49 with p < 0.05: no row of the table covers this (closest: row 1)')
        elif not bB: rows.append('A carries, B fails -> gain comes from constants / O-S shift, not from n_heavy; parameters per element only (constants), no slope')
        else: rows.append('A carries, B passes, consistent, but an F/Si pattern is present: row 1 requires "no F/Si pattern", so row 1 does not apply; the pattern rows below apply')
    elif verdict_A == 'refuted': rows.append('A refuted (ratio >= 1.12) -> discard n_heavy; delocalisation is a separate question')
    else:
        rows.append(('A not decidable, B passes -> slope real within N/P, MAD gain too small at this n; no build; per-element slope for N/P only as a candidate, needs a further hold-out') if bB else
                    'A not decidable, B fails (or not evaluable) -> no evidence either way; stop the n_heavy line (no build)')
    if crit['35']['verdict'] == 'carries' and verdict_A != 'carries': rows.append('S1_35 carries, S1_49 does not -> hold-out-1 carbanions moved the parameters; use set-45 parameters if built at all')
    if pat['fluoro']['present']: rows.append('fluoro pattern -> beta-fluorine inductive effect not described by n_heavy; no fluoro term (group parameters excluded); only an atom-level route (F1.16 directions)')
    if pat['silyl']['present']: rows.append('silyl pattern -> site-element/Si pair differs; a site-Si pair parameter, admissibility under the design rule is an operator decision')
    P(''); P(f'Verdict A (primary): {verdict_A}.  Criterion B: {"passes" if bB else ("fails" if B_res else "not evaluable")}.')
    P('Reading table:'); [P('  - ' + r) for r in rows]
    P(''); [P(d) for d in DECISIONS_EXTRA]
    res.update(criterion_A=crit, bootstrap={'ratio_ci95': ci_r, 's_h_ci95': ci_s, 'discarded': disc, 'B': B, 'seed': SEED}, within_element_rho=wr, criterion_B=B_res,
               patterns=pat, pattern_threshold=thr, verdict_A=verdict_A, reading_rows=rows)
    json.dump(res, open(f'{HERE}/f117_holdout2_eval.json', 'w'), indent=1); print('\n'.join(out))


main()
