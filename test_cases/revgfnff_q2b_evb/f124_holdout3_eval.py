#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 15, 2026, RWP-Q F1.24 hold-out 3 evaluation). Status: AI-generated (🤖), machine-run (⚙️), not reviewed.
# Evaluation EXACTLY after docs/REV_GFNFF_V1_HOLDOUT3_PREREG_2026-12-15.md, version B (section d-B, operator decision in section i): primary design V1a on the
# 20 N and P species (#1-4, 7-8, 11-12, 15-17, 20-28 of (b)); element constants frozen on the 69 tuning anions (recomputed from the scorecard JSONs by
# f123_holdout3_predict.constants, checked against table (c)); counted B1 MAD ratio <= 0.85, B2 sd within element (V1a) <= sd within element (off), B3 Spearman >= 0.5,
# B4 no element (n >= 4) worse than off by more than 10 %; refuted = ratio >= 1.12. criteria, sd_ratio, ranks, spearman, boot_ratio are IMPORTED from
# f123_holdout3_predict.py (not retyped). ORCA results: _q0_orca jobs H13_*/H13b_* (r2SCAN-3c Opt+Freq) and X_dlpno_H13* (DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO).
# Model side recomputed on the r2SCAN-3c geometries: off = /tmp/curcuma_frozen_f113 (md5 a8c2bedf...), V1a = release_m/curcuma with the V1a flags.
# Nothing refitted. Decisions the pre-registration leaves open: DECISIONS_EXTRA below (also printed).
# usage: python3 f124_holdout3_eval.py [--workers 4] > f124_holdout3_eval.out   (also writes f124_holdout3_eval.json)
import os, re, json, hashlib, argparse, subprocess, shutil, importlib.util
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q0 = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca'
_spec = importlib.util.spec_from_file_location('f123p', f'{HERE}/f123_holdout3_predict.py'); P_ = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(P_)
KCAL, KJ, SEED = P_.KCAL, P_.KJ, P_.SEED
NEW = os.path.normpath(f'{HERE}/../../release_m/curcuma')
RUNS = f'{HERE}/f124_holdout3_eval_runs'
IDX = [1, 2, 3, 4, 7, 8, 11, 12, 15, 16, 17, 20, 21, 22, 23, 24, 25, 26, 27, 28]
PREREG_C = {'off': {'N': 1017.12, 'O': 998.63, 'P': 966.25, 'S': 961.83}, 'V1a': {'N': 983.84, 'O': 998.63, 'P': 960.47, 'S': 961.83}}
FLAGS = {'off': [], 'V1a': ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P'], 'F122': ['-gfnff.rev_anion_hyb_protonated', 'true']}
BINS = {'off': P_.BIN, 'V1a': NEW, 'F122': NEW}
MIN_EVAL = 16   # DECISION 1
DECISIONS_EXTRA = [
 'Extra 1 (silent in the pre-registration): the "fewer than 24 evaluable = report only" threshold of (d) is 80 % of 30; for the 20-species primary design of version B it is applied as 80 % of 20 = 16.',
 'Extra 2: B2 compares the pooled within-element sd of the predicted PA (sd_ratio(V1a) against sd_ratio(off), same reference denominator, elements with >= 2 evaluable species).',
 'Extra 3: B3 and the ratio use all evaluable species (N and P only); B4 uses elements with >= 4 evaluable species (N, P).',
 'Extra 4: role-constant ratio (reported, not counted): one constant per arm = mean err of that arm over all 69 tuning anions (all elements); MAD(err - c_role(V1a)) / MAD(err - c_role(off)), bootstrap 2000 draws seed 20261215.',
 'Extra 5: element-mean range (reported, not counted): range of the element means of the role-constant residual over the elements N, P present here (the prereg 4-element range cannot be formed); the same range on the 69 tuning anions is printed for N, P.',
 'Extra 6: the F122 arm (rev_anion_hyb_protonated alone, constants from f122_anion_hyb_fragcharge.json) is context only, same code, never counted.',
 'Extra 7: the rule-scope check (decision 2) is read from the verbosity-3 line "rev_anion_hyb_protonated: atom <i> ..." of the V1a anion run (0-based atom index = registered site).']


def jobres(jid):
    p = f'{Q0}/jobs/{jid}/result.json'
    return json.load(open(p)) if os.path.exists(p) else None


def chosen(k, suf):
    b = f'H13b_{k}_{suf}'
    return b if jobres(b) is not None else f'H13_{k}_{suf}'


def model_run(arm, tag, geo, charge):
    d = f'{RUNS}/{arm}/{tag}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(d)
    open(f'{d}/s.xyz', 'w').write(f'{len(geo)}\n{tag} r2SCAN-3c\n' + ''.join(f'{g[0]} {g[1]:.10f} {g[2]:.10f} {g[3]:.10f}\n' for g in geo))
    p = subprocess.run([BINS[arm], '-sp', 's.xyz', '-method', 'revgfnff', *FLAGS[arm], '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '3',
                        '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt'], cwd=d, capture_output=True, text=True, timeout=900)
    out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout); open(f'{d}/out.log', 'w').write(out)
    m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', open(f'{d}/g.txt').read())
    fired = sorted(set(re.findall(r'rev_anion_hyb_protonated: atom (\d+) \(Z=(\d+), \d+ neighbours\) hyb (-?\d+) -> (\d+)', out)))
    return {'E': float(m.group(1)), 'fired': fired, 'rc': p.returncode}


def mad(v): return float(np.mean(np.abs(v)))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=4); a = ap.parse_args()
    md5 = hashlib.md5(open(P_.BIN, 'rb').read()).hexdigest(); assert md5 == P_.MD5, md5
    md5_new = hashlib.md5(open(NEW, 'rb').read()).hexdigest()
    # frozen constants recomputed from the scorecards and checked against table (c) of the pre-registration (rounded there)
    TA, arms = P_.tuning('f123_V1a'); assert P_.md5s_ok(arms)
    TF, _ = P_.tuning('f122_anion_hyb_fragcharge')
    C = {'off': P_.constants(TA, 'off'), 'V1a': P_.constants(TA, 'v'), 'F122': P_.constants(TF, 'v')}
    for arm, tab in PREREG_C.items():
        for z, v in tab.items(): assert abs(C[arm][z] - v) < 0.006, (arm, z, C[arm][z], v)
    croll = {'off': float(np.mean([r['off'] for r in TA])), 'V1a': float(np.mean([r['v'] for r in TA])), 'F122': float(np.mean([r['v'] for r in TF]))}
    os.makedirs(RUNS, exist_ok=True)
    recs, todo = [], []
    for i in IDX:
        lab, e, sa, sn, site, nh_reg, tags, why = P_.SPECIES[i - 1]; k = P_.key(lab)
        rec = {'idx': i, 'label': lab, 'element': e, 'site': site, 'n_heavy_registered': nh_reg, 'tags': tags, 'excluded': None, 'key': k}
        for role in ('A', 'HA'):
            jid = chosen(k, role); r = jobres(jid); x = jobres(f'X_dlpno_{jid}'); rec[f'job_{role}'] = jid
            if r is None or not r.get('ok'): rec['excluded'] = rec['excluded'] or f'{jid}: opt/freq not ok or not run'; continue
            if r.get('n_imag') not in (0,): rec['excluded'] = rec['excluded'] or f'{jid}: n_imag = {r.get("n_imag")} after the final optimisation'; continue
            if x is None or not x.get('ok'): rec['excluded'] = rec['excluded'] or f'X_dlpno_{jid}: DLPNO not ok or not run'; continue
            rec[f'E_dlpno_{role}'] = x['energy_eh']; rec[f'E_r2scan_{role}'] = r['energy_eh']; rec[f'geo_{role}'] = r['geometry']; rec[f'reopt_{role}'] = jid.startswith('H13b')
            e0, R0 = P_.read_xyz(f'{P_.OUT}/{k}_{role}/sp/s.xyz'); e1 = [g[0] for g in r['geometry']]; R1 = np.array([g[1:] for g in r['geometry']])
            rec[f'conn_{role}'] = bool(e0 == e1 and P_.bonds(e0, R0) == P_.bonds(e1, R1))
            if not rec[f'conn_{role}']: rec['excluded'] = rec['excluded'] or f'{jid}: connectivity changed against the xtb start (1.25 x covalent radii)'
        recs.append(rec)
        if rec['excluded'] is None:
            for arm in FLAGS: todo += [(arm, f'{k}_A', rec['geo_A'], -1), (arm, f'{k}_HA', rec['geo_HA'], 0)]
    with ThreadPoolExecutor(a.workers) as ex: rr = list(ex.map(lambda t: model_run(*t), todo))
    R = {(t[0], t[1]): r for t, r in zip(todo, rr)}; assert all(r['rc'] == 0 for r in rr)
    ev = []
    for rec in recs:
        if rec['excluded']: continue
        k = rec['key']; e = rec['element']
        elA, RA = P_.read_xyz(f'{RUNS}/off/{k}_A/s.xyz'); assert elA[rec['site']] == e
        nh = sum(1 for p, q in P_.bonds(elA, RA) if rec['site'] in (p, q) and elA[q if p == rec['site'] else p] != 'H')
        fired = R[('V1a', f'{k}_A')]['fired']; rec['fired'] = fired
        rec['rule_fires_at_site'] = bool(any(int(f[0]) == rec['site'] for f in fired))
        if not rec['rule_fires_at_site']: rec['excluded'] = f'rule-scope check: F1.22 rule does not fire at the registered site (fired: {fired})'; continue
        pa_d = (rec['E_dlpno_HA'] - rec['E_dlpno_A']) * KCAL
        pam = {arm: (R[(arm, f'{k}_HA')]['E'] - R[(arm, f'{k}_A')]['E']) * KCAL for arm in FLAGS}
        rec.update(n_heavy=nh, n_heavy_changed=(nh != rec['n_heavy_registered']), pa_dlpno=pa_d, pa_model=pam, err={m: pam[m] - pa_d for m in pam},
                   pred={m: pam[m] - C[m][e] for m in pam}, pa_r2scan=(rec['E_r2scan_HA'] - rec['E_r2scan_A']) * KCAL)
        for q in ('geo_A', 'geo_HA'): rec.pop(q, None)
        ev.append(rec)
    n = len(ev)
    res = {'off_binary': P_.BIN, 'off_md5': md5, 'new_binary': NEW, 'new_md5': md5_new, 'flags': FLAGS, 'constants': C, 'role_constants': croll, 'n_total': len(recs), 'n_evaluable': n,
           'decisions_extra': DECISIONS_EXTRA, 'excluded': [{'label': r['label'], 'why': r['excluded']} for r in recs if r['excluded']], 'species': recs, 'units': 'kcal/mol; kJ/mol = x 4.184'}
    out = []; P = out.append
    P(f'F1.24 hold-out 3 evaluation (version B, V1a on N and P): n = {n} evaluable of {len(recs)}; off md5 {md5}; V1a binary {NEW} md5 {md5_new}; kcal/mol (kJ/mol = x 4.184); err = PA_model - PA_DLPNO, anion PA = E(HA) - E(A-)')
    for r in res['excluded']: P(f'  EXCLUDED {r["label"]}: {r["why"]}')
    for r in recs:
        if r['excluded'] is None and (r.get('reopt_A') or r.get('reopt_HA')): P(f'  re-optimised (imaginary mode): {r["label"]} A {r["reopt_A"]} HA {r["reopt_HA"]}')
    for r in ev:
        if r['n_heavy_changed']: P(f'  n_heavy changed on the r2SCAN-3c anion: {r["label"]} {r["n_heavy_registered"]} -> {r["n_heavy"]} (species kept, reported only)')
    P('frozen constants c_Z (69 tuning anions), checked against table (c) to 0.006: ' + '; '.join(f"{m}: " + ', '.join(f'{z} {C[m][z]:.2f}' for z in ('N', 'O', 'P', 'S')) for m in ('off', 'V1a', 'F122')))
    if n == 0: print('\n'.join(out)); return
    el = np.array([r['element'] for r in ev]); y = np.array([r['pa_dlpno'] for r in ev]); pr = {m: np.array([r['pred'][m] for r in ev]) for m in FLAGS}
    er = {m: np.array([r['err'][m] for r in ev]) for m in FLAGS}
    P('| # | species | el | n_heavy | tag | PA_model off | PA_model V1a | PA_DLPNO | pred off | pred V1a | res off | res V1a | d(V1a-off) |')
    for r in ev:
        P(f"| {r['idx']} | {r['label']} | {r['element']} | {r['n_heavy']} | {','.join(r['tags'])} | {r['pa_model']['off']:.1f} | {r['pa_model']['V1a']:.1f} | {r['pa_dlpno']:.1f} | {r['pred']['off']:.1f} | "
          f"{r['pred']['V1a']:.1f} | {r['pred']['off'] - r['pa_dlpno']:+.1f} | {r['pred']['V1a'] - r['pa_dlpno']:+.1f} | {r['pred']['V1a'] - r['pred']['off']:+.1f} |")
    # counted criteria: imported code; B2 replaces c2 (<= 1.4)
    c = P_.criteria(el, y, pr['off'], pr['V1a']); B1 = c['ratio'] <= 0.85; B2 = c['sd_ratio_v'] <= c['sd_ratio_off']; B3 = c['spearman'] >= 0.5; B4 = c['c4']
    ci = P_.boot_ratio(y, pr['off'], pr['V1a'])
    if n < MIN_EVAL: verdict = 'no verdict (fewer than 16 evaluable), report only'
    elif B1 and B2 and B3 and B4: verdict = 'carries'
    elif c['ratio'] >= 1.12: verdict = 'refuted'
    else: verdict = 'not decidable'
    P(''); P('Counted criteria (V1a against off, element constants frozen on the 69 tuning anions):')
    P('| criterion | value | threshold | met |'); P('|---|---|---|---|')
    P(f"| B1 MAD ratio V1a/off | {c['ratio']:.3f} (MAD off {c['mad_off']:.2f} = {c['mad_off'] * KJ:.1f} kJ, V1a {c['mad_v']:.2f} = {c['mad_v'] * KJ:.1f} kJ) | <= 0.85 | {B1} |")
    P(f"| B2 sd within element, predicted PA / sd(DLPNO) | V1a {c['sd_ratio_v']:.3f}, off {c['sd_ratio_off']:.3f} | V1a <= off | {B2} |")
    P(f"| B3 Spearman(pred V1a, PA_DLPNO), n = {n} | {c['spearman']:.3f} | >= 0.5 | {B3} |")
    P('| B4 per element MAD V1a / off | ' + ', '.join(f"{e_} {v['mad_v']:.2f}/{v['mad_off']:.2f} = {v['ratio']:.3f} (n {v['n']})" for e_, v in c['per_element'].items()) + f" | <= 1.10 | {B4} |")
    P(f"bootstrap 95 % of the MAD ratio (species with replacement, one index vector per draw, 2000 draws, seed {SEED}): [{ci[0]:.3f}, {ci[1]:.3f}]; refuted threshold 1.12; bias (pred - DLPNO) off {c['bias_off']:+.1f}, V1a {c['bias_v']:+.1f}; within-element Spearman (reported) {c['spearman_within']:.3f}")
    P(f'VERDICT V1a (version B): {verdict}.')
    # reported, not counted
    P(''); P('Reported, not counted:')
    ra = er['off'] - croll['off']; rb = er['V1a'] - croll['V1a']
    ixb = np.random.default_rng(SEED).integers(0, n, (2000, n)); qr = np.abs(rb)[ixb].mean(1) / np.abs(ra)[ixb].mean(1)
    P(f"role constant (one constant over all 69 tuning anions, off {croll['off']:.2f}, V1a {croll['V1a']:.2f}): MAD off {mad(ra):.2f}, V1a {mad(rb):.2f}, ratio {mad(rb) / mad(ra):.3f} [{np.percentile(qr, 2.5):.3f}, {np.percentile(qr, 97.5):.3f}]")
    els = [z for z in ('N', 'P') if (el == z).sum() >= 1]
    def emean(v_): return {z: float(np.mean(v_[el == z])) for z in els}
    for nm, v_ in (('off', ra), ('V1a', rb)):
        m_ = emean(v_); P(f"element means of the role residual ({nm}): " + ', '.join(f'{z} {v:+.1f} (n {(el == z).sum()})' for z, v in m_.items()) + f"; range {max(m_.values()) - min(m_.values()):.1f}")
    tn = {nm: {z: float(np.mean([r[a_] - croll[nm] for r in TA if r['el'] == z])) for z in ('N', 'P')} for nm, a_ in (('off', 'off'), ('V1a', 'v'))}
    P('same on the 69 tuning anions (seen): ' + '; '.join(f"{nm}: N {v['N']:+.1f}, P {v['P']:+.1f}, range {abs(v['N'] - v['P']):.1f}" for nm, v in tn.items()))
    res['role'] = {'ratio': mad(rb) / mad(ra), 'ci95': [float(np.percentile(qr, 2.5)), float(np.percentile(qr, 97.5))], 'element_means': {'off': emean(ra), 'V1a': emean(rb)}, 'tuning_element_means': tn}
    P('per element and tag (MAD off -> V1a of the residual pred - DLPNO, n):')
    for lab_, mask in [(z, el == z) for z in ('N', 'P')] + [(f'tag {t}', np.array([t in r['tags'] or (t == 'alkyl_ring' and ('alkyl' in r['tags'] or 'ring' in r['tags'])) for r in ev])) for t in ('hetero', 'alkyl_ring')] + \
            [(f'{z} n_heavy {k_}', np.array([r['element'] == z and r['n_heavy'] == k_ for r in ev])) for z in ('N', 'P') for k_ in (1, 2)]:
        if mask.sum(): P(f"  {lab_}: {mad(pr['off'][mask] - y[mask]):.2f} -> {mad(pr['V1a'][mask] - y[mask]):.2f} (n {int(mask.sum())}); bias off {np.mean(pr['off'][mask] - y[mask]):+.1f}, V1a {np.mean(pr['V1a'][mask] - y[mask]):+.1f}")
    cf = P_.criteria(el, y, pr['off'], pr['F122'])
    P(f"F1.22 arm (context): MAD {cf['mad_v']:.2f}, ratio {cf['ratio']:.3f}, sd ratio {cf['sd_ratio_v']:.3f}, Spearman {cf['spearman']:.3f}")
    P(f"tuning-set (seen) references: V1a ratio per element on tuning N/P in f123_rolecst.out; here V1a-off changes: mean |d| {np.mean(np.abs(pr['V1a'] - pr['off'])):.1f}")
    ro = {'carries': 'V1a carries (N/P): V1a opt-in candidate, narrower than F1.22; O/S not tested; default decision by the operator',
          'refuted': 'V1a refuted (ratio >= 1.12): stop the hybridisation line for N/P', 'not decidable': 'not decidable: no build; B (accept low power) or alternative (C) of (f)'}.get(verdict, 'report only')
    P(''); P('Reading table (f): ' + ro); P(''); [P(d) for d in DECISIONS_EXTRA]
    res.update(criteria=c, criteria_B={'B1': bool(B1), 'B2': bool(B2), 'B3': bool(B3), 'B4': bool(B4)}, ratio_ci95=ci, verdict=verdict, reading=ro,
               f122_context={k_: cf[k_] for k_ in ('mad_v', 'ratio', 'sd_ratio_v', 'spearman')}, seed=SEED)
    json.dump(res, open(f'{HERE}/f124_holdout3_eval.json', 'w'), indent=1); print('\n'.join(out))


main()
