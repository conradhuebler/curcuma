#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 14, 2026, RWP-Q F1.20; AI-generated, machine-run only, not reviewed).
"""F1.20 evaluation (training set, sentinels, bitwise gates) of -gfnff.rev_anion_hyb_protonated from f120_sp/energies.json.

Criteria fixed in the task BEFORE any run (not changed afterwards):
 (A) 35 anions of f14 (31 within-element LOO), b2 + switch: LOO-MAD of err with one constant per element (the only parameter)
     <= 0.85 x M0 (M0 = 28.46 kcal/mol, starting point) AND sd ratio sd(PA)/sd(DLPNO) (pooled within element over C, N, O, P, S,
     n = 31; S0 form of f115 D3) <= 1.4 AND the N series (CH3)2N- - NH2- and the O series CH3O- - OH- (model change against the
     DLPNO change, starting point 121/7 and 48/6 kcal/mol) both shrink in |model - DLPNO|.
 (C) 10 sentinel sets (MAD against the reference): none worse by more than 1.0 kcal/mol (switch on vs b2); per-reaction changes of
     the charged sets (AHB21, IL16, PA26, BH76 reactions with an anion) printed. Rules A/B of the reactivity WP (head) as information.
 (D) cations (and every structure with charge >= 0): bitwise equal on vs off (md5 of the -dump_gradient file).
 Bitwise gates: frozen == off == offx for every structure (switch absent/false = b2 starting point).
Decisions taken by the agent before the first evaluation (E1-E4):
 E1 sd ratio and LOO as f115_substituent (sd_ratio, loo_global imported, not retyped); M0 recomputed from the frozen arm.
 E2 'series shrinks' = |dPA_model - dPA_DLPNO| (on) < the same quantity (frozen), for N and for O separately; both needed.
 E3 a structure 'changes' when its g.txt md5 differs between on and off; the re-perceived atoms come from the verbosity-3 run.
 E4 the post-hoc combination with n_heavy (S1 = c_Z + s n_heavy on err_on, LOO, as F1.15) is printed as a side row, not counted.
usage: python3 f120_eval.py > f120_eval.out   (writes f120_eval.json)
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f112_runner as R  # noqa: E402
import f112_c1_jacobian as C  # noqa: E402
from f115_substituent import loo_global, sd_ratio  # noqa: E402

KCAL = R.AU2KCAL; KJ = 4.184; M0_START = 28.46
KNOWN = {'PArel': 31.009, 'AHB21': 8.751, 'CHB6': 2.406, 'IL16': 71.072, 'PA26': 1009.283, 'BH76': 27.294, 'W4-11': 46.860,
         'S66': 0.825, 'PCONF21': 1.687, 'SCONF': 1.945}
MAIN = ('C', 'N', 'O', 'P', 'S')
Q5_EXTRA = ['PX13', 'WCPT18', 'G21EA', 'G21IP']
ZEL = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 15: 'P', 16: 'S'}


def main():
    SP = f'{HERE}/f120_sp'; man = json.load(open(f'{SP}/manifest.json')); cache = json.load(open(f'{SP}/energies.json'))
    bm = man['md5_12']; S = man['structures']; charge = {s[0]: s[2] for s in S}
    arm_bin = {'frozen': 'frozen', 'off': 'new', 'offx': 'new', 'on': 'new', 'gfnff': 'new', 'on_v3': 'new'}
    rec = {arm: {s[0]: cache.get(f'{s[0]}|{arm}|{bm[arm_bin[arm]]}') for s in S} for arm in arm_bin}
    E = {arm: {k: (v or {}).get('E') for k, v in rec[arm].items()} for arm in arm_bin if arm != 'on_v3'}
    out = {}; P = print
    P(f"F1.20 evaluation; binaries {man['binaries']} (md5 {bm}); {len(S)} structures")
    miss = {arm: [k for k, v in E[arm].items() if v is None] for arm in E}
    P('missing energies per arm: ' + ', '.join(f'{a} {len(v)}' for a, v in miss.items()) + (f' (first: {[v[:5] for v in miss.values() if v]})' if any(miss.values()) else ''))

    # ---- reproduction of the starting point (frozen arm)
    sp = C.species(); err_f = C.pa_errors(E['frozen'])
    dev = max(abs(err_f[i] - sp[i]['err_b2']) for i in range(len(sp)))
    # f14 parsed 'Single Point Energy = x.xxxxxxxx Eh' (8 decimals); g.txt carries full precision: compare also after rounding
    err_r = C.pa_errors({k: (round(v, 8) if v is not None else None) for k, v in E['frozen'].items()})
    dev_r = max(abs(err_r[i] - sp[i]['err_b2']) for i in range(len(sp)))
    rx = C.reactions(); sub = np.array([r.subset for r in rx]); ref = np.array([r.ref for r in rx])
    vals = {arm: C.rx_values(rx, E[arm]) for arm in ('frozen', 'off', 'on')}
    mad = {arm: {s: float(np.mean(np.abs(vals[arm][sub == s] - ref[sub == s]))) for s in R.SENTINELS} for arm in vals}
    rep = dev_r < 1e-7 and all(abs(mad['frozen'][s] - KNOWN[s]) < 0.0015 for s in R.SENTINELS)
    P(f'\n1. reproduction (frozen a8c2bedf): PA err vs f14 max |dev| {dev:.1e} kcal/mol with full-precision energies, {dev_r:.1e} with energies '
      f'rounded to 8 decimals as printed for f14 (n = {len(sp)}); sentinel MADs '
      + ', '.join(f"{s} {mad['frozen'][s]:.3f}" for s in R.SENTINELS) + f'; passed (1e-7, MAD to 0.0015): {rep}')
    out['reproduction'] = {'pa_err_max_dev': dev, 'pa_err_max_dev_rounded8': dev_r, 'mad_frozen': mad['frozen'], 'passed': rep}

    # ---- bitwise gates
    def same(a, b, ids): return [k for k in ids if (rec[a][k] or {}).get('md5') is None or rec[a][k]['md5'] != (rec[b][k] or {}).get('md5')]
    ids = [s[0] for s in S]
    d_fo, d_oo = same('frozen', 'off', ids), same('off', 'offx', ids)
    nonneg = [k for k in ids if charge[k] >= 0]; neg = [k for k in ids if charge[k] < 0]
    cat = [k for k in ids if charge[k] > 0]
    d_on_nonneg = same('off', 'on', nonneg); d_on_neg = same('off', 'on', neg)
    q5ids = [k for k in ids if k.split('/')[0] in {R.GR.structure_dir(s) for s in ['PX13', 'WCPT18', 'PA26', 'PArel', 'AHB21', 'W4-11', 'BH76', 'G21EA', 'G21IP']}]
    P(f'\n2. bitwise (md5 of energy + gradient): frozen vs off differ in {len(d_fo)} of {len(ids)} {d_fo[:8]}; off vs offx differ in {len(d_oo)}')
    P(f'   switch on vs off, charge >= 0: differ in {len(d_on_nonneg)} of {len(nonneg)} {d_on_nonneg[:8]} (cations: {len(set(d_on_nonneg) & set(cat))} of {len(cat)})')
    P(f'   switch on vs off, anions (charge < 0): differ in {len(d_on_neg)} of {len(neg)}; Q5 562-structure set: {len(q5ids)} structures, '
      f'{len([k for k in q5ids if charge[k] >= 0])} with charge >= 0, differing {len(set(d_on_nonneg) & set(q5ids))}; anions differing {len(set(d_on_neg) & set(q5ids))}')
    hyb = {k: (rec['on_v3'][k] or {}).get('hyb', []) for k in neg}
    fired = [k for k in neg if hyb[k]]
    P(f'   rule fired (verbosity-3 log) in {len(fired)} of {len(neg)} anionic structures; differing without a fired atom: {sorted(set(d_on_neg) - set(fired))}; '
      f'fired but bitwise equal: {sorted(set(fired) - set(d_on_neg))}')
    for k in sorted(set(fired) & set(d_on_neg)):
        if k.startswith('PA/'): continue
        dE = (E['on'][k] - E['off'][k]) * KCAL
        P(f"     {k}: dE {dE:+.2f} kcal/mol; atoms " + '; '.join(f"{a}{ZEL.get(z, z)} nb {n} hyb {h}->3" for a, z, n, h in hyb[k]))
    out['bitwise'] = {'frozen_vs_off': d_fo, 'off_vs_offx': d_oo, 'on_vs_off_nonneg': d_on_nonneg, 'on_vs_off_anions': d_on_neg,
                      'fired': {k: hyb[k] for k in fired}, 'n_nonneg': len(nonneg), 'n_cations': len(cat), 'n_anions': len(neg)}

    # ---- (A) training anions
    err_on = C.pa_errors(E['on']); err_off = C.pa_errors(E['off'])
    A = [i for i, s in enumerate(sp) if s['role'] == 'anion']
    labs = [sp[i]['label'] for i in A]; el = [sp[i]['element'] for i in A]
    els = sorted(set(el)); g = np.array([els.index(e) for e in el]); main_ix = [els.index(e) for e in MAIN]
    pad = np.array([sp[i]['pa_dlpno'] for i in A])
    res = {}
    for arm, err in (('frozen', err_f), ('on', err_on)):
        y = np.array([err[i] for i in A]); r0 = loo_global(g, y[None], np.zeros((1, len(y), 0)))[0]
        pa = pad + y
        res[arm] = {'loo': float(np.nanmean(np.abs(r0))), 'n_loo': int(np.sum(~np.isnan(r0))), 'sd': sd_ratio(g, pa, pad, main_ix), 'err': y, 'pa': pa}
    M0 = res['frozen']['loo']
    def ser(arm, a, b):
        i, j = labs.index(a), labs.index(b); return res[arm]['pa'][j] - res[arm]['pa'][i], pad[j] - pad[i]
    S_ = {}
    for nm, a, b in (('N', 'NH2-', '(CH3)2N-'), ('O', 'OH-', 'CH3O-')):
        (mf, d), (mo, _) = ser('frozen', a, b), ser('on', a, b)
        S_[nm] = {'model_frozen': mf, 'model_on': mo, 'dlpno': d, 'gap_frozen': abs(mf - d), 'gap_on': abs(mo - d), 'shrinks': abs(mo - d) < abs(mf - d)}
    a1 = res['on']['loo'] <= 0.85 * M0; a2 = res['on']['sd'] <= 1.4; a3 = S_['N']['shrinks'] and S_['O']['shrinks']
    P(f"\n3. (A) anions n = {len(A)} ({res['on']['n_loo']} LOO), kcal/mol (kJ/mol):")
    P('| arm | LOO-MAD | /M0 | sd ratio | N series model / DLPNO | O series model / DLPNO |')
    for arm in ('frozen', 'on'):
        P(f"| {arm} | {res[arm]['loo']:.2f} ({res[arm]['loo'] * KJ:.0f}) | {res[arm]['loo'] / M0:.3f} | {res[arm]['sd']:.2f} | "
          f"{S_['N']['model_' + arm]:+.1f} / {S_['N']['dlpno']:+.1f} | {S_['O']['model_' + arm]:+.1f} / {S_['O']['dlpno']:+.1f} |")
    P(f'   A1 LOO-MAD <= 0.85 M0 ({0.85 * M0:.2f}): {a1}; A2 sd ratio <= 1.4: {a2}; A3 both series shrink: {a3} -> (A) {"PASSED" if a1 and a2 and a3 else "FAILED"}')
    P('   per anion (frozen err -> on err, change; only changed): ' + '; '.join(
        f'{l} {res["frozen"]["err"][k]:+.1f}->{res["on"]["err"][k]:+.1f} ({res["on"]["err"][k] - res["frozen"]["err"][k]:+.1f})'
        for k, l in enumerate(labs) if abs(res['on']['err'][k] - res['frozen']['err'][k]) > 1e-6))
    # per element c_Z on (for the hold-outs)
    cz_on = {e: float(np.mean(res['on']['err'][np.array(el) == e])) for e in els}
    cz_f = {e: float(np.mean(res['frozen']['err'][np.array(el) == e])) for e in els}
    # post hoc: n_heavy S1 on err_on
    f110 = {s['label']: s for s in json.load(open(f'{HERE}/f110_esp_followup.json'))['species']}
    nh = np.array([f110[l]['n_heavy'] for l in labs], float)
    ph = {}
    for arm in ('frozen', 'on'):
        r1 = loo_global(g, res[arm]['err'][None], nh[None, :, None])[0]; ph[arm] = float(np.nanmean(np.abs(r1)))
    P(f"   POST HOC (not counted): + n_heavy slope (S1, LOO): frozen {ph['frozen']:.2f} ({ph['frozen'] / M0:.3f} M0), on {ph['on']:.2f} ({ph['on'] / M0:.3f} M0)")
    out['A'] = {'M0': M0, 'loo_on': res['on']['loo'], 'ratio': res['on']['loo'] / M0, 'sd_frozen': res['frozen']['sd'], 'sd_on': res['on']['sd'],
                'series': S_, 'A1': a1, 'A2': a2, 'A3': a3, 'passed': bool(a1 and a2 and a3), 'c_Z_on_35': cz_on, 'c_Z_frozen_35': cz_f,
                'err': {l: {'frozen': float(res['frozen']['err'][k]), 'on': float(res['on']['err'][k])} for k, l in enumerate(labs)},
                'post_hoc_S1': ph, 'n': len(A), 'n_loo': res['on']['n_loo']}
    # (D) cation PA
    Ci = [i for i, s in enumerate(sp) if s['role'] == 'cation']
    dmax = max(abs(err_on[i] - err_f[i]) for i in Ci)
    P(f'\n   (D) cation pairs n = {len(Ci)}: max |err_on - err_frozen| {dmax:.1e} kcal/mol')
    out['D'] = {'n': len(Ci), 'max_dev': dmax}

    # ---- (C) sentinels
    P('\n4. (C) sentinel sets, MAD kcal/mol (n reactions): b2 (off) -> on, change; criterion change <= +1.0')
    cpass = True; out['C'] = {}
    for s in R.SENTINELS:
        d = mad['on'][s] - mad['off'][s]; ok = d <= 1.0; cpass &= ok
        out['C'][s] = {'off': mad['off'][s], 'on': mad['on'][s], 'n': int((sub == s).sum()), 'ok': ok}
        P(f'   {s}: {mad["off"][s]:.3f} -> {mad["on"][s]:.3f} ({d:+.3f}; {d * KJ:+.2f} kJ/mol; n = {(sub == s).sum()}) {"ok" if ok else "VIOLATED"}')
    P(f'   (C) {"PASSED" if cpass else "FAILED"}')
    out['C_passed'] = cpass
    P('   per-reaction changes (|d| > 1e-6 kcal/mol), charged sets:')
    for s in ('AHB21', 'IL16', 'PA26', 'BH76', 'PArel'):
        ch = [(rx[k].label, vals['off'][k] - ref[k], vals['on'][k] - ref[k]) for k in np.where(sub == s)[0] if abs(vals['on'][k] - vals['off'][k]) > 1e-6]
        P(f'     {s}: {len(ch)} of {(sub == s).sum()} changed' + (': ' + '; '.join(f'{l} err {a:+.2f} -> {b:+.2f}' for l, a, b in ch) if ch else ''))
        out['C'][s]['changed'] = ch
    # rules A/B (information): all 14 sets
    rx2, _ = R.GR.load_reactions(R.SENTINELS + Q5_EXTRA, strict=False)
    sub2 = np.array([r.subset for r in rx2]); ref2 = np.array([r.ref for r in rx2])
    v2 = {arm: C.rx_values(rx2, E[arm]) for arm in ('gfnff', 'off', 'on')}
    P('   rules A/B (information; A: MAD_on <= gfnff + 0.05, B: MAD_on <= b2 + 0.05):')
    out['rules'] = {}
    for s in R.SENTINELS + Q5_EXTRA:
        m = {arm: float(np.nanmean(np.abs(v2[arm][sub2 == s] - ref2[sub2 == s]))) for arm in v2}
        ra, rb = m['on'] <= m['gfnff'] + 0.05, m['on'] <= m['off'] + 0.05
        out['rules'][s] = {**m, 'A': ra, 'B': rb}
        P(f"     {s}: gfnff {m['gfnff']:.2f}, b2 {m['off']:.2f}, on {m['on']:.2f}; rule A {'ok' if ra else 'violated'}, rule B {'ok' if rb else 'violated'}")
    json.dump(out, open(f'{HERE}/f120_eval.json', 'w'), indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else bool(o))


if __name__ == '__main__':
    main()
