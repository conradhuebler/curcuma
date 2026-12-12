#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q16 way 2; AI-generated, machine-run only, not reviewed).
"""Way-2 evaluation exactly as pre-registered (docs/REV_GFNFF_Q16_..._2026-12-22.md section 0):
tuning objective = within-element leave-one-out MAD (one constant per element) over the 69 tuning anions (35 PA + 14 hold-out 1 + 20 hold-out 2,
errors from the scorecard JSON of the arm, rows of f123_holdout3_predict.tuning, not retyped);
curve constraint for f_N = rise ratio of CH3NH- and (CH3)2N- in the factor-1.5 band (static b2 [+X] + V1a + Y);
f_N* = smallest tuning objective among grid values that meet the constraint; LOSO over the two N-C curves; f_P* = argmin tuning objective.
Test data (printed after the choice): hold-out 3 MAD ratio vs off (q16_pa_<label>.json), retained share of the V1a gain, the other curves.
usage: python3 q16_w2_eval.py [X|noX] > q16_w2_eval_<mode>.out"""
import importlib.util, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('f123p', f'{HERE}/../revgfnff_q2b_evb/f123_holdout3_predict.py'); P_ = importlib.util.module_from_spec(_s); _s.loader.exec_module(P_)
_c = importlib.util.spec_from_file_location('q16c', f'{HERE}/q16_curves_eval.py'); C_ = importlib.util.module_from_spec(_c); _c.loader.exec_module(C_)
MODE = sys.argv[1] if len(sys.argv) > 1 else 'X'
XA = '+X' if MODE == 'X' else ''
G = ['1.00', '1.05', '1.10', '1.15', '1.20', '1.25', '1.2896']
KJ = 4.184


def loo_mad(rows, col):
    res = []
    for e in sorted({r['el'] for r in rows}):
        v = np.array([r[col] for r in rows if r['el'] == e])
        if len(v) < 2: continue
        for i in range(len(v)): res.append(v[i] - (v.sum() - v[i]) / (len(v) - 1))
    return float(np.mean(np.abs(res))), len(res)


def main():
    P = print; pts = [(f, '1.00') for f in G] + [('1.00', f) for f in G[1:]]
    curves = json.load(open(f'{HERE}/q16_curves_w2_{MODE}.json'))
    g = json.load(open(f'{HERE}/q16_curves.json'))   # plain gfnff curves for the Q15 'inherited' rule
    for sp in g:
        if isinstance(g[sp], dict) and 'gfnff' in g[sp] and sp in curves: curves[sp]['gfnff'] = g[sp]['gfnff']
    arms = [f'b2{XA}+V1a+Y{fn}_{fp}' for fn, fp in pts]
    cev = C_.evaluate(curves, arms)
    T = {}
    for fn, fp in pts:
        lab = f'q16_w2_{MODE}_N{fn}_P{fp}'; rows, _ = P_.tuning(lab)
        tv, n = loo_mad(rows, 'v'); to, _ = loo_mad(rows, 'off')
        tn = loo_mad([r for r in rows if r['el'] == 'N'], 'v')[0]; tp = loo_mad([r for r in rows if r['el'] == 'P'], 'v')[0]
        h = json.load(open(f'{HERE}/q16_pa_{lab}.json'))
        arm = f'b2{XA}+V1a+Y{fn}_{fp}'
        T[(fn, fp)] = {'tune': tv, 'tune_off': to, 'n_loo': n, 'tune_N': tn, 'tune_P': tp, 'h3_ratio': h['criteria']['ratio'], 'h3_mad': h['criteria']['mad_v'],
                       'h3_mad_off': h['criteria']['mad_off'], 'h3_ci': h['ratio_ci95'], 'h3_perel': {e: v['ratio'] for e, v in h['criteria']['per_element'].items()},
                       'curves': {sp: cev[sp][arm]['ratio'] for sp in C_.ANION + C_.NEUTRAL if arm in cev[sp]},
                       'ok': {sp: (cev[sp][arm]['ok'], cev[sp][arm].get('fail')) for sp in C_.ANION + C_.NEUTRAL if arm in cev[sp]}}
    P(f'Way 2 scan, mode {MODE} (arm b2{XA} + V1a + rev_anion_bond_factor N:fN,P:fP); kcal/mol (kJ/mol = x 4.184)')
    P(f'tuning objective = within-element LOO MAD over the 69 tuning anions (n LOO = {T[pts[0]]["n_loo"]}); off (frozen b2) = {T[pts[0]]["tune_off"]:.2f}')
    P('\nTUNING DATA (used for the choice): f_N scan (f_P = 1.00) and f_P scan (f_N = 1.00)')
    P(f'{"fN":>6s} {"fP":>6s} {"LOO69":>7s} {"LOO_N":>6s} {"LOO_P":>6s} | curve ratio CH3NH- (CH3)2N- (tuning curves)')
    for k in pts:
        t = T[k]; P(f'{k[0]:>6s} {k[1]:>6s} {t["tune"]:7.2f} {t["tune_N"]:6.2f} {t["tune_P"]:6.2f} | {t["curves"]["ch3nh_m"]:.3f} {t["curves"]["me2n_m"]:.3f}')
    inb = lambda r: 1 / 1.5 <= r <= 1.5
    fn_pts = [(f, '1.00') for f in G]; fp_pts = [('1.00', f) for f in G]
    feas = [k for k in fn_pts if inb(T[k]['curves']['ch3nh_m']) and inb(T[k]['curves']['me2n_m'])]
    fN = min(feas, key=lambda k: T[k]['tune'])[0] if feas else None
    fP = min(fp_pts, key=lambda k: T[k]['tune'])[1]
    P(f'\nchoice: feasible f_N (both N-C anion curves in band) {[k[0] for k in feas]}; f_N* = {fN}; f_P* = {fP} (argmin tuning objective)')
    loso = {}
    for tr, te in (('ch3nh_m', 'me2n_m'), ('me2n_m', 'ch3nh_m')):
        fe = [k for k in fn_pts if inb(T[k]['curves'][tr])]
        ch = min(fe, key=lambda k: T[k]['tune'])[0] if fe else None
        r = T[(ch, '1.00')]['curves'][te] if ch else None
        loso[tr] = {'chosen': ch, 'test': te, 'test_ratio': r, 'test_ok': bool(r is not None and inb(r))}
        P(f'  LOSO: choose with {tr} -> f_N {ch}; test {te}: ratio {r:.3f} in band {loso[tr]["test_ok"]}')
    P('\nTEST DATA (not used for the choice): hold-out 3 (n = 20 N/P), element constants of each arm from its scorecard (69 tuning anions)')
    v1a = T[('1.00', '1.00')]
    P(f'{"fN":>6s} {"fP":>6s} {"MAD":>6s} {"ratio":>6s} {"95% CI":>15s} {"N":>6s} {"P":>6s} {"kept":>6s} | anion curves CH3NH- (CH3)2N- CH3PH- CH3O- CH3S- N2H3- vinylamide-')
    for k in pts:
        t = T[k]; kept = (t['h3_mad_off'] - t['h3_mad']) / (t['h3_mad_off'] - v1a['h3_mad'])
        cc = ' '.join(f'{t["curves"][s]:.2f}{"" if t["ok"][s][0] else ("i" if t["ok"][s][1] == "inherited" else "N")}' for s in ('ch3nh_m', 'me2n_m', 'ch3ph_m', 'ch3o_m', 'ch3s_m', 'n2h3_m', 'vinylamide_m'))
        P(f'{k[0]:>6s} {k[1]:>6s} {t["h3_mad"]:6.2f} {t["h3_ratio"]:6.3f} [{t["h3_ci"][0]:.3f}, {t["h3_ci"][1]:.3f}] {t["h3_perel"].get("N", float("nan")):6.3f} {t["h3_perel"].get("P", float("nan")):6.3f} {kept:6.3f} | {cc}')
    out = {'mode': MODE, 'fN': fN, 'fP': fP, 'loso': loso, 'scan': {f'{k[0]}_{k[1]}': v for k, v in T.items()}}
    if fN is not None:
        k = (fN, '1.00'); kp = ('1.00', fP)
        P(f'\nW1 at (f_N*, f_P*) = ({fN}, {fP}): N part from the f_N scan point ({fN}, 1.00) hold-out-3 N ratio {T[k]["h3_perel"]["N"]:.3f}, P part from (1.00, {fP}) P ratio {T[kp]["h3_perel"]["P"]:.3f};'
          ' the joint arm is run separately (q16_pa.py) when f_P* != 1.00')
    json.dump(out, open(f'{HERE}/q16_w2_eval_{MODE}.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
