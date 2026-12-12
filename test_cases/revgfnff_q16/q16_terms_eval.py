#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q16 way 1, step 1; AI-generated, machine-run only, not reviewed).
"""Evaluation of q16_terms.json. Rise (Q15 metric M1) = E(1.25) - min E(f <= 1.25), per arm (total) and split by term:
term rise = E_term(1.25) - E_term(f*) with f* the frame of the arm's own minimum, so the term rises add up to the total rise.
The stretched-bond well (WELLDUMP) is split off the Bond row ('well*' = stretched bond, 'bond_rest' = all other bonds).
Also the shape between 1.15 and 1.25 (E(1.25) - E(1.15)) and an offline split of the stretched well into r0 / form / depth parts.
usage: python3 q16_terms_eval.py > q16_terms_eval.out   (writes q16_terms_eval.json)"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K = 627.5094740631
F = np.round(np.arange(0.90, 1.6001, 0.05), 2)
I125, I115, I100 = 7, 5, 2
ORDER = ['ch3nh_m', 'ch3nh2', 'ch3ph_m', 'ch3ph2', 'ch3o_m', 'ch3oh', 'ch3s_m', 'ch3sh', 'me2n_m', 'me2nh', 'n2h3_m', 'n2h4', 'vinylamide_m', 'vinylamine']
TERMS = ['well*', 'bond_rest', 'Angle', 'Dihedral', 'Inversion', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)', 'Coulomb', 'H-bonds', 'BATM', 'OverCoord']


def series(fr):
    E = np.array([x['rows']['Total'] for x in fr]) * K
    T = {}
    for t in TERMS[2:]: T[t] = np.array([x['rows'].get(t, 0.0) for x in fr]) * K
    T['well*'] = np.array([(x['stretched']['E'] if x['stretched'] else 0.0) for x in fr]) * K
    T['bond_rest'] = np.array([x['rows']['Bond'] for x in fr]) * K - T['well*']
    rest = E - sum(T.values()); T['other'] = rest
    return E, T


def main():
    d = json.load(open(f'{HERE}/q16_terms.json')); ref = json.load(open(f'{HERE}/../revgfnff_q15/q15_ref.json'))['species']
    out = {}; P = print
    arms = [a for a in d[ORDER[0]]]
    P('Q16 way 1 step 1: rise to 1.25 Re (kcal/mol), static, fresh -sp per frame; n = 1 curve per cell')
    P('Total rise per arm (DLPNO first); bracket = E(1.25) - E(1.15) (negative = turnover)')
    P(f'{"species":13s} {"DLPNO":>12s} ' + ' '.join(f'{a:>14s}' for a in arms))
    for sp in ORDER:
        Er = np.array(ref[sp]['E']) * K; rr = Er[I125] - Er[:I125 + 1].min()
        line = f'{sp:13s} {rr:6.1f}({Er[I125]-Er[I115]:4.1f}) '
        out[sp] = {'DLPNO': {'rise': rr, 'd115_125': Er[I125] - Er[I115]}}
        for a in arms:
            E, T = series(d[sp][a]); k = int(np.argmin(E[:I125 + 1])); r = E[I125] - E[k]
            out[sp][a] = {'rise': r, 'kmin': k, 'd115_125': E[I125] - E[I115], 'terms': {t: float(v[I125] - v[k]) for t, v in T.items()},
                          'terms115_125': {t: float(v[I125] - v[I115]) for t, v in T.items()},
                          'well': [x['stretched'] for x in d[sp][a]]}
            line += f'{r:7.1f}({E[I125]-E[I115]:5.1f})'
        P(line)
    P('\nTerm split of the rise, b2 vs gfnff (term(1.25) - term(f_min of the arm)); "well*" = the stretched bond alone')
    for sp in ORDER:
        P(f'\n{sp}: rise gfnff {out[sp]["gfnff"]["rise"]:.1f}, b2 {out[sp]["b2"]["rise"]:.1f}, DLPNO {out[sp]["DLPNO"]["rise"]:.1f}; f_min b2 {F[out[sp]["b2"]["kmin"]]:.2f}')
        P(f'  {"term":20s} {"gfnff":>8s} {"b2":>8s} {"b2-gfnff":>9s} | 1.15->1.25: {"gfnff":>7s} {"b2":>7s}')
        for t in TERMS + ['other']:
            g = out[sp]['gfnff']['terms'][t]; b = out[sp]['b2']['terms'][t]
            g2 = out[sp]['gfnff']['terms115_125'][t]; b2 = out[sp]['b2']['terms115_125'][t]
            if max(abs(g), abs(b), abs(g2), abs(b2)) < 0.05: continue
            P(f'  {t:20s} {g:8.2f} {b:8.2f} {b - g:9.2f} | {"":11s} {g2:7.2f} {b2:7.2f}')
    P('\nRise change against b2 when one rule/preset part is taken back (arm - b2), kcal/mol')
    P(f'{"species":13s} ' + ' '.join(f'{a:>10s}' for a in arms if a != 'b2'))
    for sp in ORDER:
        P(f'{sp:13s} ' + ' '.join(f'{out[sp][a]["rise"] - out[sp]["b2"]["rise"]:10.2f}' for a in arms if a != 'b2'))
    # offline split of the stretched well at 1.25 vs 1.00 (same frames): gfnff Gaussian with its own r0; Gaussian with the b2 r0;
    # b2 actual. Parts: r0 = G(r0_b2) - G(r0_gfnff); form+depth = b2_well - G(r0_b2).
    P('\nStretched well alone, rise from f = 1.00 to 1.25 (kcal/mol): gfnff Gaussian | Gaussian at the b2 r0 (offline) | b2 well;'
      ' r0 part = col2 - col1, form/depth part = col3 - col2; r0 at 1.00 / 1.25 (Bohr) gfnff, b2')
    for sp in ORDER:
        wg = out[sp]['gfnff']['well']; wb = out[sp]['b2']['well']
        if not (wg[I100] and wb[I100] and wg[I125] and wb[I125]):
            P(f'  {sp:13s} stretched bond not in the static bond list at f = 1.25 (topology cut)'); continue
        G = lambda w, r0: w['fc'] * np.exp(-w['alpha'] * (w['r'] - r0) ** 2)
        g = (wg[I125]['E'] - wg[I100]['E']) * K
        gb = (G(wg[I125], wb[I125]['r0']) - G(wg[I100], wb[I100]['r0'])) * K
        bb = (wb[I125]['E'] - wb[I100]['E']) * K
        P(f'  {sp:13s} {g:7.2f} {gb:7.2f} {bb:7.2f}   r0 {gb - g:+7.2f}  form/depth {bb - gb:+7.2f}   r0 gfnff {wg[I100]["r0"]:.3f}/{wg[I125]["r0"]:.3f} b2 {wb[I100]["r0"]:.3f}/{wb[I125]["r0"]:.3f}'
          f'  fc g/b2 {wg[I125]["fc"]:.4f}/{wb[I125]["fc"]:.4f} form {wb[I125]["form"]}')
    json.dump(out, open(f'{HERE}/q16_terms_eval.json', 'w'), indent=0)


if __name__ == '__main__':
    main()
