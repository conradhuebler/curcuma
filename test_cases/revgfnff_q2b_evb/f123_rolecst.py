#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 15, 2026, RWP-Q F1.23 follow-up; AI-generated, machine-run only, not reviewed). Offline, no new single point.
"""Role constant instead of element constants for the anion PA error, and alternative hold-out-3 criteria (version B of the PREREG).

Motivation (coordinator, Dec 15): the anion PA error carries one constant shared by every anion (missing E(H+) and the atom zero, F1.2),
so element constants (M0) absorb every element-uniform shift, including that of the hybridisation rule; the rule has no number, its value
lies in the cross-element consistency and the within-element spread. This script uses ONLY the tuning anions (35 training + 14 hold-out 1
+ 20 hold-out 2, all seen) and the model side of hold-out 3 on xtb geometries; no hold-out-3 reference exists.
 (1) LOO-MAD with one role constant (one parameter for all anions) and with element constants, per set (train 35, HO1, HO2, pooled 69),
     ratio arm/off with bootstrap 95 % (2000 draws, seed 20261215); sd ratios (global and pooled within element).
 (2) element means of the role-constant residuals per arm (C, N, O, P, S, halides): spread (max - min over N, O, P, S) and sd of the
     element means = cross-element consistency.
 (3) power of criterion versions in the hold-out-3 design (F1.17-type simulation, element biases + within-element noise, below).
Arms: off (b2), F122, V1a, V1b, V1b_lit (scorecard JSONs, test_cases/revgfnff_scorecard/, not tracked).
usage: python3 f123_rolecst.py > f123_rolecst.out   (writes f123_rolecst.json)
"""
import json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f123_holdout3_predict as HP  # noqa: E402  tuning(), sd_ratio(), spearman()

SEED = 20261215
ARMS = {'F122': 'f122_anion_hyb_fragcharge', 'V1a': 'f123_V1a', 'V1b': 'f123_V1b', 'V1b_lit': 'f123_V1b_lit'}
MAINEL = ('N', 'O', 'P', 'S')


def load():
    T = {}
    for arm, lab in ARMS.items():
        rows, _ = HP.tuning(lab); T[arm] = rows
    base = T['V1a']
    D = [{'label': r['label'], 'el': r['el'], 'set': r['set'], 'pa': r['pa_dlpno'], 'off': r['off']} for r in base]
    for arm, rows in T.items():
        assert all(abs(a['off'] - b['off']) < 1e-9 and a['label'] == b['label'] for a, b in zip(rows, base))
        for d, r in zip(D, rows): d[arm] = r['v']
    return D


def loo_role(y):
    y = np.asarray(y, float); n = len(y); return y - (y.sum() - y) / (n - 1)


def loo_elem(y, el):
    y = np.asarray(y, float); el = np.asarray(el); r = np.full(len(y), np.nan)
    for e in set(el):
        k = np.where(el == e)[0]
        if len(k) < 2: continue
        s = y[k].sum(); r[k] = y[k] - (s - y[k]) / (len(k) - 1)
    return r


def boot(a0, a1, B=2000, seed=SEED):
    a0 = np.abs(np.asarray(a0)); a1 = np.abs(np.asarray(a1)); ix = np.random.default_rng(seed).integers(0, len(a0), (B, len(a0)))
    q = a1[ix].mean(1) / a0[ix].mean(1); return [float(np.percentile(q, 2.5)), float(np.percentile(q, 97.5))]


def sd_global(m, y): return float(np.std(m) / np.std(y))


def part1(D, arms):
    out = {}
    print('(1) LOO-MAD, one role constant vs element constants (kcal/mol); ratio arm/off [bootstrap 95 %]; sd ratio global / within element')
    print('| set | n | arm | role LOO off -> arm (ratio [95 %]) | element LOO off -> arm (ratio) | sd global off -> arm | sd within off -> arm |')
    sets = {'train': ['train'], 'HO1': ['h1'], 'HO2': ['h2'], 'pooled69': ['train', 'h1', 'h2']}
    for sn, ss in sets.items():
        S = [d for d in D if d['set'] in ss]; el = [d['el'] for d in S]; pa = np.array([d['pa'] for d in S])
        r0 = loo_role([d['off'] for d in S]); e0 = loo_elem([d['off'] for d in S], el)
        for arm in arms:
            y = [d[arm] for d in S]; r1 = loo_role(y); e1 = loo_elem(y, el); k = ~np.isnan(e0)
            rr = np.mean(np.abs(r1)) / np.mean(np.abs(r0)); er = np.nanmean(np.abs(e1)) / np.nanmean(np.abs(e0))
            sg0 = sd_global(pa + [d['off'] for d in S], pa); sg1 = sd_global(pa + np.array(y), pa)
            sw0 = HP.sd_ratio(el, pa + [d['off'] for d in S], pa); sw1 = HP.sd_ratio(el, pa + np.array(y), pa)
            ci = boot(r0, r1)
            out[f'{sn}|{arm}'] = {'n': len(S), 'role_off': float(np.mean(np.abs(r0))), 'role_arm': float(np.mean(np.abs(r1))), 'role_ratio': float(rr),
                                  'role_ci': ci, 'elem_off': float(np.nanmean(np.abs(e0))), 'elem_arm': float(np.nanmean(np.abs(e1))),
                                  'elem_ratio': float(er), 'n_elem_loo': int(k.sum()), 'sd_global': [sg0, sg1], 'sd_within': [sw0, sw1]}
            print(f'| {sn} | {len(S)} | {arm} | {np.mean(np.abs(r0)):.2f} -> {np.mean(np.abs(r1)):.2f} ({rr:.3f} [{ci[0]:.2f}, {ci[1]:.2f}]) | '
                  f'{np.nanmean(np.abs(e0)):.2f} -> {np.nanmean(np.abs(e1)):.2f} ({er:.3f}) | {sg0:.2f} -> {sg1:.2f} | {sw0:.2f} -> {sw1:.2f} |')
    return out


def part2(D, arms):
    out = {}
    print('(2) element means of the role-constant residual (err - mean err over all 69 anions of the arm), pooled 69, kcal/mol')
    print('| arm | role c | C (n) | N | O | P | S | halides | range N,O,P,S | sd of N,O,P,S means | range incl. C |')
    for arm in ['off'] + arms:
        y = np.array([d[arm] for d in D]); c = y.mean(); el = np.array([d['el'] for d in D])
        mz = {}
        for e in ('C', 'N', 'O', 'P', 'S'):
            k = el == e; mz[e] = (float(y[k].mean() - c), int(k.sum()), float(y[k].std(ddof=1) / np.sqrt(k.sum())))
        kh = np.isin(el, ['F', 'Cl', 'Br', 'I']); mz['hal'] = (float(y[kh].mean() - c), int(kh.sum()), float(y[kh].std(ddof=1) / np.sqrt(kh.sum())))
        m4 = [mz[e][0] for e in MAINEL]; m5 = m4 + [mz['C'][0]]
        out[arm] = {'c_role': float(c), 'means': mz, 'range_NOPS': float(max(m4) - min(m4)), 'sd_NOPS': float(np.std(m4, ddof=1)),
                    'range_CNOPS': float(max(m5) - min(m5))}
        print(f"| {arm} | {c:.2f} | {mz['C'][0]:+.1f} ({mz['C'][1]}) | {mz['N'][0]:+.1f} ({mz['N'][1]}) | {mz['O'][0]:+.1f} ({mz['O'][1]}) | "
              f"{mz['P'][0]:+.1f} ({mz['P'][1]}) | {mz['S'][0]:+.1f} ({mz['S'][1]}) | {mz['hal'][0]:+.1f} ({mz['hal'][1]}) | "
              f"{out[arm]['range_NOPS']:.1f} | {out[arm]['sd_NOPS']:.1f} | {out[arm]['range_CNOPS']:.1f} |")
    print('   standard errors of the element means (off): ' + ', '.join(f"{e} {out['off']['means'][e][2]:.1f}" for e in ('C', 'N', 'O', 'P', 'S')))
    for e in MAINEL:
        print(f"   per set, element mean of the role residual off -> V1a / V1b ({e}): " + '; '.join(
            f"{s} " + ' / '.join(f"{np.mean([d[a] for d in D if d['set'] == s and d['el'] == e]) - np.mean([d[a] for d in D]):+.1f}"
                                for a in ('off', 'V1a', 'V1b')) for s in ('train', 'h1', 'h2') if any(d['set'] == s and d['el'] == e for d in D)))
    return out


# ------------------------------------------------------------------ criteria versions in the hold-out-3 design
def crit(el, y, p0, p1, version):
    """Counted criteria; residual r = pred - PA_DLPNO, pred = PA_model - c_role (version B*) or - c_Z (version A)."""
    el = np.asarray(el); r0 = p0 - y; r1 = p1 - y; m0 = np.mean(np.abs(r0)); m1 = np.mean(np.abs(r1)); ratio = m1 / m0
    rho = HP.spearman(p1, y)
    sw0 = HP.sd_ratio(el, p0, y); sw1 = HP.sd_ratio(el, p1, y)
    els = [e for e in MAINEL if np.sum(el == e) >= 4]
    b0 = [np.mean(r0[el == e]) for e in els]; b1 = [np.mean(r1[el == e]) for e in els]
    rng0 = max(b0) - min(b0); rng1 = max(b1) - min(b1)
    per_ok = all(np.mean(np.abs(r1[el == e])) <= 1.10 * np.mean(np.abs(r0[el == e])) for e in els)
    if version == 'A':        # as registered (c2 sd <= 1.4 is NOT realistic here: the simulated noise inflates the DLPNO spread)
        ok = ratio <= 0.85 and sw1 <= 1.4 and rho >= 0.5 and per_ok
    elif version == 'A2':     # element constants, c2 replaced by sd(V1) <= sd(off) within element
        ok = ratio <= 0.85 and sw1 <= sw0 and rho >= 0.5 and per_ok
    elif version == 'B':      # role constant primary, sd(V1) <= sd(off) within element, Spearman
        ok = ratio <= 0.85 and sw1 <= sw0 and rho >= 0.5
    elif version == 'B+range':
        ok = ratio <= 0.85 and sw1 <= sw0 and rho >= 0.5 and rng1 <= rng0
    elif version == 'B+elem':
        ok = ratio <= 0.85 and sw1 <= sw0 and rho >= 0.5 and per_ok
    return ok, ratio >= 1.12, ratio


def simulate(design, P0, P1, bias0, bias1, se, pool_by_el, lam, version, S=5000, seed=SEED, tau=None):
    """DLPNO_i = pred_off_i + lam d_i - b_Z - e_i, so r_off = -lam d + b + e and r_V1 = (1 - lam) d + b + e.
    Element bias b_Z: tau None -> (1 - lam) b_Z^off + lam b_Z^V1 of the tuning set, drawn with the standard error of the tuning element
    mean (the tuning cross-element pattern replicates; lam = 1: V1 fully right, lam = 0: off right up to its own tuning biases);
    tau given -> b_Z ~ N(0, tau) fresh per draw (the tuning pattern does not replicate; 'random-bias null' with lam = 0).
    e_i from the within-element LOO residuals of the V1 arm of element Z."""
    rng = np.random.default_rng(seed); el = np.array([d for d in design]); d = P1 - P0; ok = ref = 0; R = []
    for _ in range(S):
        if tau is None:
            b = {e: (1 - lam) * bias0[e] + lam * bias1[e] + rng.normal(0, se[e]) for e in set(el)}
        else:
            b = {e: rng.normal(0, tau) for e in set(el)}
        eps = np.array([b[z] + pool_by_el[z][rng.integers(0, len(pool_by_el[z]))] for z in el])
        y = P0 + lam * d - eps
        o, rf, rt = crit(el, y, P0, P1, version); ok += o; ref += rf; R.append(rt)
    return ok / S, ref / S, float(np.median(R))


def part3(D, H):
    out = {}
    print('(3) power of criterion versions, hold-out-3 design (model side on xtb geometries), 5000 draws, seed 20261215')
    sp = H['species']
    for arm in ('V1a', 'V1b'):
        y_off = np.array([d['off'] for d in D]); y_v = np.array([d[arm] for d in D]); el_t = np.array([d['el'] for d in D])
        c0, c1 = y_off.mean(), y_v.mean()
        bias0 = {e: float(y_off[el_t == e].mean() - c0) for e in MAINEL}; bias1 = {e: float(y_v[el_t == e].mean() - c1) for e in MAINEL}
        se = {e: float(y_v[el_t == e].std(ddof=1) / np.sqrt(np.sum(el_t == e))) for e in MAINEL}
        pool = {e: loo_elem(y_v[el_t == e], el_t[el_t == e]) for e in MAINEL}
        # element constants (version A) from the PREREG
        cz0 = H['constants']['off']; cz1 = H['constants'][arm]
        for nm, sel in (('n20 N+P', [s for s in sp if s['element'] in ('N', 'P')]), ('n30 all', sp)):
            if arm == 'V1b' and nm.startswith('n20'): continue
            el = [s['element'] for s in sel]
            PA0 = np.array([s['pa_model']['off'] for s in sel]); PA1 = np.array([s['pa_model'][arm] for s in sel])
            Pr0, Pr1 = PA0 - c0, PA1 - c1
            Pe0 = PA0 - np.array([cz0[e] for e in el]); Pe1 = PA1 - np.array([cz1[e] for e in el])
            dr = Pr1 - Pr0; de = Pe1 - Pe0
            print(f'  {arm} {nm}: mean |d| role {np.mean(np.abs(dr)):.1f} (mean d {np.mean(dr):+.1f}), element constants {np.mean(np.abs(de)):.1f}')
            tau = float(np.std([bias0[e] for e in MAINEL], ddof=1))
            for version in ('A', 'A2', 'B', 'B+range', 'B+elem'):
                for scen, lam, tz in (('true (lam 1)', 1.0, None), ('half (lam 0.5)', 0.5, None), ('null, tuning biases of off replicate (lam 0)', 0.0, None),
                                      (f'null, random element biases tau {tau:.1f} (lam 0)', 0.0, tau)):
                    if version in ('A', 'A2'):
                        # element constants: element biases are absorbed by c_Z; within-element noise only
                        z = {e: 0.0 for e in MAINEL}
                        if tz is not None: continue
                        p, r, med = simulate(el, Pe0, Pe1, z, z, z, pool, lam, version)
                    else:
                        p, r, med = simulate(el, Pr0, Pr1, bias0, bias1, se, pool, lam, version, tau=tz)
                    out[f'{arm}|{nm}|{version}|{scen}'] = {'P_carries': p, 'P_refuted': r, 'median_ratio': med}
                    print(f'    version {version:8s} {scen:48s}: P(carries) {p:.3f}, P(ratio >= 1.12) {r:.3f}, median ratio {med:.3f}')
        out[f'{arm}|bias'] = {'off': bias0, 'v': bias1, 'se': se}
    return out


def main():
    D = load(); arms = list(ARMS)
    print(f'F1.23 follow-up: role constant, {len(D)} tuning anions (seen), arms off + {arms}. kcal/mol (kJ/mol = x 4.184).')
    o = {'part1': part1(D, arms), 'part2': part2(D, arms)}
    H = json.load(open(f'{HERE}/f123_holdout3_predict.json'))
    o['part3'] = part3(D, H)
    # P(sd_within(V1) <= sd_within(off)) in hold-out-sized draws of the 34 seen hold-out-1/2 anions (paired, same species both arms)
    rng = np.random.default_rng(SEED); Hs = [d for d in D if d['set'] in ('h1', 'h2')]
    print("P(sd within element of the V1 arm <= that of off), 4000 paired draws of the seen hold-out anions in the hold-out-3 composition:")
    for arm in ('V1a', 'V1b'):
        for comp in ({'N': 12, 'P': 8}, {'N': 12, 'P': 8, 'O': 5, 'S': 5}):
            ok = 0
            for _ in range(4000):
                el, m0, m1, y = [], [], [], []
                for e, k in comp.items():
                    c = [d for d in Hs if d['el'] == e]
                    for j in rng.integers(0, len(c), k):
                        el.append(e); y.append(c[j]['pa']); m0.append(c[j]['pa'] + c[j]['off']); m1.append(c[j]['pa'] + c[j][arm])
                ok += HP.sd_ratio(el, m1, y) <= HP.sd_ratio(el, m0, y)
            print(f'  {arm} {comp}: {ok / 4000:.3f}'); o[f'P_sd_le|{arm}|{sum(comp.values())}'] = ok / 4000
    # ORCA cost per variant (scaled from hold-out 2: 23.2 core hours, by sum heavy^3 / sum atoms^3 of the structures)
    import glob
    def size(tags):
        h = a = 0
        for t in tags:
            L = open(f'{HERE}/f123_holdout3/{t}/sp/s.xyz').read().split('\n'); n = int(L[0]); el = [l.split()[0] for l in L[2:2 + n]]
            h += sum(x != 'H' for x in el) ** 3; a += n ** 3
        return h, a
    ref = (4832, 90776)
    for nm, sel in (('n30 all', H['species']), ('n20 N+P', [s for s in H['species'] if s['element'] in ('N', 'P')])):
        tags = [f"{HP.key(s['label'])}_{x}" for s in sel for x in ('A', 'HA')]; h, a = size(tags)
        lo, hi = 23.2 * h / ref[0], 23.2 * a / ref[1]
        print(f'ORCA cost {nm}: {len(tags)} structures, {2 * len(tags)} jobs, {lo:.0f}-{hi:.0f} core hours ({lo / 8:.1f}-{hi / 8:.1f} h wall at 8 parallel jobs)')
        o[f'cost|{nm}'] = [lo, hi, len(tags)]
    json.dump(o, open(f'{HERE}/f123_rolecst.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
