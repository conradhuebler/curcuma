#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP-Q F1.25 part C; AI-generated, machine-run only, not reviewed).
"""F1.25 part C: opt-in bundles on top of V1a, each through scripts/revgfnff_scorecard.py (all axes + --with-md) against the
frozen base b2 (/tmp/curcuma_frozen_f113, md5 a8c2bedf), then one side-by-side table (f125_scorecard.out/.json).

Variants (all with -method revgfnff; V1a = rev_anion_hyb_protonated true + rev_anion_hyb_elements N,P):
  C0 V1a | C1 + react_undo_energy_consistent | C2 + rev_charge_state_ref (built-in table) | C3 + CSR + undo
  C4 + rev_well_ionic_xh (Q5-B) | C5 + react_frag_proton_window_cross (Q5-A; acts only in react, i.e. axes pt and md)
usage: systemd-run --user --scope -p MemoryMax=16G python3 f125_scorecard.py [--run] [--jobs 6] > f125_scorecard.out
  S1/S2/S4/S5 = the single switch of C1/C2/C4/C5 without V1a (added after the C runs, for the interaction table)
  --run   run the scorecards (skips a variant whose test_cases/revgfnff_scorecard/f125_<C>.json exists); without it only the table.
"""
import argparse, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
SC = f'{REPO}/test_cases/revgfnff_scorecard'
V1A = '-method revgfnff -gfnff.rev_anion_hyb_protonated true -gfnff.rev_anion_hyb_elements N,P'
UNDO = '-gfnff.react_undo_energy_consistent true'
CSR = '-gfnff.rev_charge_state_ref true'
VARS = {'C0': V1A, 'C1': f'{V1A} {UNDO}', 'C2': f'{V1A} {CSR}', 'C3': f'{V1A} {CSR} {UNDO}',
        'C4': f'{V1A} -gfnff.rev_well_ionic_xh true', 'C5': f'{V1A} -gfnff.react_frag_proton_window_cross true'}
# single switches without V1a (added after the C runs, to read the pairwise interaction V1a x switch)
SINGLES = {'S1': f'-method revgfnff {UNDO}', 'S2': f'-method revgfnff {CSR}', 'S4': '-method revgfnff -gfnff.rev_well_ionic_xh true',
           'S5': '-method revgfnff -gfnff.react_frag_proton_window_cross true'}
KJ = 4.184


def run(jobs):
    for c, fl in {**VARS, **SINGLES}.items():
        if os.path.exists(f'{SC}/f125_{c}.json'): continue
        with open(f'{HERE}/f125_sp/scorecard_{c}.log', 'w') as lf:
            subprocess.run([sys.executable, f'{REPO}/scripts/revgfnff_scorecard.py', '--binary', f'{REPO}/release_m/curcuma', '--flags', fl,
                            '--label', f'f125_{c}', '--jobs', str(jobs), '--with-md'], stdout=lf, stderr=subprocess.STDOUT, check=False)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--run', action='store_true'); ap.add_argument('--jobs', type=int, default=6)
    a = ap.parse_args()
    os.makedirs(f'{HERE}/f125_sp', exist_ok=True)
    if a.run: run(a.jobs)
    table()


def metrics(o):
    """numbers per axis (kcal/mol unless noted); base and variant."""
    A = o['axes']; m = {}
    for arm in ('base', 'var'):
        x = {}
        if 'pa' in A:
            a = A['pa']['anion'][arm]; x['PA an LOO'] = a['loo']; x['PA an sd ratio'] = a['sd']; x['PA cat LOO'] = A['pa']['cation'][arm]['loo']
            x['series N gap'] = a['series_N']['gap']; x['series O gap'] = a['series_O']['gap']
        if 'holdout' in A:
            for h in ('h1', 'h2'): x[f'HO{h[1]} MAD'] = A['holdout'][h]['mad'][arm]
        if 'sentinel' in A:
            for k, v in A['sentinel'].items(): x[f'MAD {k}'] = v[f'mad_{arm}']
        if 'pt' in A:
            for d in ('fwd', 'bwd'): x[f'PT {d} max step'] = A['pt'][d]['max_step'][arm]; x[f'PT {d} med rms'] = A['pt'][d]['median_rms'][arm]
        if 'md' in A and 'skipped' not in A['md']:
            x['NVE drift (kcal/mol/ps)'] = A['md'][arm]['median_drift']; x['NVE undo (median)'] = A['md'][arm]['median_undo']
        if 'sugar' in A: x['sugar train rho'] = A['sugar'][arm]['train']['spearman']; x['sugar test rho'] = A['sugar'][arm]['test']['spearman']
        m[arm] = x
    return m


# lower is better for every key except these (higher is better); 'n' keys are counts
HIGHER = ('sugar train rho', 'sugar test rho', 'NVE drift (kcal/mol/ps)')
UNITLESS = ('PA an sd ratio', 'sugar train rho', 'sugar test rho', 'NVE undo (median)', 'NVE drift (kcal/mol/ps)')


def no_worse(o):
    """operator rules (task, Dec 16): PA (anion + cation LOO, hold-outs) not worse, sentinels +1.0 at most, PT steps not larger
    (+0.01 tolerance of the scorecard), NVE drift not worse, neutrals bitwise. Returns (all ok, list of failures, list of gains)."""
    A = o['axes']; bad, good = [], []
    m = metrics(o); b, v = m['base'], m['var']
    for k in ('PA an LOO', 'PA cat LOO', 'HO1 MAD', 'HO2 MAD'):
        if v[k] > b[k] + 1e-9: bad.append(f'{k} {b[k]:.2f}->{v[k]:.2f}')
        elif v[k] < b[k] - 1e-9: good.append(f'{k} {b[k]:.2f}->{v[k]:.2f}')
    for s, x in A['sentinel'].items():
        if not x['counted']: continue
        d = x['mad_var'] - x['mad_base']
        if d > 1.0: bad.append(f'{s} {d:+.2f}')
        elif d < -1e-6: good.append(f'{s} {d:+.2f}')
    for d in ('fwd', 'bwd'):
        for n in A['pt']['systems']:
            bb, vv = A['pt']['systems'][n][d]['base'].get('max_step'), A['pt']['systems'][n][d]['var'].get('max_step')
            if bb is None or vv is None: bad.append(f'PT {n} {d} failed'); continue
            if vv > bb + 0.01: bad.append(f'PT {n} {d} step {bb:.2f}->{vv:.2f}')
            elif vv < bb - 0.01: good.append(f'PT {n} {d} step {bb:.2f}->{vv:.2f}')
    if 'NVE drift (kcal/mol/ps)' in v:
        db = v['NVE drift (kcal/mol/ps)'] - b['NVE drift (kcal/mol/ps)']
        if db < 0: bad.append(f'NVE drift {b["NVE drift (kcal/mol/ps)"]:+.2f}->{v["NVE drift (kcal/mol/ps)"]:+.2f}')
        elif db > 0: good.append(f'NVE drift {b["NVE drift (kcal/mol/ps)"]:+.2f}->{v["NVE drift (kcal/mol/ps)"]:+.2f}')
    bw = A['bitwise']; nd = len(bw['neutral_diff']) + len(bw['all975_neutral_diff']) + len(bw.get('sugar_neutral_diff', []))
    if nd: bad.append(f'neutrals not bitwise ({len(bw["neutral_diff"])} Q5, {len(bw["all975_neutral_diff"])} of 975-set, {len(bw.get("sugar_neutral_diff", []))} sugar)')
    return not bad, bad, good


def table():
    O = {c: json.load(open(f'{SC}/f125_{c}.json')) for c in VARS if os.path.exists(f'{SC}/f125_{c}.json')}
    if not O: print('no scorecards yet'); return
    P = print
    for c, o in O.items():
        P(f'{c}: flags {" ".join(o["arms"]["var"]["flags"]) if isinstance(o["arms"]["var"].get("flags"), list) else o["arms"]["var"].get("flags")}; '
          f'binary md5 {o["arms"]["var"].get("md5")}; base md5 {o["arms"]["base"].get("md5")}')
    M = {c: metrics(o) for c, o in O.items()}; keys = list(next(iter(M.values()))['base'].keys())
    P('\nside by side (kcal/mol, kJ/mol in brackets; sd ratio, rho, undo counts and drift unitless or per ps); base = b2 frozen a8c2bedf')
    P(f'{"axis":26s} {"base":>16s} ' + ' '.join(f'{c:>16s}' for c in O))
    for k in keys:
        b = M[next(iter(M))]['base'][k]
        f = (lambda x: f'{x:.3f}') if k in UNITLESS else (lambda x: f'{x:.2f} ({x * KJ:.1f})')
        P(f'{k:26s} {f(b):>16s} ' + ' '.join(f'{f(M[c]["var"][k]) if k in M[c]["var"] else "n/a":>16s}' for c in O))
    P('bitwise (variant vs base, md5 energy+gradient): Q5 neutral/cation/anion diff counts; 975-set neutrals; sugar')
    for c, o in O.items():
        bw = o['axes']['bitwise']; P(f'  {c}: {len(bw["neutral_diff"])}/{bw["n_neutral"]}  {len(bw["cation_diff"])}/{bw["n_cation"]}  {len(bw["anion_diff"])}/{bw["n_anion"]}  '
                                     f'975-neutral {len(bw["all975_neutral_diff"])}/{bw["all975_neutral_n"]}  sugar {len(bw.get("sugar_neutral_diff", []))}; summary {o["summary"]}')
    P('\nrule check (no axis worse than base and at least one better):')
    for c, o in O.items():
        ok, bad, good = no_worse(o); P(f'  {c}: {"CANDIDATE" if ok and good else "no"}; worse: {bad or "none"}; better: {good or "none"}')
    if all(c in M for c in ('C0', 'C1', 'C2', 'C3')):
        P('\ninteraction C3 (CSR + undo): (C3 - C0) - [(C1 - C0) + (C2 - C0)] per axis (0 = additive), only axes where any of C1-C3 moved')
        for k in keys:
            x = {c: M[c]['var'][k] for c in ('C0', 'C1', 'C2', 'C3')}
            if max(abs(x[c] - x['C0']) for c in x) < 1e-9: continue
            P(f'  {k:26s} C1-C0 {x["C1"] - x["C0"]:+9.3f}  C2-C0 {x["C2"] - x["C0"]:+9.3f}  C3-C0 {x["C3"] - x["C0"]:+9.3f}  interaction {(x["C3"] - x["C0"]) - (x["C1"] - x["C0"]) - (x["C2"] - x["C0"]):+9.3f}')
    S = {c: metrics(json.load(open(f'{SC}/f125_{c}.json'))) for c in SINGLES if os.path.exists(f'{SC}/f125_{c}.json')}
    if S and 'C0' in M:
        P('\ninteraction V1a x switch: (C_k - base) - [(C0 - base) + (S_k - base)] (0 = additive); S_k = switch k alone; axes where anything moved')
        for k in keys:
            b = M['C0']['base'][k]; rows = []
            for i in ('1', '2', '4', '5'):
                if f'S{i}' not in S or f'C{i}' not in M: continue
                c, sg, c0 = M[f'C{i}']['var'][k], S[f'S{i}']['var'][k], M['C0']['var'][k]
                rows.append((i, sg - b, c - b, (c - b) - (c0 - b) - (sg - b)))
            if all(abs(r[1]) < 1e-9 and abs(r[2]) < 1e-9 for r in rows) and abs(M['C0']['var'][k] - b) < 1e-9: continue
            P(f'  {k:26s} V1a {M["C0"]["var"][k] - b:+8.3f} | ' + ' | '.join(f'k={i}: alone {a:+8.3f} with V1a {c:+8.3f} int {x:+8.3f}' for i, a, c, x in rows))
        for c in S:
            o = json.load(open(f'{SC}/f125_{c}.json')); ok, bad, good = no_worse(o)
            P(f'  {c} alone ({" ".join(o["arms"]["var"]["flags"]) if isinstance(o["arms"]["var"]["flags"], list) else o["arms"]["var"]["flags"]}): '
              f'{"CANDIDATE" if ok and good else "no"}; worse {len(bad)}, better {len(good)}; summary {o["summary"]}')
    json.dump({c: {'metrics': M[c], 'rule': dict(zip(('ok', 'worse', 'better'), no_worse(o)))} for c, o in O.items()},
              open(f'{HERE}/f125_scorecard.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
