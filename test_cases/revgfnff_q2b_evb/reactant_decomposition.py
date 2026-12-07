#!/usr/bin/env python3
# Claude Generated (Dec 6, 2026, RWP-Q). Decomposition of the SN2 reaction-energy error of the separated species.
# Status: AI-generated (🤖), machine-run (⚙️); human review pending. Report: docs/REV_GFNFF_REACTANT_ERROR_DECOMPOSITION_2026-12-06.md
#
# Exact isodesmic split of the identity-free SN2 reaction energy of the separated species:
#   R(X,Y): X- + CH3Y -> Y- + CH3X  =  P(X,Y): X- + HY -> Y- + HX   (proton exchange, charge-state energy)
#                                    + N(X,Y): CH3Y + HX -> HY + CH3X (neutral metathesis, C-X against H-X)
# Per group:  PA(X) = E(HX) - E(X-), MCA(X) = E(CH3X) - E(X-), D(X) = MCA - PA = E(CH3X) - E(HX)  (kcal/mol),
#   so R = MCA(X) - MCA(Y), P = PA(X) - PA(Y), N = D(X) - D(Y). PA and MCA miss E(H+), E(CH3+): their errors are
#   only defined up to one constant each (gauge: F = 0 as in Q1/Q2a). D misses E(C) + 2 E(H) of the free atoms in the
#   model (atoms are 0 in curcuma): also one constant, gauge F = 0. Pair reactions R, P, N are gauge free.
#   Sign: PA here is E(HX) - E(X-) as in the task = minus the proton affinity (likewise MCA).
# Halogens: the free atom has E = 0 in curcuma; E(HX) - E(X-) = -BDE(H-X) - IE(H) + EA(X), so error(PA) = error(EA) - error(BDE) (EA: CCSD(T)/aug-cc-pVQZ atom
#   table of Q0, iodine r2SCAN/def2-QZVPPD integer occupation; mixed with DLPNO -> a few kcal/mol uncertainty).
# Model term split: energy decomposition of curcuma -verbosity 3 (Bond, Angle, ..., Coulomb, CSR offset); Coulomb is split
#   from the printed last Phase-2 EEQ system: E_lin = -sum q_i x_i (electronegativity incl. CN term), E_hard =
#   1/2 sum A_ii q_i^2 (hardness + Gaussian self term), E_pair = sum_{i<j} A_ij q_i q_j; the sum is checked against the
#   printed Coulomb term (column 'coul_check').
# Data: _q0_orca (r2SCAN-3c geometries; DLPNO-CCSD(T)/aug-cc-pVTZ TightPNO single points; iodine aug-cc-pVTZ-PP + ECP;
#   HX from the P7 jobs A1h_mol_* added Dec 6, 2026).
# usage: python3 reactant_decomposition.py [--curcuma BIN] [--q0 DIR] [--jobs 4] > reactant_decomposition.out
import os, re, sys, json, argparse, tempfile, shutil, subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(f'{HERE}/../..')
KCAL = 627.509474
GROUPS = ['F', 'Cl', 'Br', 'I', 'OH', 'SH', 'CN', 'NH2', 'PH2']
HX = {'F': 'HF', 'Cl': 'HCl', 'Br': 'HBr', 'I': 'HI', 'OH': 'H2O', 'SH': 'H2S', 'CN': 'HCN', 'NH2': 'NH3', 'PH2': 'PH3'}
# 14 asymmetric DLPNO TS pairs + 4 iodine pairs of Q1/Q2b (tag a_b: a- + CH3b forward)
Q18 = ['Br_CN', 'Cl_Br', 'CN_Cl', 'F_Br', 'F_CN', 'F_Cl', 'F_SH', 'OH_Br', 'OH_Cl', 'OH_CN', 'OH_F', 'OH_SH', 'SH_Cl',
       'SH_CN', 'Cl_I', 'F_I', 'I_CN', 'I_OH']
VARIANTS = {'b2': ['-method', 'revgfnff'],
            'b2_csr': ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true'],   # built-in table = T3 (Br, I added)
            'gfnff': ['-method', 'gfnff'],
            'b0': ['-method', 'revgfnff', '-gfnff.rev_preset', 'b0'],
            'sqe': ['-method', 'revgfnff', '-gfnff.rev_charge_model', 'sqe'],
            # diagnostics for the neutral part N (Pauling ionic depth of the strength well, b1s/b2 preset: 8 kcal/mol, X-H excluded)
            'b2_ionic0': ['-method', 'revgfnff', '-gfnff.rev_well_strength_ionic', '0'],
            'b2_ionicH': ['-method', 'revgfnff', '-gfnff.rev_well_strength_ionic_h', 'true']}
TERMS = ['Bond', 'Angle', 'Dihedral', 'Inversion', 'sTors', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)',
         'Coulomb', 'H-bonds', 'X-bonds', 'ATM (3-body)', 'BATM', 'OverCoord']
EA_REF = {'F': ('ccsdt', 'ccsdt'), 'Cl': ('ccsdt', 'ccsdt'), 'Br': ('ccsdt', 'ccsdt'), 'I': ('r2qz_int', 'r2qz_int')}


def species(g):
    ion = f'A1n_ion_{g}' if g in ('NH2', 'PH2') else f'A1_ion_{g}'
    mol = f'A1n_mol_CH3{g}' if g in ('NH2', 'PH2') else f'A1_mol_CH3{g}'
    return {'ion': ion, 'mol': mol, 'hx': f'A1h_mol_{HX[g]}'}


def dlpno_id(sid):
    return ('X_dlpnoI_' if ('I' in sid.split('_')[-1] and sid.split('_')[-1] in ('I', 'CH3I', 'HI')) else 'X_dlpno_') + sid


def load(q0, jid):
    p = f'{q0}/jobs/{jid}/result.json'
    r = json.load(open(p)) if os.path.exists(p) else None
    return r if r and r.get('ok') else None


def inp_coords(path):
    L = open(path).read().split('* xyz')[1].splitlines()[1:]
    out = []
    for l in L:
        if l.strip() == '*':
            break
        out.append([float(v) for v in l.split()[1:4]])
    return np.array(out)


def parse_run(out):
    s = re.sub(r'\x1b\[[0-9;]*m', '', out)
    m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s)
    res = {'energy_eh': float(m.group(1)) if m else None}
    dec = s.split('Energy Decomposition')[-1] if 'Energy Decomposition' in s else ''
    for t in TERMS:
        mm = re.search(r'\n\[RESULT\]\s+' + re.escape(t) + r'\s+([+-]\d+\.\d+)', dec)
        res[t] = float(mm.group(1)) if mm else 0.0
    mm = re.search(r'charge_state_ref total: offset (\S+) Eh', s)
    res['CSR'] = float(mm.group(1)) if mm else 0.0
    # last Phase-2 EEQ system (A, x) and solution charges
    if 'Complete A matrix' in s and 'Phase 2 solution charges' in s:
        # the A/x block printed right before the last Phase-2 solution (later blocks can be Phase-1 re-solves)
        blk = s.split('Phase 2 solution charges')[-2].split('Complete A matrix')[-1]
        rows = re.findall(r'Row\s+\d+:([^\n]*)', blk.split('RHS')[0])
        A = np.array([[float(v) for v in r.split()] for r in rows])
        x = np.array([float(v) for v in re.findall(r'x\(\s*\d+\)\s*=\s*(\S+)', blk.split('RHS')[1].split('====')[0])])
        qs = s.split('Phase 2 solution charges')[-1]
        q = np.array([float(v) for v in re.findall(r'q\(\s*\d+\)\s*=\s*(\S+)', qs.split('sum =')[0])])
        n = len(q)
        if A.shape[0] >= n and len(x) >= n:
            A = A[:n, :n]; x = x[:n]
            res['coul_lin'] = float(-q @ x); res['coul_hard'] = float(0.5 * np.sum(np.diag(A) * q * q))
            res['coul_pair'] = float(0.5 * (q @ A @ q) - 0.5 * np.sum(np.diag(A) * q * q))
            res['q'] = q.tolist()
    res['sum_terms'] = sum(res[t] for t in TERMS) + res['CSR']
    if 'coul_lin' in res:
        res['coul_check'] = res['coul_lin'] + res['coul_hard'] + res['coul_pair'] - res['Coulomb']
    return res


def run_sp(binary, args, sym, xyz, charge, tmproot):
    d = tempfile.mkdtemp(prefix='rd_', dir=tmproot)
    try:
        open(f'{d}/s.xyz', 'w').write(f'{len(sym)}\n\n' + ''.join(f'{e} {a:.10f} {b:.10f} {c:.10f}\n' for e, (a, b, c) in zip(sym, xyz)))
        p = subprocess.run([binary, '-sp', 's.xyz', *args, '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '3'],
                           cwd=d, capture_output=True, text=True, timeout=600)
        r = parse_run(p.stdout + p.stderr); r['rc'] = p.returncode
        return r
    finally:
        shutil.rmtree(d, ignore_errors=True)


def gauge(d, ref='F'):
    return {g: d[g] - d[ref] for g in d}


def mad(v):
    v = np.array(list(v), float); return float(np.mean(np.abs(v))) if len(v) else float('nan')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', default=f'{REPO}/release_m/curcuma')
    ap.add_argument('--q0', default=os.path.abspath(f'{REPO}/../_q0_orca'))
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--cache', default=f'{HERE}/_decomp/cache.json')
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.cache), exist_ok=True)
    tmproot = os.path.join(os.path.dirname(a.cache), '_tmp'); os.makedirs(tmproot, exist_ok=True)

    # ---------------- reference data and geometries
    S, REF = {}, {}
    for g in GROUPS:
        for kind, sid in species(g).items():
            r = load(a.q0, sid); x = load(a.q0, dlpno_id(sid))
            if r is None or x is None:
                sys.exit(f'missing job {sid} or {dlpno_id(sid)}')
            sym = [t[0] for t in r['geometry']]; xyz = np.array([t[1:] for t in r['geometry']], float)
            dx = np.abs(inp_coords(f'{a.q0}/jobs/{dlpno_id(sid)}/inp.inp') - xyz).max()
            S[sid] = (sym, xyz, -1 if kind == 'ion' else 0, float(dx)); REF[sid] = x['energy_eh']
    print(f'species {len(S)}; max |DLPNO input - r2SCAN-3c geometry| = {max(v[3] for v in S.values()):.2e} A')
    # H-X: existing B2 r2SCAN-3c minima of HF, HCl, H2O against the new P7 ones (same keyword): consistency check
    for m in ('HF', 'HCl', 'H2O'):
        b, n_ = load(a.q0, f'B2_mol_{m}'), load(a.q0, f'A1h_mol_{m}')
        if b and n_:
            print(f'check r2SCAN-3c {m}: B2 {b["energy_eh"]:.8f} P7 {n_["energy_eh"]:.8f} diff {(n_["energy_eh"] - b["energy_eh"]) * KCAL:+.4f} kcal/mol')

    # ---------------- curcuma runs (cached per variant, species and argument list)
    cache = json.load(open(a.cache)) if os.path.exists(a.cache) else {}
    ck = lambda v, sid: f'{v}|{sid}|{" ".join(VARIANTS[v])}|{os.path.getmtime(a.curcuma):.0f}'
    todo = [(v, sid) for v in VARIANTS for sid in S if ck(v, sid) not in cache]
    with ThreadPoolExecutor(a.jobs) as ex:
        for (v, sid), r in zip(todo, ex.map(lambda t: run_sp(a.curcuma, VARIANTS[t[0]], *S[t[1]][:3], tmproot), todo)):
            cache[ck(v, sid)] = r
    json.dump(cache, open(a.cache, 'w'))
    E = {v: {sid: cache[ck(v, sid)] for sid in S} for v in VARIANTS}
    bad = [(v, s) for v in E for s in E[v] if E[v][s]['energy_eh'] is None or E[v][s]['rc'] != 0]
    print(f'curcuma runs {len(VARIANTS) * len(S)}, failed {len(bad)} {bad}')
    worst = max(abs(E[v][s]['sum_terms'] - E[v][s]['energy_eh']) for v in E for s in E[v])
    print(f'max |sum of printed terms + CSR - SP energy| = {worst:.2e} Eh')
    cc = [abs(E[v][s].get('coul_check', np.nan)) for v in E for s in E[v]]
    for v in E:
        c = [abs(E[v][s].get('coul_check', np.nan)) for s in E[v]]
        print(f'Coulomb split check {v}: max |lin+hard+pair - Coulomb| = {np.nanmax(c):.2e} Eh (n = {np.sum(~np.isnan(c))})')

    # ---------------- per-group quantities (kcal/mol)
    def q(src, g, kind):
        sp = species(g); e = (lambda sid: src[sid]) if src is REF else (lambda sid: src[sid]['energy_eh'])
        if kind == 'PA':
            return (e(sp['hx']) - e(sp['ion'])) * KCAL
        if kind == 'MCA':
            return (e(sp['mol']) - e(sp['ion'])) * KCAL
        return (e(sp['mol']) - e(sp['hx'])) * KCAL
    out = {'ref': {k: {g: q(REF, g, k) for g in GROUPS} for k in ('PA', 'MCA', 'D')}, 'err': {}}
    print('\n## DLPNO per-group values (kcal/mol; PA, MCA without E(H+), E(CH3+): absolute only up to the missing cation)')
    print('| group | ' + ' | '.join(GROUPS) + ' |'); print('|---' * (len(GROUPS) + 1) + '|')
    for k in ('PA', 'MCA', 'D'):
        r = gauge(out['ref'][k]) if k != 'D' else out['ref'][k]
        print(f'| {k}{" (rel. F)" if k != "D" else ""} | ' + ' | '.join(f'{r[g]:.1f}' for g in GROUPS) + ' |')
    for v in VARIANTS:
        out['err'][v] = {}
        for k in ('PA', 'MCA', 'D'):
            err = {g: q(E[v], g, k) - out['ref'][k][g] for g in GROUPS}
            out['err'][v][k] = err
    print('\n## Per-group errors, curcuma - DLPNO (kcal/mol), gauge F = 0 for every row (one constant per row is undefined)')
    print('| variant | quantity | ' + ' | '.join(GROUPS) + ' | spread (max-min) |'); print('|---' * (len(GROUPS) + 3) + '|')
    for v in VARIANTS:
        for k in ('MCA', 'PA', 'D'):
            e = gauge(out['err'][v][k])
            print(f'| {v} | {k} | ' + ' | '.join(f'{e[g]:+.1f}' for g in GROUPS) + f' | {max(e.values()) - min(e.values()):.1f} |')

    # ---------------- pair reactions R = P + N
    pairs_all = [(GROUPS[i], GROUPS[j]) for i in range(len(GROUPS)) for j in range(i + 1, len(GROUPS))]
    pairs_q18 = [tuple(t.split('_')) for t in Q18]
    print('\n## Pair reactions X- + CH3Y -> Y- + CH3X: error R = P + N (kcal/mol); MAD / median |.| / max |.| (n)')
    print('| variant | set | R | P (proton exchange) | N (neutral metathesis) | corr(P,N) | share var P / N / 2cov |'); print('|---' * 7 + '|')
    summ = {}
    for v in VARIANTS:
        for name, prs in (('Q18', pairs_q18), ('Q14 (no I)', [p for p in pairs_q18 if 'I' not in p]), ('all 36', pairs_all)):
            eP = np.array([out['err'][v]['PA'][x] - out['err'][v]['PA'][y] for x, y in prs])
            eN = np.array([out['err'][v]['D'][x] - out['err'][v]['D'][y] for x, y in prs])
            eR = eP + eN
            st = lambda z: f'{np.mean(np.abs(z)):.1f} / {np.median(np.abs(z)):.1f} / {np.max(np.abs(z)):.1f} ({len(z)})'
            vr = np.var(eR); sh = (np.var(eP) / vr, np.var(eN) / vr, 2 * np.cov(eP, eN, bias=True)[0, 1] / vr)
            print(f'| {v} | {name} | {st(eR)} | {st(eP)} | {st(eN)} | {np.corrcoef(eP, eN)[0, 1]:+.2f} | {sh[0]:.2f} / {sh[1]:.2f} / {sh[2]:+.2f} |')
            summ[f'{v}|{name}'] = {'R': eR.tolist(), 'P': eP.tolist(), 'N': eN.tolist(), 'pairs': ['_'.join(p) for p in prs]}
    out['pairs'] = summ
    print('\nQ18 per pair (b2_csr, the species of Q2b stage 2b): R / P / N')
    print('| pair | ' + ' | '.join(Q18) + ' |'); print('|---' * (len(Q18) + 1) + '|')
    s = summ['b2_csr|Q18']
    for k in ('R', 'P', 'N'):
        print(f'| {k} | ' + ' | '.join(f'{x:+.0f}' for x in s[k]) + ' |')

    # ---------------- halogens: EA / bond-energy split (free atom = 0 in curcuma)
    print('\n## Halogens: error(PA) = error(EA) - error(BDE(H-X)); error(MCA) = error(EA) - error(BDE(C-X)); gauge F = 0')
    ea = {}
    for X, (m1, m0) in EA_REF.items():
        rm, r0 = load(a.q0, f'B_atom_{X}_q-1_g_{m1}'), load(a.q0, f'B_atom_{X}_q+0_g_{m0}')
        ea[X] = (r0['energy_eh'] - rm['energy_eh']) * KCAL
    print('reference EA (kcal/mol): ' + ', '.join(f'{X} {ea[X]:.1f}' for X in ea) + ' (I: r2SCAN/def2-QZVPPD integer occupation)')
    print('| variant | X | model EA = -E(X-) | EA err | BDE(H-X) err | BDE(C-X) err | PA err | MCA err | D err |'); print('|---' * 9 + '|')
    hal = {}
    for v in VARIANTS:
        eaerr = {X: -E[v][f'A1_ion_{X}']['energy_eh'] * KCAL - ea[X] for X in ea}
        for X in ea:
            ge = lambda d: d[X] - d['F']
            e_ea = eaerr[X] - eaerr['F']; e_pa = ge(out['err'][v]['PA']); e_mca = ge(out['err'][v]['MCA'])
            hal[f'{v}|{X}'] = {'ea': e_ea, 'bde_hx': e_ea - e_pa, 'bde_cx': e_ea - e_mca}
            print(f'| {v} | {X} | {-E[v][f"A1_ion_{X}"]["energy_eh"] * KCAL:.1f} | {e_ea:+.1f} | {e_ea - e_pa:+.1f} | {e_ea - e_mca:+.1f} | '
                  f'{e_pa:+.1f} | {e_mca:+.1f} | {ge(out["err"][v]["D"]):+.1f} |')
    out['halogen_split'] = hal

    # ---------------- model term decomposition per group (model only; the reference has no terms)
    cols = ['Bond', 'Angle', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)', 'coul_lin', 'coul_hard', 'coul_pair',
            'H-bonds', 'X-bonds', 'BATM', 'OverCoord', 'CSR', 'rest']
    def terms(v, sid):
        r = E[v][sid]; d = {c: r.get(c, 0.0) for c in cols if c != 'rest'}
        if 'coul_lin' not in r:  # no split available: whole Coulomb into coul_pair column (flagged in the output)
            d['coul_lin'] = d['coul_hard'] = 0.0; d['coul_pair'] = r['Coulomb']
        d['rest'] = r['energy_eh'] - sum(d.values())
        return {c: d[c] * KCAL for c in cols}
    out['terms'] = {}
    for v in VARIANTS:
        out['terms'][v] = {}
        for k in ('PA', 'D', 'MCA'):
            rows = {}
            for g in GROUPS:
                sp = species(g); A_, B_ = {'PA': ('hx', 'ion'), 'D': ('mol', 'hx'), 'MCA': ('mol', 'ion')}[k]
                ta, tb = terms(v, sp[A_]), terms(v, sp[B_])
                rows[g] = {c: ta[c] - tb[c] for c in cols}
            out['terms'][v][k] = rows
    for v in ('b2', 'b2_csr', 'gfnff', 'b2_ionicH'):
        for k in ('PA', 'D'):
            rows = out['terms'][v][k]
            err = out['err'][v][k]; refk = out['ref'][k]
            gz = 'F'
            print(f'\n### {v}: model {k} by term, kcal/mol relative to F (gauge); error = sum - DLPNO')
            print('| group | ' + ' | '.join(c for c in cols if any(abs(rows[g][c]) > 0.05 for g in GROUPS)) + ' | model | DLPNO | error |')
            used = [c for c in cols if any(abs(rows[g][c]) > 0.05 for g in GROUPS)]
            print('|---' * (len(used) + 4) + '|')
            for g in GROUPS:
                sh = (lambda c: rows[g][c] - rows['F'][c]) if gz else (lambda c: rows[g][c])
                tot = sum(sh(c) for c in cols)
                rf = refk[g] - (refk['F'] if gz else 0)
                print(f'| {g} | ' + ' | '.join(f'{sh(c):+.1f}' for c in used) + f' | {tot:+.1f} | {rf:+.1f} | {tot - rf:+.1f} |')
    # error regression on single terms: which term's group variation tracks the error (n = 9 groups, 8 independent)
    print('\n## Which model term tracks the per-group error? Pearson r of (error) with (term difference), n = 9 groups; '
          'rms of error after removing that term\'s group variation (error - term + mean), gauge F for PA/MCA')
    for v in ('b2', 'b2_csr', 'gfnff', 'b2_ionic0', 'b2_ionicH'):
        for k in ('PA', 'D', 'MCA'):
            rows = out['terms'][v][k]; e = np.array([out['err'][v][k][g] - out['err'][v][k]['F'] for g in GROUPS])
            line = []
            for c in cols:
                t = np.array([rows[g][c] for g in GROUPS])
                if np.std(t) < 0.5:
                    continue
                rr = np.corrcoef(e, t)[0, 1]
                res = (e - t) - np.mean(e - t)
                line.append(f'{c} r {rr:+.2f} rms_after {np.sqrt(np.mean(res ** 2)):.1f}')
            print(f'- {v} {k}: rms(error - mean) {np.std(e):.1f}; ' + '; '.join(line))
    json.dump(out, open(f'{HERE}/_decomp/reactant_decomposition.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
