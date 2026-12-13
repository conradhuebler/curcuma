#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q Q27 M2/M3; AI-generated, measurement only).
"""M2/M3 of test_cases/revgfnff_q27/PREREG.md: stage-1 (s1) and stage-1b (R0+R2+R3) VB diabats, plain b2 and the coded EVB
(-gfnff.rev_vb_evb true, built-in table) on the Q0 SN2 set, recomputed in both arms with the current binary:
  OLD = revgfnff + -gfnff.rev_well_tail_match_skip_h false,  NEW = revgfnff (preset b2 incl. skip_h).
Structures, atoms, CSR T3 arguments and reference handling are those of test_cases/revgfnff_q2b_evb/ (imported read-only:
q2b_diabats, q2b_evb, q2b_vb); no cached Dec-5/6 energies enter. Cache: q27_m2_cache.json (this directory).
Offline secondary (labelled): h_Z recalibrated per arm by the stage-2 rule on that arm's EVB-instance diabats."""
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q2B = os.path.normpath(f'{HERE}/../revgfnff_q2b_evb')
sys.path.insert(0, Q2B)
sys.argv = sys.argv[:1]                      # q2b_vb parses sys.argv at import
import q2b_diabats as D, q2b_evb as M, q2b_vb as V   # noqa: E402

K = 627.509474
KJ = 4.184
BIN = os.environ.get('Q27_BIN', D.BIN)
ARMS = {'OLD': ['-gfnff.rev_well_tail_match_skip_h', 'false'], 'NEW': []}
R023 = ['-gfnff.rev_frag_soft_charge', 'false', '-gfnff.rev_vb_contact_rep', 'true', '-gfnff.rev_vb_bond_dissoc', 'true']
LINE = re.compile(r'rev_vb_evb: E_A (-?\d+\.\d+) E_B (-?\d+\.\d+) H12 (-?\d+\.\d+) Eh, c_A\^2 (\S+), g (\S+), s_Nu \+ s_X (\S+), E (-?\d+\.\d+) Eh')
P = json.load(open(f'{Q2B}/q2b_evb_stage2_params.json'))


def args_of(kind, n):
    if kind == 'b2':
        return list(D.ARGS['b2'])
    c, nu, x = V.atoms_of(n)
    at = ['-gfnff.rev_vb_atoms', f'{c},{nu},{x}']
    if kind == 'evb':
        return ['-method', 'revgfnff', '-gfnff.rev_vb_evb', 'true', *D.CSR, *at]
    var, dia = kind.split('_')            # s1_A, r023_B
    return ['-method', 'revgfnff', '-gfnff.rev_vb_diabat', dia, *D.CSR, *(R023 if var == 'r023' else []), *at]


def run(job):
    arm, kind, n = job
    sym, xyz, ch = M.S[n]
    d = tempfile.mkdtemp(prefix='m2_', dir=f'{HERE}/runs_m2')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
        cmd = [BIN, '-sp', 's.xyz', *args_of(kind, n), *ARMS[arm], '-charge', str(ch), '-gfnff.cache_topology', 'false',
               '-no_bmt', '-threads', '1', '-verbosity', '2']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', out)
        r = {'E': float(m.group(1)) if m else None}
        if kind == 'evb':
            L = LINE.findall(out)
            if L:
                v = [float(t.rstrip(',')) for t in L[-1]]
                r.update({'E': v[6], 'EA': v[0], 'EB': v[1], 'H': v[2], 'cA2': v[3], 'g': v[4], 'sig': v[5]})
            else:
                r['E'] = None
        if r['E'] is None:
            r['tail'] = out[-600:]
        return '|'.join(job), r
    finally:
        shutil.rmtree(d, ignore_errors=True)


def compute():
    os.makedirs(f'{HERE}/runs_m2', exist_ok=True)
    cpath = f'{HERE}/q27_m2_cache.json'
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    b2names = sorted(k.split('|', 1)[1] for k in M.R if k.startswith('b2|'))
    names = V.names()
    jobs = [(a, 'b2', n) for a in ARMS for n in b2names]
    jobs += [(a, k, n) for a in ARMS for n in names for k in ('s1_A', 's1_B', 'r023_A', 'r023_B', 'evb')]
    todo = [j for j in jobs if '|'.join(j) not in cache]
    print(f'{len(jobs)} jobs, {len(todo)} to run, binary {BIN}', flush=True)
    with ThreadPoolExecutor(8) as ex:
        for k, (key, r) in enumerate(ex.map(run, todo)):
            cache[key] = r
            if k % 200 == 199:
                json.dump(cache, open(cpath, 'w'))
    json.dump(cache, open(cpath, 'w'))
    bad = [k for k in (('|'.join(j)) for j in jobs) if cache[k]['E'] is None]
    print('failed:', len(bad), bad[:10])
    return cache, names, b2names


def table(cache, arm, var):
    """route this arm's energies into q2b_evb.build (dA/dB/b2 keys)"""
    M.R.clear(); M.FALLBACK.clear()
    for k, r in cache.items():
        a, kind, n = k.split('|')
        if a != arm:
            continue
        if kind == 'b2':
            M.R[f'b2|{n}'] = {'E': r['E'], 'O': 0.0, 'groups_ok': None}
        elif kind in (f'{var}_A', f'{var}_B'):
            M.R[('dA' if kind.endswith('A') else 'dB') + '|' + n] = {'E': r['E'], 'O': 0.0, 'groups_ok': True}
    return M.build(True)


def stats(x):
    x = np.asarray(x, float)
    return f'MAD {np.mean(np.abs(x)):.2f} / mean {np.mean(x):+.2f} / max|.| {np.max(np.abs(x)):.1f} (n = {len(x)})'


def diabat_report(cache, arm, var):
    T = table(cache, arm, var)
    nphys = ntot = same = 0; gap = []; bind = []; fails = []
    for k, o in sorted(T.items()):
        for c in o['cplx']:
            reactant = c['sa'] > c['sb']
            Ep, Eo = (c['EA'], c['EB']) if reactant else (c['EB'], c['EA'])
            ntot += 1; nphys += Ep < Eo; gap.append((Eo - Ep) * K); same += Ep == c['Eb2']
            if Ep >= Eo:
                fails.append(f'{k}_{c["side"]} {(Eo - Ep) * K:+.1f}')
            if c['bind_ref'] is not None:
                bind.append((Ep - c['sep']) * K - c['bind_ref'])
    dl = sorted(k for k in T if 'dlpno' in T[k])
    Ilow = [M.I_of(T[k], min(T[k]['EA'], T[k]['EB'])) for k in dl]
    Ib2 = [M.I_of(T[k], T[k]['Eb2']) for k in dl]
    steps = {}
    for X in ('F', 'Cl', 'Br', 'I'):
        nn = [f'SYM_{X}_{i:03d}' for i in range(25)]
        eA = np.array([cache[f'{arm}|{var}_A|{n}']['E'] for n in nn]); eB = np.array([cache[f'{arm}|{var}_B|{n}']['E'] for n in nn])
        steps[X] = (np.max(np.abs(np.diff(eA))) * K, np.max(np.abs(np.diff(eB))) * K, int(np.argmin(eA)))
    print(f'  [{arm} {var}] physical lowest {nphys}/{ntot}; gap E(other)-E(phys) median {np.median(gap):+.1f} min {np.min(gap):+.1f}; '
          f'physical == b2 bitwise {same}/{ntot}')
    print(f'      physical-diabat binding error vs DLPNO: {stats(bind)}')
    print(f'      TS (DLPNO): I b2 {stats(Ib2)}; I lower diabat {stats(Ilow)}')
    print('      scans max step vA/vB (argmin vA): ' + ', '.join(f'{X} {a:.1f}/{b:.1f} ({m})' for X, (a, b, m) in steps.items()))
    if fails:
        print('      failures: ' + ', '.join(fails))
    return T, {'nphys': nphys, 'ntot': ntot, 'gap': gap, 'bind': bind, 'Ilow': Ilow, 'Ib2': Ib2, 'steps': steps, 'dl': dl}


def evb_report(cache, arm, T, recal=False):
    h = dict(P['h_kcal'])
    d = {k: o for k, o in T.items()}      # T from the r023 table of this arm (sep, references)
    ev = lambda n: cache[f'{arm}|evb|{n}']
    if recal:   # h_Z := coupling that reproduces the symmetric reference barrier on THIS arm's diabats (H12 = h g at that TS)
        for k, o in d.items():
            if o['a'] != o['b']:
                continue
            lv = 'dlpno' if 'dlpno' in o else ('wb97x3c' if 'wb97x3c' in o else None)
            if lv is None:
                continue
            e = ev('A1_ts_' + k); Et = o['sep_f'] + o[lv][0] / K
            m, dd = 0.5 * (e['EA'] + e['EB']), 0.5 * (e['EA'] - e['EB'])
            h[o['a']] = (np.sqrt((m - Et) ** 2 - dd ** 2) / e['g'] * K) if (m - Et) > abs(dd) else float('nan')

    def Eevb(n, o=None):
        e = ev(n)
        if not recal:
            return e['E']
        hh = np.sqrt(h[o['a']] * h[o['b']]) / K * e['g']
        return M.evb(e['EA'], e['EB'], hh)
    ts = [k for k, o in d.items() if o['a'] != o['b'] and 'dlpno' in o and o['a'] in h and o['b'] in h]
    I = [M.I_of(d[k], Eevb('A1_ts_' + k, d[k])) for k in ts]
    fw = [(Eevb('A1_ts_' + k, d[k]) - d[k]['sep_f']) * K - d[k]['dlpno'][0] for k in ts]
    rv = [(Eevb('A1_ts_' + k, d[k]) - d[k]['sep_r']) * K - d[k]['dlpno'][1] for k in ts]
    sym = []
    for k, o in sorted(d.items()):
        if o['a'] == o['b']:
            lv = 'dlpno' if 'dlpno' in o else 'wb97x3c'
            if lv in o:
                sym.append((k, (Eevb('A1_ts_' + k, o) - o['sep_f']) * K - o[lv][0]))
    bind = []
    for tag, o in sorted(d.items()):
        for c in o['cplx']:
            if c['bind_ref'] is not None:
                bind.append((Eevb(f'A1_cplx_{tag}_{c["side"]}', o) - c['sep']) * K - c['bind_ref'])
    sc = {}
    for X in ('F', 'Cl', 'Br', 'I'):
        nn = [f'SYM_{X}_{i:03d}' for i in range(25)]
        o = {'a': X, 'b': X}
        e = np.array([Eevb(n, o) for n in nn]) * K
        r2 = np.array(M.Q.load(M.Q0, f'A1_sym_{X}')['energies_eh']) * K
        sc[X] = (np.max(np.abs(np.diff(e))), int(np.argmin(e)), int(np.argmin(r2)), float(np.std(e - r2)))
    lab = 'EVB offline, h recalibrated on this arm' if recal else 'EVB code, built-in h table'
    print(f'  [{arm}] {lab}' + (': h = ' + ', '.join(f'{z} {v:.1f}' for z, v in sorted(h.items())) if recal else ''))
    print(f'      14 asym DLPNO TS: I {stats(I)}; fwd {stats(fw)}; rev {stats(rv)}')
    print('      symmetric TS barrier - reference: ' + ', '.join(f'{k} {v:+.2f}' for k, v in sym))
    print(f'      complex binding vs DLPNO: {stats(bind)}')
    print('      scans max step / argmin EVB (r2SCAN) / shape rms: ' + ', '.join(f'{X} {a:.1f} / {m} ({mr}) / {s:.1f}' for X, (a, m, mr, s) in sc.items()))
    return {'I': I, 'fw': fw, 'rv': rv, 'sym': sym, 'bind': bind, 'scan': sc, 'h': h}


def main():
    cache, names, b2names = compute()
    print(f'\n{len(names)} diabat structures, {len(b2names)} plain-b2 structures')
    # which plain-b2 single points change between the arms
    ch = [(n, (cache[f'NEW|b2|{n}']['E'] - cache[f'OLD|b2|{n}']['E']) * K) for n in b2names]
    chg = [(n, x) for n, x in ch if cache[f'NEW|b2|{n}']['E'] != cache[f'OLD|b2|{n}']['E']]
    print(f'plain b2 changed (NEW != OLD): {len(chg)}/{len(ch)}; by class: ' +
          ', '.join(f'{c} {sum(1 for n, _ in chg if n.startswith(c))}/{sum(1 for n in b2names if n.startswith(c))}'
                    for c in ('A1_ion', 'A1_mol', 'A1_ts', 'A1_cplx', 'SYM')))
    print('   changed ions/molecules: ' + (', '.join(f'{n} {x:+.3f}' for n, x in chg if n.startswith(('A1_ion', 'A1_mol'))) or 'none'))
    out = {}
    for var in ('s1', 'r023'):
        print(f'\n== diabats {var} ==')
        for arm in ARMS:
            T, s = diabat_report(cache, arm, var)
            out[f'{arm}|{var}'] = s
        # per-structure diabat changes, complexes: which diabat moves
        dA = [(cache[f'NEW|{var}_A|{n}']['E'] - cache[f'OLD|{var}_A|{n}']['E']) * K for n in names if n.startswith('A1_cplx')]
        dB = [(cache[f'NEW|{var}_B|{n}']['E'] - cache[f'OLD|{var}_B|{n}']['E']) * K for n in names if n.startswith('A1_cplx')]
        print(f'  complexes NEW-OLD: diabat A changed {sum(abs(x) > 0 for x in dA)}/{len(dA)} (median {np.median(dA):+.2f}, range {min(dA):+.2f}..{max(dA):+.2f}), '
              f'B changed {sum(abs(x) > 0 for x in dB)}/{len(dB)} (median {np.median(dB):+.2f}, range {min(dB):+.2f}..{max(dB):+.2f}); negative changes: '
              f'{sum(x < -1e-9 for x in dA + dB)}')
    print('\n== EVB (stage 2, rev_vb_evb true) ==')
    for arm in ARMS:
        T = table(cache, arm, 'r023')
        # architecture: EVB-instance diabats == standalone r023 diabats in this arm
        dev = max(max(abs(cache[f'{arm}|evb|{n}']['EA'] - cache[f'{arm}|r023_A|{n}']['E']),
                      abs(cache[f'{arm}|evb|{n}']['EB'] - cache[f'{arm}|r023_B|{n}']['E'])) for n in names)
        print(f'  [{arm}] EVB-instance diabats vs standalone r023 diabats: max |diff| {dev:.2e} Eh (8-decimal SPE rounding 5e-9), n = {len(names)}')
        out[f'{arm}|evb'] = evb_report(cache, arm, T)
        out[f'{arm}|evb_recal'] = evb_report(cache, arm, T, recal=True)
    json.dump(out, open(f'{HERE}/q27_m2_summary.json', 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
