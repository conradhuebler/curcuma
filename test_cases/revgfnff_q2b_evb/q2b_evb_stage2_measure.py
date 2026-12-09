#!/usr/bin/env python3
"""Claude Generated (Dec 6, 2026, RWP-Q Q2b stage 2): measurement of the coded EVB (-gfnff.rev_vb_evb true).
Same structures, atoms and CSR arguments as q2b_vb.py (variant r0r23); parameters = the built-in table/beta, which equal
q2b_evb_stage2_params.json (fixed before this run). Cache: rows_evb.json. Output on stdout.
  1. diabats from the EVB instance == the stage-1b single points (rows_vb.json r0r23) -> architecture check
  2. I MAD on the asymmetric DLPNO TS, symmetric TS barrier vs reference (by construction)
  3. complexes: binding MAD with EVB vs physical diabat (n with DLPNO)
  4. symmetric scans: max neighbour step, profile vs r2SCAN-3c
  5. leave-one-element-out in the code: -gfnff.rev_vb_evb_table with h_Z := mean of the other elements' h
  6. asymptotics: Nu pulled away from one reactant complex per scan element (EVB - physical diabat)"""
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
sys.argv = sys.argv[:1] + [a for a in sys.argv[1:]]
import q2b_diabats as D, q2b_evb as M, q2b_vb as V   # noqa: E402
K = 627.509474
BIN = os.environ.get('Q2B_BIN', D.BIN)
P = json.load(open(f'{HERE}/q2b_evb_stage2_params.json'))
EVB = ['-method', 'revgfnff', '-gfnff.rev_vb_evb', 'true', *D.CSR]
LINE = re.compile(r'rev_vb_evb: E_A (-?\d+\.\d+) E_B (-?\d+\.\d+) H12 (-?\d+\.\d+) Eh, c_A\^2 (\S+), g (\S+), s_Nu \+ s_X (\S+), E (-?\d+\.\d+) Eh')


def run(n, extra=(), xyz_override=None):
    sym, xyz, ch = M.S[n] if xyz_override is None else xyz_override
    c, nu, x = V.atoms_of(n)
    d = tempfile.mkdtemp(prefix='q2bevb_', dir=f'{HERE}/_tmp')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
        cmd = [BIN, '-sp', 's.xyz', *EVB, *extra, '-gfnff.rev_vb_atoms', f'{c},{nu},{x}', '-charge', str(ch),
               '-no_bmt', '-threads', '1', '-verbosity', '2']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', out); L = LINE.findall(out)
        if not m or not L:
            return {'E': None, 'tail': out[-800:]}
        v = [float(t) for t in L[-1]]
        return {'E_sp8': float(m.group(1)), 'E': v[6], 'EA': v[0], 'EB': v[1], 'H': v[2], 'cA2': v[3], 'g': v[4], 'sig': v[5], 'Eevb': v[6]}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def pmap(jobs, f):
    with ThreadPoolExecutor(int(os.environ.get('Q2B_WORKERS', '10'))) as ex:
        return list(ex.map(f, jobs))


def main():
    os.makedirs(f'{HERE}/_tmp', exist_ok=True)
    cpath = f'{HERE}/rows_evb.json'
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    names = V.names()
    todo = [n for n in names if n not in cache]
    for n, r in zip(todo, pmap(todo, run)):
        cache[n] = r
    json.dump(cache, open(cpath, 'w'), indent=0)
    bad = [n for n in names if cache[n]['E'] is None]
    print(f'{len(names)} structures, failed {len(bad)} {bad[:5]}', cache[bad[0]]['tail'] if bad else '')
    rv = json.load(open(f'{HERE}/rows_vb.json'))
    # 1. architecture: diabats inside the EVB == standalone diabat runs (stage 1b r0r23)
    dev = [max(abs(cache[n]['EA'] - rv[f'r0r23:vA|{n}']['E']), abs(cache[n]['EB'] - rv[f'r0r23:vB|{n}']['E'])) for n in names if cache[n]['E'] is not None]
    print(f'1. E_A/E_B inside the EVB vs standalone -gfnff.rev_vb_diabat A/B (R0+R2+R3, CSR): max |diff| {max(dev):.2e} Eh, '
          f'identical {sum(x == 0.0 for x in dev)}/{len(dev)}; SPE line (8 decimals) == EVB line: {all(abs(cache[n]["E_sp8"] - cache[n]["Eevb"]) <= 5.1e-9 for n in names)}' 
          ' (stage-1b energies are 8-decimal SPE values, so 5e-9 is their rounding)')
    d = json.load(open(f'{HERE}/vb_diabats_r0r23.json'))
    h = P['h_kcal']
    I = lambda r, e, lv='dlpno': 0.5 * (((e - r['sep_f']) * K - r[lv][0]) + ((e - r['sep_r']) * K - r[lv][1]))
    ts = [k for k, r in d.items() if 'a' in r and r['a'] != r['b'] and 'dlpno' in r and r['a'] in h and r['b'] in h]
    rows = []
    for k in ts:
        c = cache['A1_ts_' + k]; r = d[k]
        rows.append((k, I(r, c['E']), I(r, min(c['EA'], c['EB'])), I(r, r['Eb2']), c['g'], c['H'] * K, c['cA2']))
    print('2. asymmetric DLPNO TS (n = %d):' % len(rows))
    for x in rows:
        print(f'   {x[0]:7s} I EVB {x[1]:+6.1f}  lower diabat {x[2]:+6.1f}  b2 {x[3]:+6.1f}  g {x[4]:.3f}  H12 {x[5]:5.1f}  cA2 {x[6]:.3f}')
    a = np.array([x[1:4] for x in rows])
    print(f'   I MAD: EVB {np.abs(a[:, 0]).mean():.2f}, lower diabat {np.abs(a[:, 1]).mean():.2f}, b2 {np.abs(a[:, 2]).mean():.2f}; '
          f'mean signed EVB {a[:, 0].mean():+.2f}; max |I| EVB {np.abs(a[:, 0]).max():.1f}')
    for k in sorted(k for k, r in d.items() if 'a' in r and r['a'] == r['b']):
        r = d[k]; lv = 'dlpno' if 'dlpno' in r else 'wb97x3c'; c = cache['A1_ts_' + k]
        print(f'   symmetric {k:6s} ({lv}): EVB forward barrier - reference {((c["E"] - r["sep_f"]) * K - r[lv][0]):+.2e} kcal/mol, g {c["g"]:.6f}')
    iw = [(k, I(d[k], cache['A1_ts_' + k]['E'], 'wb97x3c'), I(d[k], d[k]['Eb2'], 'wb97x3c')) for k in d
          if 'a' in d[k] and d[k]['a'] != d[k]['b'] and 'dlpno' not in d[k] and 'wb97x3c' in d[k]]
    print('   I-containing asymmetric TS vs wB97X-3c (h_I from wB97X-3c):', ', '.join(f'{k} {e:+.1f} (b2 {b:+.1f})' for k, e, b in iw),
          f'MAD EVB {np.mean([abs(e) for _, e, _ in iw]):.1f} b2 {np.mean([abs(b) for _, _, b in iw]):.1f} (n = {len(iw)})')
    # 3. complexes
    for kk, r in rv.items():
        if kk.startswith('r0r23:'):
            v, n = kk[6:].split('|'); M.R[('dA' if v == 'vA' else 'dB') + '|' + n] = dict(r, groups_ok=True)
    T = M.build(True)
    bp, be, low, Hs, phys_low = [], [], [], [], 0
    nall = 0
    for tag, o in sorted(T.items()):
        for c in o['cplx']:
            n = f'A1_cplx_{tag}_{c["side"]}'; e = cache[n]
            reactant = c['sa'] > c['sb']; Ephys = e['EA'] if reactant else e['EB']; nall += 1
            phys_low += (e['cA2'] > 0.5) == reactant
            if c['bind_ref'] is None:
                continue
            bp.append((Ephys - c['sep']) * K - c['bind_ref']); be.append((e['E'] - c['sep']) * K - c['bind_ref'])
            low.append((Ephys - e['E']) * K); Hs.append(e['H'] * K)
    print(f'3. complexes with DLPNO (n = {len(bp)}): binding MAD EVB {np.mean(np.abs(be)):.2f} (mean signed {np.mean(be):+.2f}), physical diabat '
          f'{np.mean(np.abs(bp)):.2f}; EVB lowering below the physical diabat median {np.median(low):.1f} max {np.max(low):.1f}; H12 median '
          f'{np.median(Hs):.1f} range {np.min(Hs):.1f}-{np.max(Hs):.1f} kcal/mol; dominant state = physical in {phys_low}/{nall}')
    # 4. scans
    for X in ('F', 'Cl', 'Br', 'I'):
        nn = [f'SYM_{X}_{k:03d}' for k in range(25)]
        e = np.array([cache[n]['E'] for n in nn]) * K; r2 = np.array(d['SYM_' + X]['r2scan']) * K
        print(f'4. scan {X}: max step EVB {np.max(np.abs(np.diff(e))):.2f} (r2SCAN {np.max(np.abs(np.diff(r2))):.2f}); range EVB {np.ptp(e):.1f} '
              f'r2SCAN {np.ptp(r2):.1f}; argmin EVB {np.argmin(e)} r2SCAN {np.argmin(r2)}; rms vs r2SCAN (constant removed) {np.std(e - r2):.2f}')
        print('     EVB-min ' + ' '.join(f'{v:5.1f}' for v in (e - e.min())[::3]))
        print('     r2 -min ' + ' '.join(f'{v:5.1f}' for v in (r2 - r2.min())[::3]))
    # 5. leave-one-element-out in the code
    Zof = P['Z']; s0 = P['s0']
    pool = []
    for z in h:
        hm = np.mean([v for kk, v in h.items() if kk != z]) / K
        tabl = f'{Zof[z]}:{hm:.10f},{s0[z]:.6f}'
        ks = [k for k in ts if z in (d[k]['a'], d[k]['b'])]
        key = lambda k: f'loeo:{z}|{k}'
        todo = [k for k in ks if key(k) not in cache]
        for k, r in zip(todo, pmap(todo, lambda k: run('A1_ts_' + k, ['-gfnff.rev_vb_evb_table', tabl]))):
            cache[key(k)] = r
        err = [I(d[k], cache[key(k)]['E']) for k in ks]
        pool += err
        print(f'5. LOEO {z:3s} (h := {hm * K:.1f} instead of {h[z]:.1f}): n = {len(err)}, I MAD {np.mean(np.abs(err)):.1f}')
    print(f'   pooled n = {len(pool)} predictions, I MAD {np.mean(np.abs(pool)):.1f}')
    json.dump(cache, open(cpath, 'w'), indent=0)
    # 6. asymptotics: move Nu (and its group) away from the methyl C along C->Nu in a reactant complex
    print('6. asymptotics (Nu group shifted along C->Nu; EVB - physical diabat A, kcal/mol):')
    for tag in ('Cl_Cl', 'F_Cl', 'OH_Br', 'CN_Cl'):
        side = None
        for sd in ('F', 'B'):
            n = f'A1_cplx_{tag}_{sd}'
            try:
                sym, xyz, ch = M.S[n]; c, nu, x = V.atoms_of(n)
            except (KeyError, TypeError, IndexError, ValueError):
                continue
            if np.linalg.norm(xyz[nu] - xyz[c]) > np.linalg.norm(xyz[x] - xyz[c]):
                side = n; break
        if side is None:
            continue
        sym, xyz, ch = M.S[side]; c, nu, x = V.atoms_of(side)
        me, ga, gb = M.Q.ts_groups(sym, xyz, tag.split('_')[0], tag.split('_')[1])
        u = (xyz[nu] - xyz[c]) / np.linalg.norm(xyz[nu] - xyz[c])
        out = []
        for dr in (0.0, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0):
            xx = xyz.copy()
            for i in ga:
                xx[i] = xx[i] + dr * u
            k = f'asym:{side}|{dr}'
            if k not in cache:
                cache[k] = run(side, xyz_override=(sym, xx, ch))
            r = cache[k]
            out.append(f'dr {dr:.0f}: s+s {r["sig"]:.2f} H12 {r["H"] * K:5.2f} E-E_A {(r["E"] - r["EA"]) * K:+7.3f} gap {(r["EB"] - r["EA"]) * K:+6.1f}')
        print(f'   {side}: ' + ' | '.join(out))
    json.dump(cache, open(cpath, 'w'), indent=0)


if __name__ == '__main__':
    main()
