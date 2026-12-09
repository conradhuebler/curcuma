#!/usr/bin/env python3
# Claude Generated (Dec 5, 2026, RWP-Q Q2b stage 1; AI-generated, measurement on the new -gfnff.rev_vb_diabat switch).
"""Valence-bond diabats of the Q0 SN2 structures and the three acceptance tests of stage 1.

Per structure (A1 TS, IRC-end complexes, symmetric stretch frames) two curcuma single points on the r2SCAN-3c geometry:
  vA  revgfnff b2 + -gfnff.rev_vb_diabat A  (C-X bonded, C-Nu not, charge on Nu)
  vB  revgfnff b2 + -gfnff.rev_vb_diabat B  (C-Nu bonded, C-X not, charge on X)
with -gfnff.rev_vb_atoms c,nu,x taken from q0_holdout.ts_groups (attaching atom = atom of the attaching element nearest
to the methyl C) and the same CSR arguments as q2b_diabats.py (T3 given explicitly). b2 and the separated species are
read from rows.json (q2b_diabats.py; the b2 path is bitwise unchanged by the switch, checked by md5).
Output: rows_vb.json (runs), vb_diabats.json (TS energies of both diabats), report on stdout.
"""
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import q2b_diabats as D  # noqa: E402  (BIN, CSR, Q, Q0)
import q2b_evb as M      # noqa: E402  (R = rows.json, S, ATT, build, evb, I_of, h12, fit, stats)

Q = D.Q
K = M.K
ARGS = {'vA': ['-method', 'revgfnff', '-gfnff.rev_vb_diabat', 'A', *D.CSR],
        'vB': ['-method', 'revgfnff', '-gfnff.rev_vb_diabat', 'B', *D.CSR]}
# Stage 1b (Claude Generated, Dec 5, 2026): repair variants on top of the diabats, run as
#   q2b_vb.py [variant]   (default s1 = stage 1, cache keys 'vA|name' as before; others 'variant:vA|name')
# Binary: env Q2B_BIN (default release_m/curcuma). Each repair is one switch, measured alone and combined.
SOFT0 = ['-gfnff.rev_frag_soft_charge', 'false']
R2 = ['-gfnff.rev_vb_contact_rep', 'true']
R3 = ['-gfnff.rev_vb_bond_dissoc', 'true']
VARIANTS = {'s1': [], 'r0': SOFT0, 'r2': R2, 'r3': R3, 'r23': R2 + R3,
            'r0r2': SOFT0 + R2, 'r0r3': SOFT0 + R3, 'r0r23': SOFT0 + R2 + R3}
VARIANT = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('-') else 's1'
BIN = os.environ.get('Q2B_BIN', D.BIN)
EXTRA = [a for a in sys.argv[2:]]          # free extra args for probes (cache variant name must be distinct)
PFX = '' if VARIANT == 's1' else VARIANT + ':'


def atoms_of(n):
    sym, xyz, _ = M.S[n]
    if n.startswith('SYM_'):
        a = b = n.split('_')[1]
    else:
        a, b = n.split('_', 2)[2].split('_')[:2]
    me, ca, cb = Q.ts_groups(sym, xyz, a, b)
    c = me[0]
    pick = lambda grp, g: min((i for i in grp if sym[i] == M.ATT[g]), key=lambda i: np.linalg.norm(xyz[i] - xyz[c]))
    return c, pick(ca, a), pick(cb, b)


def run(variant, n):
    sym, xyz, ch = M.S[n]
    c, nu, x = atoms_of(n)
    d = tempfile.mkdtemp(prefix='q2bvb_', dir=f'{HERE}/_tmp')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
        cmd = [BIN, '-sp', 's.xyz', *ARGS[variant], *VARIANTS.get(VARIANT, []), *EXTRA, '-gfnff.rev_vb_atoms', f'{c},{nu},{x}', '-charge', str(ch),
               '-no_bmt', '-threads', '1', '-verbosity', '2']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', out)
        o = re.findall(r'rev_charge_state_ref: offset ([-+]\d+\.\d+) Eh', out)
        fr = re.findall(r'rev_vb_diabat: (\d+) fragments', out)
        res = {'rc': p.returncode, 'E': float(m.group(1)) if m else None, 'O': float(o[-1]) if o else 0.0,
               'nfrag': int(fr[0]) if fr else None, 'atoms': [c, nu, x]}
        if m is None:
            res['tail'] = out[-600:]
        return res
    finally:
        shutil.rmtree(d, ignore_errors=True)


def names():
    out = []
    for n in sorted(M.S):
        if not n.startswith(('A1_ts_', 'A1_cplx_', 'SYM_')):
            continue
        try:                       # same skip as q2b_diabats.py (no methyl C / group not found)
            atoms_of(n)
        except (TypeError, IndexError, ValueError):
            print('skipped (groups not found):', n)
            continue
        out.append(n)
    return out


def compute():
    os.makedirs(f'{HERE}/_tmp', exist_ok=True)
    cpath = f'{HERE}/rows_vb.json'
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    jobs = [(v, n) for n in names() for v in ('vA', 'vB') if f'{PFX}{v}|{n}' not in cache]
    print(f'{len(names())} structures, {len(jobs)} runs to do', flush=True)
    with ThreadPoolExecutor(12) as ex:
        for k, ((v, n), r) in enumerate(zip(jobs, ex.map(lambda j: run(*j), jobs))):
            cache[f'{PFX}{v}|{n}'] = r
            if k % 100 == 99:
                json.dump(cache, open(cpath, 'w'))
    json.dump(cache, open(cpath, 'w'))
    bad = [k for k, r in cache.items() if r['E'] is None and k.startswith(PFX) and (PFX or ':' not in k)]
    print('failed runs:', len(bad), bad[:10])
    return {k[len(PFX):]: r for k, r in cache.items() if (k.startswith(PFX) if PFX else ':' not in k)}


def main():
    print(f'variant {VARIANT}: {VARIANTS.get(VARIANT, [])} {EXTRA} binary {BIN}')
    V = compute()
    # route the VB diabats into the q2b_evb machinery: dA/dB := vA/vB (every structure exact, no fallback)
    for k, r in V.items():
        v, n = k.split('|')
        M.R[('dA' if v == 'vA' else 'dB') + '|' + n] = dict(r, groups_ok=True)
    jump = lambda e: np.max(np.abs(np.diff(e))) * K
    print('\n== Acceptance 1: symmetric scans, max jump between neighbour frames (kcal/mol) ==')
    acc1 = True
    for X in ('F', 'Cl', 'Br', 'I'):
        nn = [f'SYM_{X}_{k:03d}' for k in range(25)]
        eA = np.array([M.E('dA', n) for n in nn]); eB = np.array([M.E('dB', n) for n in nn])
        rr = np.array(Q.load(M.Q0, f'A1_sym_{X}')['energies_eh'])
        nf = ''.join(str(V[f'vA|{n}']['nfrag']) for n in nn)
        jA, jB, jr = jump(eA), jump(eB), jump(rr)
        acc1 &= max(jA, jB) <= 5.0
        rel = lambda e: (e - e.min()) * K
        print(f'{X:2s}: jump vA {jA:5.2f} vB {jB:5.2f} r2SCAN {jr:5.2f} (n=24 steps); |vA-vB| max {np.max(np.abs(eA - eB)) * K:.2e}; '
              f'range vA {np.ptp(eA) * K:6.1f} r2SCAN {np.ptp(rr) * K:5.1f}; fragments {nf}')
        print('    vA - min  ' + ' '.join(f'{x:6.1f}' for x in rel(eA)[::3]))
        print('    r2 - min  ' + ' '.join(f'{x:6.1f}' for x in rel(rr)[::3]))
    print('Acceptance 1 (every jump <= 5):', 'MET' if acc1 else 'NOT MET')

    T = M.build(True)
    print('\n== Acceptance 2: complexes, physical state lowest, binding vs DLPNO ==')
    nphys = ntot = 0; same_b2 = [0]; worst = []; bind_phys = []; bind_b2 = []; gap = []
    for k, o in sorted(T.items()):
        for c in o['cplx']:
            reactant = c['sa'] > c['sb']                    # Nu far: Nu- ... CH3X, physical diabat A
            Ephys, Eoth = (c['EA'], c['EB']) if reactant else (c['EB'], c['EA'])
            ntot += 1; nphys += Ephys < Eoth; gap.append((Eoth - Ephys) * K)
            if Ephys >= Eoth:
                worst.append((k, c['side'], (Eoth - Ephys) * K))
            same_b2[0] += Ephys == c['Eb2']
            if c['bind_ref'] is not None:
                bind_phys.append((Ephys - c['sep']) * K - c['bind_ref']); bind_b2.append((c['Eb2'] - c['sep']) * K - c['bind_ref'])
    print(f'physical state lowest in {nphys} of {ntot}; E(other) - E(phys) median {np.median(gap):+.1f} min {np.min(gap):+.1f} kcal/mol; failures {worst}')
    print('binding error, physical VB diabat:', M.stats(bind_phys)); print('binding error, b2              :', M.stats(bind_b2))
    print(f'physical diabat == b2 (bitwise energy) in {same_b2[0]} of {ntot} complexes')
    acc2 = nphys == ntot and np.mean(np.abs(bind_phys)) <= 6.0
    print('Acceptance 2:', 'MET' if acc2 else 'NOT MET')

    # TS energies of both diabats for the offline EVB (stage 2)
    dump = {k: {kk: o[kk] for kk in ('a', 'b', 'EA', 'EB', 'Eb2', 'sep_f', 'sep_r', 'sa', 'sb', 'ra', 'rb') + tuple(l for l in ('dlpno', 'wb97x3c') if l in o)}
            for k, o in T.items()}
    for X in ('F', 'Cl', 'Br', 'I'):
        nn = [f'SYM_{X}_{k:03d}' for k in range(25)]
        dump[f'SYM_{X}'] = {'frames': nn, 'EA': [M.E('dA', n) for n in nn], 'EB': [M.E('dB', n) for n in nn],
                            'r2scan': Q.load(M.Q0, f'A1_sym_{X}')['energies_eh']}
    json.dump(dump, open(f'{HERE}/vb_diabats' + ('' if VARIANT == 's1' else '_' + VARIANT) + '.json', 'w'), indent=1, default=float)

    print('\n== TS with VB diabats (CSR T3 on the diagonal), kcal/mol ==')
    dl = sorted(k for k in T if 'dlpno' in T[k])
    for k in sorted(T):
        o = T[k]; lv = 'dlpno' if 'dlpno' in o else 'wb97x3c'
        if lv not in o:
            continue
        rf, rr = o[lv]; Es = 0.5 * ((o['sep_f'] + rf / K) + (o['sep_r'] + rr / K))
        Mm = 0.5 * (o['EA'] + o['EB']); Dd = 0.5 * (o['EA'] - o['EB'])
        o['hreq'] = np.sqrt((Mm - Es) ** 2 - Dd ** 2) * K if (Mm - Es) > abs(Dd) else float('nan')
        print(f'{k:7s} {lv[:5]} I b2 {M.I_of(o, o["Eb2"], lv):6.1f}  I minVB {M.I_of(o, min(o["EA"], o["EB"]), lv):6.1f}  '
              f'EA-EB {(o["EA"] - o["EB"]) * K:7.1f}  H12 required {o["hreq"]:6.1f}')
    hr = [T[k]['hreq'] for k in dl]
    print(f'H12 required (DLPNO, n={len(dl)}): reachable {int(np.sum(np.isfinite(hr)))}, median {np.nanmedian(hr):.1f}, '
          f'range {np.nanmin(hr):.1f}-{np.nanmax(hr):.1f}')
    print('I b2 (DLPNO):', M.stats([M.I_of(T[k], T[k]['Eb2']) for k in dl]))
    print('I min VB diabat, H12 = 0:', M.stats([M.I_of(T[k], min(T[k]['EA'], T[k]['EB'])) for k in dl]))

    print('\n== Acceptance 3 (offline EVB, information only): h_Z from the symmetric TS ==')
    h = {}
    for k, o in T.items():
        if o['a'] == o['b'] and np.isfinite(o.get('hreq', np.nan)):
            h[M.ATT[o['a']]] = o['hreq']
    print('h_Z:', {z: round(v, 1) for z, v in sorted(h.items())}, f'(n={len(h)} symmetric TS, in-sample)')
    asym = [k for k in dl if T[k]['a'] != T[k]['b']]
    Ie, Ib = [], []
    for k in asym:
        o = T[k]; za, zb = M.ATT[o['a']], M.ATT[o['b']]
        if za not in h or zb not in h:
            continue
        H = np.sqrt(h[za] * h[zb]) / K
        Ie.append(M.I_of(o, M.evb(o['EA'], o['EB'], H))); Ib.append(M.I_of(o, o['Eb2']))
    print('asymmetric DLPNO TS, I b2 :', M.stats(Ib)); print('asymmetric DLPNO TS, I EVB:', M.stats(Ie))
    inrange = all(1.0 <= v <= 30.0 for v in h.values()) and len(h) > 0
    acc3 = len(Ie) > 0 and np.mean(np.abs(Ie)) <= 15.0 and inrange
    print(f'h_Z all in 1..30: {inrange}; Acceptance 3:', 'MET' if acc3 else 'NOT MET')
    for form in ('global',):
        loo = []
        for k in dl:
            p, _ = M.fit(T, [j for j in dl if j != k], form)
            loo.append(M.I_of(T[k], M.evb(T[k]['EA'], T[k]['EB'], M.h12(T[k], p, form))))
        print(f'leave-one-TS-out ({form} A, beta): I EVB', M.stats(loo))


if __name__ == '__main__':
    main()
