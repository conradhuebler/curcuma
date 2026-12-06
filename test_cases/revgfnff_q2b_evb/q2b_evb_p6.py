#!/usr/bin/env python3
"""Claude Generated (Dec 6, 2026, RWP-Q Q2b stage 2): out-of-sample check of the coded EVB (-gfnff.rev_vb_evb) with the
P6 DLPNO data (_q0_orca/Q0_P6.md). Pre-registered tests, built-in table and beta unchanged:
  T-I   4 asymmetric iodine TS (Cl/I, F/I, I/OH, I/CN), built-in table (h_I from wB97X-3c): I MAD vs DLPNO (iodine ECP set), I/I barrier.
  T-N/P (a) h_N, s0_N from NH2/NH2 (DLPNO 28.8), h_P, s0_P from PH2/PH2 (DLPNO 25.0), same method as q2b_evb_stage2_params.py
            (h = sqrt((m - E_target)^2 - d^2) on the diabats of the TS); predict NH2/F (n = 1).
        (b) h_N := mean of the seven existing h (unseen element), s0_N from the NH2/NH2 TS geometry (as in the LOEO of the doc).
  T-Sym barrier of the symmetric NH2/NH2, PH2/PH2 points (b2, lower diabat, EVB, references).
I = (err_fwd + err_rev)/2; fwd = Nu(a)- + CH3(b), rev = b- + CH3(a), E(TS) - E(separated species), all b2 + CSR T3 energies.
Single points on r2SCAN-3c geometries, gas phase. Runs: release_m/curcuma, 1 thread each, cache rows_p6.json.
Usage: python3 q2b_evb_p6.py   (env Q2B_WORKERS, default 6)"""
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q2b_diabats as D   # noqa: E402  (BIN, CSR, Q, Q0)

Q = D.Q; Q0 = D.Q0; K = 627.509474
BIN = os.environ.get('Q2B_BIN', D.BIN)
RCOV = dict(Q.RCOV); RCOV['P'] = 1.11            # Pyykko, as Elements::CovalentRadius (C 0.75, N 0.71, P 1.11)
ATT = {'F': 'F', 'Cl': 'Cl', 'Br': 'Br', 'I': 'I', 'OH': 'O', 'SH': 'S', 'CN': 'C', 'NH2': 'N', 'PH2': 'P'}
ZNUM = {'N': 7, 'P': 15}
P = json.load(open(f'{HERE}/q2b_evb_stage2_params.json'))
H7 = np.mean(list(P['h_kcal'].values()))        # mean of the seven existing h (kcal/mol)
VB = ['-gfnff.rev_frag_soft_charge', 'false', '-gfnff.rev_vb_contact_rep', 'true', '-gfnff.rev_vb_bond_dissoc', 'true']
LINE = re.compile(r'rev_vb_evb: E_A (-?\d+\.\d+) E_B (-?\d+\.\d+) H12 (-?\d+\.\d+) Eh, c_A\^2 (\S+), g (\S+), s_Nu \+ s_X (\S+), E (-?\d+\.\d+) Eh')


def job(jid):
    r = Q.load(Q0, jid)
    if r is None:
        raise SystemExit(f'job {jid} missing or not ok')
    return r


def geo(jid):
    g = job(jid)['geometry']
    return [a[0] for a in g], np.array([a[1:] for a in g], float)


def eref(jid, lvl):
    """DLPNO / wB97X-3c energy of the job; flags of a bad run stop the script."""
    r = job(('X_dlpno_' if lvl == 'dlpno' else 'X_dlpnoI_') + jid) if lvl in ('dlpno', 'dlpnoI') else job('X_wb97x3c_' + jid)
    if not r.get('normal_termination', True) or r.get('scf_not_converged'):
        raise SystemExit(f'reference job of {jid} flagged: {r.get("normal_termination")} {r.get("scf_not_converged")}')
    return r['energy_eh']


def groups(sym, xyz, a, b):
    """methyl C, attaching atoms of group a and b (same logic as q0_holdout.ts_groups, radii incl. P, group = element)."""
    n = len(sym); Dm = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)
    me = next([i] + [j for j in range(n) if sym[j] == 'H' and Dm[i, j] < 1.25] for i in range(n)
              if sym[i] == 'C' and sum(sym[j] == 'H' and Dm[i, j] < 1.25 for j in range(n)) == 3)
    rest = [i for i in range(n) if i not in me]; comps = []; seen = set()
    for i in rest:
        if i in seen:
            continue
        st = [i]; c = []
        while st:
            k = st.pop()
            if k in seen:
                continue
            seen.add(k); c.append(k)
            st += [j for j in rest if j not in seen and Dm[k, j] < 1.3 * (RCOV[sym[k]] + RCOV[sym[j]])]
        comps.append(sorted(c))
    comps.sort(key=min)
    if len(comps) != 2:
        raise SystemExit(f'{len(comps)} groups instead of 2')
    pick = lambda comp, g: min((i for i in comp if sym[i] == ATT[g]), key=lambda i: Dm[me[0], i])
    ia = [c for c in comps if any(sym[i] == ATT[a] for i in c)]; ib = [c for c in comps if any(sym[i] == ATT[b] for i in c)]
    ca = ia[0]; cb = [c for c in ib if c is not ca][0]
    return me[0], pick(ca, a), pick(cb, b)


def run(name, sym, xyz, ch, mode, extra=(), atoms=None):
    d = tempfile.mkdtemp(prefix='q2bp6_', dir=f'{HERE}/_tmp')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
        args = ['-method', 'revgfnff', *D.CSR]
        if mode == 'evb':
            args += ['-gfnff.rev_vb_evb', 'true', '-gfnff.rev_vb_atoms', ','.join(map(str, atoms)), *extra]
            if REP:
                args += ['-gfnff.rev_vb_contact_rep_table', REP]
        cmd = [BIN, '-sp', 's.xyz', *args, '-charge', str(ch), '-no_bmt', '-threads', '1', '-verbosity', '2']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=900)
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', out)
        if mode == 'b2':
            return {'E': float(m.group(1)) if m else None, 'tail': '' if m else out[-500:]}
        L = LINE.findall(out)
        if not L:
            return {'E': None, 'tail': out[-500:]}
        v = [float(t) for t in L[-1]]
        return {'E': v[6], 'EA': v[0], 'EB': v[1], 'H': v[2], 'cA2': v[3], 'g': v[4], 'sig': v[5]}
    finally:
        shutil.rmtree(d, ignore_errors=True)


REP = ''   # contact-repulsion entries for N and P, set in main() (the built-in R2 table has no N, P)


def welldump_cz(jid, z):
    """R2 entry of an element by the rule of stage 1b: the model's own C-Z well energy (CURCUMA_WELLDUMP) in CH3-Z and the C-Z distance
    at the r2SCAN-3c geometry of the molecule. Returns (D in Eh, r in A). Rule check: F, Cl, O reproduce the built-in table (see doc)."""
    sym, xyz = geo(jid); iz = sym.index(z); ic = sym.index('C')
    d = tempfile.mkdtemp(prefix='q2bp6w_', dir=f'{HERE}/_tmp')
    try:
        with open(f'{d}/m.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
        p = subprocess.run([BIN, '-sp', 'm.xyz', '-method', 'revgfnff', *D.CSR, '-no_bmt', '-threads', '1', '-verbosity', '1'], cwd=d,
                           capture_output=True, text=True, env={**os.environ, 'CURCUMA_WELLDUMP': '1'})
        for l in re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr).split('\n'):
            m = re.match(r'WELLDUMP (\d+)-(\d+) r=(\S+) .*well=(\S+) ', l)
            if m and {int(m[1]), int(m[2])} == {ic + 1, iz + 1}:
                return -float(m[4]), float(m[3]) * 0.529177210903
    finally:
        shutil.rmtree(d, ignore_errors=True)
    raise SystemExit('no C-Z WELLDUMP line')


# structures: name -> (job id, charge)
def jid_ts(tag):
    return {'NH2_NH2': 'A1n_ts_NH2_NH2_r', 'PH2_PH2': 'A1n_ts_PH2_PH2', 'NH2_F': 'A1n_ts_NH2_F_s'}.get(tag, f'A1_ts_{tag}')


def jid_ion(g): return f'A1n_ion_{g}' if g in ('NH2', 'PH2') else f'A1_ion_{g}'
def jid_mol(g): return f'A1n_mol_CH3{g}' if g in ('NH2', 'PH2') else f'A1_mol_CH3{g}'


def lvl_of(jid, iodine_pair):
    return 'dlpnoI' if iodine_pair and ('I' in re.sub(r'^A1n?_(ts|ion|mol_CH3)_?', '', jid).split('_') or jid.endswith('CH3I')) else 'dlpno'


def energies(tag, cache, table_extra=None):
    """b2 energies of TS + the four separated species and the references of one TS."""
    a, b = tag.split('_'); out = {}
    iod = 'I' in (a, b)
    ids = {'ts': jid_ts(tag), 'ia': jid_ion(a), 'mb': jid_mol(b), 'ib': jid_ion(b), 'ma': jid_mol(a)}
    for k, j in ids.items():
        out[k] = {'E_b2': cache[f'b2|{j}']['E'], 'ref': eref(j, lvl_of(j, iod))}
    out['ids'] = ids
    return out


def barrier(en, ts_e, ref=False):
    """(fwd, rev) barriers in kcal/mol for a TS energy; ref=True: from the DLPNO energies."""
    g = (lambda k: en[k]['ref']) if ref else (lambda k: en[k]['E_b2'])
    t = ts_e if not ref else en['ts']['ref']
    return (t - g('ia') - g('mb')) * K, (t - g('ib') - g('ma')) * K


def main():
    global REP
    os.makedirs(f'{HERE}/_tmp', exist_ok=True)
    chk = {z: welldump_cz(j, z) for z, j in (('F', 'A1_mol_CH3F'), ('Cl', 'A1_mol_CH3Cl'), ('O', 'A1_mol_CH3OH'))}
    print('R2 rule check (built-in F 0.15212/1.3927, Cl 0.08600/1.8091, O 0.14276/1.4260):', {z: (round(v[0], 5), round(v[1], 4)) for z, v in chk.items()})
    dn, rn = welldump_cz('A1n_mol_CH3NH2', 'N'); dp, rp = welldump_cz('A1n_mol_CH3PH2', 'P')
    REP = f'7:{dn:.5f},{rn:.4f};15:{dp:.5f},{rp:.4f}'
    print('R2 entries for N, P by the same rule (D Eh, r A):', REP)
    cpath = f'{HERE}/rows_p6.json'
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    tags = ['Cl_I', 'F_I', 'I_OH', 'I_CN', 'I_I', 'NH2_NH2', 'PH2_PH2', 'NH2_F']
    need = set()
    for t in tags:
        a, b = t.split('_'); need |= {jid_ts(t), jid_ion(a), jid_mol(b), jid_ion(b), jid_mol(a)}
    todo = [j for j in sorted(need) if f'b2|{j}' not in cache]

    def f_b2(j):
        sym, xyz = geo(j); ch = 0 if '_mol_' in j else -1
        return j, run(j, sym, xyz, ch, 'b2')
    with ThreadPoolExecutor(int(os.environ.get('Q2B_WORKERS', '6'))) as ex:
        for j, r in ex.map(f_b2, todo):
            cache[f'b2|{j}'] = r
    json.dump(cache, open(cpath, 'w'), indent=0)
    bad = [k for k, v in cache.items() if v['E'] is None]
    print(f'b2 single points: {len(need)} structures, failed {len(bad)} {bad[:3]}')
    # cross-check against the earlier rows.json (same b2 path)
    old = json.load(open(f'{HERE}/rows.json'))
    dev = [abs(cache[f'b2|{j}']['E'] - old[f'b2|{j}']['E']) for j in need if f'b2|{j}' in old and old[f'b2|{j}']['E'] is not None]
    print(f'b2 vs rows.json (earlier run), n = {len(dev)}: max |diff| {max(dev):.1e} Eh')

    def evb(tag, table='', key=None):
        key = key or f'evb|{tag}|{table}|{REP}'
        if key not in cache:
            j = jid_ts(tag); sym, xyz = geo(j); a, b = tag.split('_')
            cache[key] = run(j, sym, xyz, -1, 'evb', ['-gfnff.rev_vb_evb_table', table] if table else [], groups(sym, xyz, a, b))
        return cache[key]
    # diabats of the new symmetric TS: any table gives E_A, E_B (they do not depend on h); use a dummy N/P entry
    dummy = f'7:0.1,1.4;15:0.1,1.4'
    # ---------------------------------------------------------------- T-I
    print('\nT-I: asymmetric iodine TS, built-in table (h_I from wB97X-3c), DLPNO = iodine ECP set; I = (fwd + rev)/2 error')
    rows = []; errs = []
    for t in ['Cl_I', 'F_I', 'I_OH', 'I_CN']:
        en = energies(t, cache); r = evb(t); rf, rr = barrier(en, 0, True)
        out = []
        for lab, e in (('EVB', r['E']), ('lower', min(r['EA'], r['EB'])), ('b2', en['ts']['E_b2'])):
            f, rv = barrier(en, e); out.append(((f - rf) + (rv - rr)) / 2)
        rows.append(out); fe = barrier(en, r['E']); errs.append((fe[0] - rf, fe[1] - rr))
        print(f'  {t:5s} ref fwd {rf:+6.1f} rev {rr:+6.1f} | EVB fwd {barrier(en, r["E"])[0]:+6.1f} rev {barrier(en, r["E"])[1]:+6.1f} | I EVB {out[0]:+6.1f} lower {out[1]:+6.1f} b2 {out[2]:+6.1f} | g {r["g"]:.3f} cA2 {r["cA2"]:.3f}')
    a = np.abs(np.array(rows))
    print(f'  I MAD (n = 4): EVB {a[:, 0].mean():.2f}, lower diabat {a[:, 1].mean():.2f}, b2 {a[:, 2].mean():.2f}; mean signed EVB {np.mean(np.array(rows)[:, 0]):+.2f}; criterion <= 15')
    e = np.array(errs)
    print(f'  per direction (EVB, n = 4 each): MAD fwd {np.abs(e[:, 0]).mean():.1f}, MAD rev {np.abs(e[:, 1]).mean():.1f}; '
          f'reaction-energy error of the b2 separated species (err fwd - err rev, cancels in I): ' + ', '.join(f'{t} {x - y:+.1f}' for t, (x, y) in zip(['Cl_I', 'F_I', 'I_OH', 'I_CN'], e)))
    en = energies('I_I', cache); r = evb('I_I'); rf, _ = barrier(en, 0, True)
    print(f'  I/I (symmetric, h_I from wB97X-3c 0.589 kcal/mol, wB97X-3c barrier {(eref("A1_ts_I_I", "wb97x3c") - 2 * 0 - eref("A1_ion_I", "wb97x3c") - eref("A1_mol_CH3I", "wb97x3c")) * K:.2f}): '
          f'DLPNO {rf:.2f}, EVB {barrier(en, r["E"])[0]:.2f}, lower diabat {barrier(en, min(r["EA"], r["EB"]))[0]:.2f}, b2 {barrier(en, en["ts"]["E_b2"])[0]:.2f}')
    # ---------------------------------------------------------------- T-N/P (a)
    print('\nT-N/P: h and s0 of N and P from the symmetric TS (method of q2b_evb_stage2_params.py)')
    hs = {}
    for t, el in (('NH2_NH2', 'N'), ('PH2_PH2', 'P')):
        en = energies(t, cache); r = evb(t, dummy, key=f'evb|{t}|dummy|{REP}'); rf, _ = barrier(en, 0, True)
        sym, xyz = geo(jid_ts(t)); c, nu, x = groups(sym, xyz, *t.split('_'))
        Rr = RCOV['C'] + RCOV[el]; s0 = 0.5 * (np.linalg.norm(xyz[nu] - xyz[c]) + np.linalg.norm(xyz[x] - xyz[c])) / Rr
        m = 0.5 * (r['EA'] + r['EB']); dd = 0.5 * (r['EA'] - r['EB']); Et = en['ia']['E_b2'] + en['mb']['E_b2'] + rf / K
        q = (m - Et) ** 2 - dd * dd
        h = np.sqrt(q) * K if q >= 0 else float('nan')
        hs[el] = (h, s0)
        print(f'  {t}: DLPNO barrier {rf:.2f}; b2 barrier {barrier(en, en["ts"]["E_b2"])[0]:+.2f}; diabat barrier (E_A) {barrier(en, r["EA"])[0]:+.2f}, (E_B) {barrier(en, r["EB"])[0]:+.2f}, '
              f'E_A - E_B {(r["EA"] - r["EB"]) * K:+.2f}; m - E_target {(m - Et) * K:.2f}, |d| {abs(dd) * K:.2f} -> real solution: {q >= 0}; h_{el} = {h:.2f} kcal/mol, s0 = {s0:.4f}')
    tab = lambda hN, sN, hP, sP: f'7:{hN / K:.10f},{sN:.6f};15:{hP / K:.10f},{sP:.6f}'
    TA = tab(hs['N'][0], hs['N'][1], hs['P'][0], hs['P'][1])
    for t in ('NH2_NH2', 'PH2_PH2'):
        en = energies(t, cache); r = evb(t, TA); rf, _ = barrier(en, 0, True)
        print(f'  check {t} with the derived table: EVB barrier {barrier(en, r["E"])[0]:.3f} vs DLPNO {rf:.3f}, g {r["g"]:.4f}')
    print(f'  existing h (kcal/mol): ' + ', '.join(f'{k} {v:.1f}' for k, v in P['h_kcal'].items()) + f'; mean of seven {H7:.1f}')
    # NH2/F prediction
    print('\nNH2/F prediction (n = 1; DLPNO fwd = NH2- + CH3F, rev = F- + CH3NH2)')
    en = energies('NH2_F', cache); rf, rr = barrier(en, 0, True)
    for lab, tb in (('(a) h_N from NH2/NH2', TA), ('(b) h_N = mean of 7', tab(H7, hs['N'][1], hs['P'][0], hs['P'][1]))):
        r = evb('NH2_F', tb); f, rv = barrier(en, r['E'])
        print(f'  reaction-energy error of the b2 species (model - DLPNO): {(f - rv) - (rf - rr):+.2f}')
        print(f'  {lab}: EVB fwd {f:+.2f} rev {rv:+.2f} (ref {rf:+.2f}/{rr:+.2f}); err fwd {f - rf:+.2f} rev {rv - rr:+.2f} I {((f - rf) + (rv - rr)) / 2:+.2f}; g {r["g"]:.3f} H12 {r["H"] * K:.1f} cA2 {r["cA2"]:.3f}')
    r = evb('NH2_F', TA)
    for lab, e in (('lower diabat', min(r['EA'], r['EB'])), ('b2', en['ts']['E_b2'])):
        f, rv = barrier(en, e); print(f'  {lab}: fwd {f:+.2f} rev {rv:+.2f}; err fwd {f - rf:+.2f} rev {rv - rr:+.2f} I {((f - rf) + (rv - rr)) / 2:+.2f}')
    json.dump(cache, open(cpath, 'w'), indent=0)


if __name__ == '__main__':
    main()
