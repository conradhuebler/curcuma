#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 5, 2026, RWP-Q Q1 hold-out harness; AI-generated, machine-tested only).
"""Hold-out harness for RWP-Q Q1: curcuma variants against the Q0 ORCA data (DLPNO-CCSD(T), wB97X-3c, r2SCAN-3c).

Reads the Q0 jobs (`_q0_orca/jobs/<id>/result.json`, only ok=true), runs curcuma single points (-sp) on the
r2SCAN-3c geometries for every variant (one fresh working directory per structure, no topo.json cache) and
reports per variant:

  A1  SN2 hold-out (separated reactants a- + CH3b -> [a-CH3-b]-):
      forward barrier  TS - a- - CH3b,  reverse barrier  TS - b- - CH3a,
      complex binding  cplx_F - a- - CH3b (and cplx_B - b- - CH3a),  central barrier TS - cplx_F
      against DLPNO-CCSD(T) (main reference) and wB97X-3c; additive decomposition of the forward-barrier
      error into a nucleophile term and a leaving-group term (least squares).
      Charges: group sums on CH3, nucleophile and leaving group (curcuma Phase-2 EEQ charges from
      -gfnff.dump_charges against r2SCAN-3c Hirshfeld); dipole magnitude about the centre of mass (ORCA's origin).
  SYM symmetric [X-CH3-X]- stretch scans (r2SCAN-3c only, 25 frames): E - min curve RMS against r2SCAN-3c,
      largest neighbour jump, charge on the more distant X against Hirshfeld.
  A0  the four BH76 SN2 TS: entry errors against the BH76 reference and the intrinsic error
      I = (err_fwd + err_rev)/2 per TS, as analyze_q0.py a0() (BH76 geometries from test_cases/GMTKN55-testset).

usage: python3 scripts/q0_holdout.py --curcuma release_m/curcuma [--q0 ../_q0_orca] [--out DIR] [--jobs 8]
       [--variants rev_b2,gfnff,...] [--csr-table NAME:SPEC ...]
--csr-table (Dec 5, 2026, RWP-Q Q2a) adds a variant csr_NAME = b2 + rev_charge_state_ref with
-gfnff.rev_charge_state_ref_values SPEC (a<Z>=<Eh>,c<Z>=<Eh>,...; entries not given keep the built-in table), appended
to --variants; the built-in variants and their cache keys are unchanged.
Results are cached per variant and structure in DIR/sp_cache.json (key = variant|structure|args); delete it to rerun.
"""
import argparse, json, os, re, shutil, subprocess, tempfile, threading
from concurrent.futures import ThreadPoolExecutor
import numpy as np

K = 627.509474          # kcal/mol per Eh
AU2D = 2.541746         # Debye per e*Bohr
ANG2BOHR = 1.0 / 0.529177210903
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
GM = f'{REPO}/test_cases/GMTKN55-testset/BH76'
TMPROOT = None  # set in main(): <out>/_tmp
GROUPS = ('F', 'Cl', 'Br', 'I', 'OH', 'SH', 'CN')
MASS = {'H': 1.008, 'C': 12.011, 'N': 14.007, 'O': 15.999, 'F': 18.998, 'S': 32.06, 'Cl': 35.45, 'Br': 79.904, 'I': 126.904}
RCOV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.63, 'F': 0.64, 'S': 1.03, 'Cl': 0.99, 'Br': 1.14, 'I': 1.33}
ZSYM = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I'}

# variant name -> curcuma arguments (method first). Names/defaults checked against gfnff.h at HEAD 7b142873.
VARIANTS = {
    'rev_b2': ['-method', 'revgfnff'],                                                   # default preset b2 (SOFT on)
    'rev_b0': ['-method', 'revgfnff', '-gfnff.rev_preset', 'b0'],
    'gfnff': ['-method', 'gfnff'],
    'rev_sqe': ['-method', 'revgfnff', '-gfnff.rev_charge_model', 'sqe'],               # kappa_Z = 0 defaults; SOFT ignored
    'rev_soft_off': ['-method', 'revgfnff', '-gfnff.rev_frag_soft_charge', 'false'],    # b2 without SOFT
    'rev_b0_soft_on': ['-method', 'revgfnff', '-gfnff.rev_preset', 'b0', '-gfnff.rev_frag_soft_charge', 'true'],
    'rev_csr': ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true'],          # b2 + CSR
}
BASE_OF = {'rev_sqe': 'rev_b2', 'rev_soft_off': 'rev_b2', 'rev_csr': 'rev_b2', 'rev_b0_soft_on': 'rev_b0',
           'rev_b0': 'rev_b2', 'gfnff': 'rev_b2'}


# ---------------------------------------------------------------- Q0 data
def load(q0, jid):
    p = f'{q0}/jobs/{jid}/result.json'
    if not os.path.exists(p):
        return None
    r = json.load(open(p))
    return r if r.get('ok') else None


def energy(q0, jid):
    r = load(q0, jid)
    return None if r is None else r.get('energy_eh')


def collect_structures(q0):
    """All structures to be run: name -> (symbols, coords [A], charge). Geometry = r2SCAN-3c result geometry
    (checked: identical to inp.xyz of the opt jobs and to the geometry of every X_dlpno/X_wb97x3c job)."""
    S = {}
    for jid in sorted(os.listdir(f'{q0}/jobs')):
        if not re.match(r'A1_(ion|mol|ts|cplx)_', jid):
            continue
        r = load(q0, jid)
        if r is None or not r.get('geometry'):
            continue
        sym = [a[0] for a in r['geometry']]; xyz = np.array([a[1:] for a in r['geometry']], float)
        S[jid] = (sym, xyz, 0 if jid.startswith('A1_mol_') else -1)
    for X in ('F', 'Cl', 'Br', 'I'):
        r = load(q0, f'A1_sym_{X}')
        if r is None:
            continue
        for k, fr in enumerate(r['frames']):
            lines = [l.split() for l in fr.strip().split('\n')]
            S[f'SYM_{X}_{k:03d}'] = ([l[0] for l in lines], np.array([l[1:4] for l in lines], float), -1)
    for d in ('f-', 'ch3f', 'fch3fts', 'fch3fcomp', 'cl-', 'ch3cl', 'clch3clts', 'clch3clcomp', 'fch3clts', 'fch3clcomp1',
              'fch3clcomp2', 'oh-', 'hoch3fts', 'ch3oh', 'hoch3fcomp1', 'hoch3fcomp2'):
        L = open(f'{GM}/{d}/struc.xyz').read().split('\n'); n = int(L[0])
        rows = [l.split() for l in L[2:2 + n]]
        chg = int(open(f'{GM}/{d}/.CHRG').read().split()[0]) if os.path.exists(f'{GM}/{d}/.CHRG') else 0
        S[f'BH76_{d}'] = ([r[0].capitalize() for r in rows], np.array([r[1:4] for r in rows], float), chg)
    return S


# ---------------------------------------------------------------- curcuma runs
def blend_charges(dumps, out):
    """Charges of the energy: -gfnff.dump_charges writes EVERY final-charge solve to one file name (master pass 1/2,
    each frag_charge_model ensemble variant, the SOFT re-solve). The file is replaced by a FIFO, so every dump is
    captured in order. Per ensemble variant (log lines 'variant a,<atom->fragment>|q,<fragment charges> weight w')
    the LAST dump whose most negative fragment is the variant's charged fragment is taken; the blend is sum_k w_k q_k.
    One variant or no ensemble block: the last dump. Heuristic (no src access to the blended charges), see report."""
    if not dumps or any(D is None for D in dumps):
        return None, 'none' if not dumps else 'parse_error'
    qs = [np.array([a['q_phase2'] for a in D['atoms']]) for D in dumps]
    block = out.split('frag_charge_model ensemble:')[-1] if 'frag_charge_model ensemble:' in out else ''
    var = re.findall(r'variant a,([\d,]+)\|q,([-\d,]+)\s+weight\s+(\S+)', block)
    if len(var) <= 1:
        return qs[-1].tolist(), 'last'
    q = np.zeros_like(qs[-1]); wsum = 0.0
    for fa, fq, w in var:
        fa = np.array([int(x) for x in fa.split(',')]); fq = np.array([int(x) for x in fq.split(',')]); w = float(w)
        if len(fa) != len(q):
            return qs[-1].tolist(), 'mismatch'
        target = int(np.argmin(fq)) + 1
        pick = None
        for k in range(len(qs) - 1, -1, -1):
            sums = [qs[k][fa == g].sum() for g in range(1, fa.max() + 1)]
            if int(np.argmin(sums)) + 1 == target:
                pick = qs[k]; break
        if pick is None:
            return qs[-1].tolist(), 'nomatch'
        q += w * pick; wsum += w
    return (q / wsum).tolist(), f'blend{len(var)}'


def run_sp(binary, args, sym, xyz, charge):
    """One single point in a fresh directory; returns energy (Eh), Phase-2 charges (blended over the ensemble
    variants), number of ensemble variants."""
    d = tempfile.mkdtemp(prefix='q1sp_', dir=TMPROOT)
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {x:.10f} {y:.10f} {z:.10f}\n' for s, (x, y, z) in zip(sym, xyz)))
        # The dump file is a FIFO with a reader that also holds a dummy write end: curcuma's repeated open/write/close
        # never blocks and never meets a closed reader (SIGPIPE); the stream is the concatenation of all dumps.
        fn = f'{d}/charges_dump_N{len(sym)}.json'; os.mkfifo(fn)
        fd_r = os.open(fn, os.O_RDONLY | os.O_NONBLOCK); fd_w = os.open(fn, os.O_WRONLY); os.set_blocking(fd_r, True)
        buf = []

        def reader():
            while True:
                chunk = os.read(fd_r, 1 << 16)
                if not chunk:
                    return
                buf.append(chunk)
        th = threading.Thread(target=reader, daemon=True); th.start()
        cmd = [binary, '-sp', 's.xyz', *args, '-charge', str(charge), '-gfnff.dump_charges', 'true', '-no_bmt',
               '-threads', '1', '-verbosity', '2']
        try:
            p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        finally:
            os.close(fd_w); th.join(10); os.close(fd_r)
        s = b''.join(buf).decode(); dumps = []; dec = json.JSONDecoder(); k = 0
        while True:
            while k < len(s) and s[k].isspace():
                k += 1
            if k >= len(s):
                break
            try:
                obj, k = dec.raw_decode(s, k); dumps.append(obj)
            except ValueError:
                dumps.append(None); break
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', out)
        res = {'rc': p.returncode, 'energy_eh': float(m.group(1)) if m else None, 'n_dumps': len(dumps)}
        v = re.findall(r'(\d+) variant\(s\)', out); res['ens_variants'] = int(v[-1]) if v else None
        res['q'], res['q_mode'] = blend_charges(dumps, out)
        if m is None:
            res['tail'] = out[-600:]
        return res
    finally:
        shutil.rmtree(d, ignore_errors=True)


# ---------------------------------------------------------------- analysis helpers
def ts_groups(sym, xyz, a, b):
    """Atom index sets (CH3, nucleophile a, leaving group b) for an [a-CH3-b]- structure (TS or complex).
    Methyl C = carbon with three H within 1.25 A; the rest is split into bonded components (1.3 x covalent radii);
    for a == b the component holding the lower atom index is called a."""
    n = len(sym); D = np.linalg.norm(xyz[:, None] - xyz[None], axis=2)
    me = None
    for i in range(n):
        if sym[i] == 'C':
            hs = [j for j in range(n) if sym[j] == 'H' and D[i, j] < 1.25]
            if len(hs) == 3:
                me = [i] + hs; break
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
            st += [j for j in rest if j not in seen and D[k, j] < 1.3 * (RCOV[sym[k]] + RCOV[sym[j]])]
        comps.append(sorted(c))

    def formula(c):
        hv = sorted(sym[i] for i in c if sym[i] != 'H'); nh = sum(sym[i] == 'H' for i in c)
        return {('C', 'N'): 'CN', ('O',): 'OH' if nh else 'O', ('S',): 'SH' if nh else 'S'}.get(tuple(hv), hv[0] if hv else '?')
    comps.sort(key=min)
    fa = [c for c in comps if formula(c) == a]; ca = fa[0]
    cb = [c for c in comps if c is not ca and formula(c) == b][0]
    return me, ca, cb


def dipole_debye(sym, xyz, q):
    m = np.array([MASS[s] for s in sym]); com = (m[:, None] * xyz).sum(0) / m.sum()
    return float(np.linalg.norm((np.array(q)[:, None] * (xyz - com) * ANG2BOHR).sum(0)) * AU2D)


def stats(errs):
    e = np.array([x for x in errs if x is not None and np.isfinite(x)])
    if len(e) == 0:
        return {'n': 0}
    return {'n': int(len(e)), 'MAD': float(np.mean(np.abs(e))), 'mean': float(np.mean(e)), 'maxabs': float(np.max(np.abs(e))),
            'RMS': float(np.sqrt(np.mean(e ** 2)))}


def additive_fit(rows):
    """err(a,b) = n_a + l_b, least squares with sum(l_b) = 0 (gauge); returns terms and residual RMS."""
    if len(rows) < 4:
        return None
    nu = sorted({r[0] for r in rows}); lg = sorted({r[1] for r in rows})
    A = []; y = []
    for a, b, e in rows:
        v = np.zeros(len(nu) + len(lg)); v[nu.index(a)] = 1; v[len(nu) + lg.index(b)] = 1; A.append(v); y.append(e)
    A.append(np.r_[np.zeros(len(nu)), np.ones(len(lg))] * 10); y.append(0.0)
    A = np.array(A); y = np.array(y); c, *_ = np.linalg.lstsq(A, y, rcond=None)
    res = (A @ c - y)[:-1]
    return {'nucleophile': dict(zip(nu, c[:len(nu)].round(3).tolist())), 'leaving': dict(zip(lg, c[len(nu):].round(3).tolist())),
            'resid_RMS': float(np.sqrt(np.mean(res ** 2))), 'n': len(rows),
            'RMS_raw': float(np.sqrt(np.mean(np.array([r[2] for r in rows]) ** 2)))}


# ---------------------------------------------------------------- per-variant evaluation
def evaluate(q0, S, R):
    """R: structure name -> run result for one variant. Returns the A1/SYM/A0 blocks."""
    def Ec(n):
        r = R.get(n); return None if r is None else r.get('energy_eh')

    out = {'A1': {}, 'SYM': {}, 'A0': {}}
    rows = []
    for jid in sorted(S):
        if not jid.startswith('A1_ts_'):
            continue
        tag = jid[6:]; a, b = tag.split('_')
        ts = load(q0, jid); o = {'a': a, 'b': b}
        # the IRC end points _F/_B are forward/backward along the imaginary mode, not reactant/product: classify each
        # complex by which group sits closer to the methyl carbon (a closer -> product complex b- ... CH3a)
        side_of = {}
        for side in ('F', 'B'):
            cn = f'A1_cplx_{tag}_{side}'
            if cn in S:
                cs, cx, _ = S[cn]
                try:
                    cme, cca, ccb = ts_groups(cs, cx, a, b)
                except (TypeError, IndexError):  # no intact CH3 (IRC end point left the SN2 channel, e.g. H abstraction)
                    o.setdefault('complex_excluded', []).append(side); continue
                da = min(np.linalg.norm(cx[i] - cx[cme[0]]) for i in cca); db = min(np.linalg.norm(cx[i] - cx[cme[0]]) for i in ccb)
                side_of[side] = 'P' if (a != b and da < db) else 'R'
        o['complex_sides'] = side_of
        for lvl, pre in (('cur', None), ('dlpno', 'X_dlpno_'), ('wb97x3c', 'X_wb97x3c_'), ('r2scan3c', '')):
            def e(n):
                return Ec(n) if lvl == 'cur' else energy(q0, (pre or '') + n)
            et = e(jid); sa = (e(f'A1_ion_{a}'), e(f'A1_mol_CH3{b}')); sb = (e(f'A1_ion_{b}'), e(f'A1_mol_CH3{a}'))
            q = {}
            if et is not None and None not in sa:
                q['fwd'] = (et - sum(sa)) * K
            if et is not None and None not in sb:
                q['rev'] = (et - sum(sb)) * K
            for side, rp in side_of.items():
                sep = sa if rp == 'R' else sb
                ec = e(f'A1_cplx_{tag}_{side}')
                if ec is not None and None not in sep:
                    q[f'bind_{rp}'] = (ec - sum(sep)) * K
                if ec is not None and et is not None:
                    q[f'central_{rp}'] = (et - ec) * K
            o[lvl] = q
        # charges and dipoles (TS): curcuma vs r2SCAN-3c Hirshfeld
        sym, xyz, _ = S[jid]; me, ca, cb = ts_groups(sym, xyz, a, b)
        hq = ts['hirshfeld']; cq = (R.get(jid) or {}).get('q')
        o['q_hirsh'] = {'CH3': sum(hq[i] for i in me), 'nu': sum(hq[i] for i in ca), 'lg': sum(hq[i] for i in cb)}
        if cq:
            o['q_cur'] = {'CH3': sum(cq[i] for i in me), 'nu': sum(cq[i] for i in ca), 'lg': sum(cq[i] for i in cb)}
            o['dip_cur_D'] = dipole_debye(sym, xyz, cq)
        o['dip_r2scan_D'] = float(np.linalg.norm(ts['dipole_au']) * AU2D)
        o['ens_variants'] = (R.get(jid) or {}).get('ens_variants')
        out['A1'][tag] = o
    # summary statistics against both references
    summ = {}
    for ref in ('dlpno', 'wb97x3c'):
        for qn in ('fwd', 'rev', 'bind_R', 'bind_P', 'central_R', 'central_P'):
            errs = [o['cur'][qn] - o[ref][qn] for o in out['A1'].values() if qn in o['cur'] and qn in o.get(ref, {})]
            summ[f'{qn}_vs_{ref}'] = stats(errs)
    for g in ('CH3', 'nu', 'lg'):
        summ[f'q_{g}_vs_hirsh'] = stats([o['q_cur'][g] - o['q_hirsh'][g] for o in out['A1'].values() if 'q_cur' in o])
    summ['dipole_TS_vs_r2scan_D'] = stats([o['dip_cur_D'] - o['dip_r2scan_D'] for o in out['A1'].values() if 'dip_cur_D' in o])
    # neutral CH3X dipoles
    dn = []
    for g in GROUPS:
        jid = f'A1_mol_CH3{g}'; r = load(q0, jid)
        if r and (R.get(jid) or {}).get('q'):
            sym, xyz, _ = S[jid]; dn.append(dipole_debye(sym, xyz, R[jid]['q']) - np.linalg.norm(r['dipole_au']) * AU2D)
    summ['dipole_CH3X_vs_r2scan_D'] = stats(dn)
    for ref in ('dlpno', 'wb97x3c'):
        rows = [(o['a'], o['b'], o['cur']['fwd'] - o[ref]['fwd']) for o in out['A1'].values()
                if 'fwd' in o['cur'] and 'fwd' in o.get(ref, {})]
        summ[f'additive_fwd_vs_{ref}'] = additive_fit(rows)
    # correlation of the forward-barrier error (vs DLPNO) with the charge error on the nucleophile / leaving group
    for g in ('nu', 'lg'):
        pr = [(o['cur']['fwd'] - o['dlpno']['fwd'], o['q_cur'][g] - o['q_hirsh'][g]) for o in out['A1'].values()
              if 'fwd' in o['cur'] and 'fwd' in o.get('dlpno', {}) and 'q_cur' in o]
        if len(pr) > 3 and np.std([p[1] for p in pr]) > 1e-9:
            summ[f'corr_fwd_err_vs_dq_{g}'] = {'r': float(np.corrcoef(np.array(pr).T)[0, 1]), 'n': len(pr)}
    # split of the barrier error (as REV_GFNFF_RWP3_SN2): intrinsic I = (err_fwd + err_rev)/2 (TS against the mean of
    # both channels) and reaction error err_fwd - err_rev = error of E(a-) + E(CH3b) - E(b-) - E(CH3a) (species only)
    for ref in ('dlpno', 'wb97x3c'):
        I = {}; rx = {}
        for t, o in out['A1'].items():
            if all(k in o['cur'] and k in o.get(ref, {}) for k in ('fwd', 'rev')):
                ef = o['cur']['fwd'] - o[ref]['fwd']; er = o['cur']['rev'] - o[ref]['rev']
                I[t] = (ef + er) / 2
                if o['a'] != o['b']:
                    rx[t] = ef - er
        summ[f'intrinsic_vs_{ref}'] = stats(list(I.values())); summ[f'intrinsic_vs_{ref}_per_TS'] = I
        summ[f'rxn_vs_{ref}'] = stats(list(rx.values()))
        # relative methyl-cation affinity error per group: [E(CH3X) - E(X-)]_cur - [..]_ref, gauge F = 0 (CH3+ cancels)
        lvlpre = 'X_dlpno_' if ref == 'dlpno' else 'X_wb97x3c_'
        g = {}
        for X in GROUPS:
            ec = (Ec(f'A1_mol_CH3{X}'), Ec(f'A1_ion_{X}')); er_ = (energy(q0, f'{lvlpre}A1_mol_CH3{X}'), energy(q0, f'{lvlpre}A1_ion_{X}'))
            if None not in ec + er_:
                g[X] = ((ec[0] - ec[1]) - (er_[0] - er_[1])) * K
        if 'F' in g:
            summ[f'mca_err_rel_F_vs_{ref}'] = {X: round(v - g['F'], 2) for X, v in g.items()}
    # TS charge errors against the intrinsic error (vs DLPNO)
    I = summ['intrinsic_vs_dlpno_per_TS']
    for gname in ('CH3', 'nu', 'lg'):
        pr = [(I[t], o['q_cur'][gname] - o['q_hirsh'][gname]) for t, o in out['A1'].items() if t in I and 'q_cur' in o]
        if len(pr) > 3 and np.std([p[1] for p in pr]) > 1e-9:
            summ[f'corr_I_vs_dq_{gname}'] = {'r': float(np.corrcoef(np.array(pr).T)[0, 1]), 'n': len(pr)}
    out['summary'] = summ
    # symmetric scans
    for X in ('F', 'Cl', 'Br', 'I'):
        r = load(q0, f'A1_sym_{X}')
        if r is None:
            continue
        names = [n for n in sorted(S) if n.startswith(f'SYM_{X}_')]
        ec = np.array([Ec(n) if Ec(n) is not None else np.nan for n in names]); er = np.array(r['energies_eh'], float)
        cr = (ec - np.nanmin(ec)) * K; rr = (er - np.nanmin(er)) * K
        o = {'n': len(names), 'rms_vs_r2scan': float(np.sqrt(np.nanmean((cr - rr) ** 2))),
             'max_jump_cur': float(np.nanmax(np.abs(np.diff(ec))) * K), 'max_jump_r2scan': float(np.nanmax(np.abs(np.diff(er))) * K)}
        qc = []; hc = []; asym = []
        for k, n in enumerate(names):  # symmetric stretch (both C-X equal): charge on CH3 and the X1/X2 asymmetry
            sym, xyz, _ = S[n]; me = [i for i, s in enumerate(sym) if s in ('C', 'H')]; xs = [i for i, s in enumerate(sym) if s == X]
            cq = (R.get(n) or {}).get('q') or [np.nan] * len(sym)
            qc.append(sum(cq[i] for i in me)); hc.append(sum(r['hirshfeld'][k][i] for i in me)); asym.append(abs(cq[xs[0]] - cq[xs[1]]))
        o['d_CX_A'] = [float(np.linalg.norm(S[n][1][S[n][0].index(X)] - S[n][1][S[n][0].index('C')])) for n in names]
        o['q_CH3_cur'] = [float(x) for x in qc]; o['q_CH3_hirsh'] = [float(x) for x in hc]
        o['q_CH3_MAD'] = float(np.nanmean(np.abs(np.array(qc) - np.array(hc)))); o['q_X_asym_max'] = float(np.nanmax(asym))
        o['E_rel_cur'] = cr.tolist(); o['E_rel_r2scan'] = rr.tolist()
        out['SYM'][X] = o
    # BH76 SN2 (A0): as analyze_q0.py a0()
    ent = []
    for l in open(f'{GM}/.res'):
        m = re.match(r'\$tmer\s+(.*?)\s+x\s+(.*?)\s+\$w\s+(-?\d+\.?\d*)', l.strip())
        if not m:
            continue
        sp = [s.replace('/$f', '') for s in m.group(1).split()]; co = [int(c) for c in m.group(2).split()]
        if not any(s in ('fch3fts', 'clch3clts', 'fch3clts', 'hoch3fts') for s in sp):
            continue
        es = [Ec(f'BH76_{s}') for s in sp]
        if None in es:
            continue
        calc = sum(c * e for c, e in zip(co, es)) * K
        if sp not in [x['species'] for x in ent]:
            ent.append({'species': sp, 'ref': float(m.group(3)), 'calc': calc, 'err': calc - float(m.group(3))})
    ints = {}
    for o in ent:
        if len(o['species']) == 3:
            ints.setdefault([s for s in o['species'] if s.endswith('ts')][0], []).append(o['err'])
    out['A0'] = {'entries': ent, 'MAD_entries': stats([o['err'] for o in ent]),
                 'intrinsic': {k: float(np.mean(v)) for k, v in ints.items() if len(v) == 2},
                 'complex_entries': stats([o['err'] for o in ent if len(o['species']) == 2]),
                 'separated_entries': stats([o['err'] for o in ent if len(o['species']) == 3])}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--curcuma', default=f'{REPO}/release_m/curcuma')
    ap.add_argument('--q0', default=os.path.normpath(f'{REPO}/../_q0_orca'))
    ap.add_argument('--out', default=f'{REPO}/test_cases/revgfnff_q1_holdout')
    ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--variants', default=','.join(VARIANTS))
    ap.add_argument('--csr-table', action='append', default=[], metavar='NAME:SPEC',
                    help='extra variant csr_NAME: b2 + rev_charge_state_ref with rev_charge_state_ref_values SPEC')
    a = ap.parse_args()
    extra = []
    for t in a.csr_table:
        name, spec = t.split(':', 1)
        v = f'csr_{name}'
        VARIANTS[v] = ['-method', 'revgfnff', '-gfnff.rev_charge_state_ref', 'true', '-gfnff.rev_charge_state_ref_values', spec]
        BASE_OF[v] = 'rev_b2'; extra.append(v)
    global TMPROOT
    TMPROOT = f'{a.out}/_tmp'; os.makedirs(TMPROOT, exist_ok=True); binary = os.path.abspath(a.curcuma)
    S = collect_structures(a.q0)
    cpath = f'{a.out}/sp_cache.json'; cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    vnames = a.variants.split(',') + [v for v in extra if v not in a.variants.split(',')]
    todo = [(v, n) for v in vnames for n in S if f'{v}|{n}|{" ".join(VARIANTS[v])}' not in cache]
    print(f'{len(S)} structures, {len(vnames)} variants, {len(todo)} single points to run')

    def work(t):
        v, n = t; sym, xyz, ch = S[n]; return t, run_sp(binary, VARIANTS[v], sym, xyz, ch)
    with ThreadPoolExecutor(a.jobs) as ex:
        for k, ((v, n), r) in enumerate(ex.map(work, todo)):
            cache[f'{v}|{n}|{" ".join(VARIANTS[v])}'] = r
            if k % 200 == 199:
                json.dump(cache, open(cpath, 'w'))
    json.dump(cache, open(cpath, 'w'))
    full = {'binary': binary, 'q0': a.q0, 'variants': {v: VARIANTS[v] for v in vnames}, 'results': {}, 'effect': {}}
    perv = {v: {n: cache[f'{v}|{n}|{" ".join(VARIANTS[v])}'] for n in S} for v in vnames}
    for v in vnames:
        fails = [n for n, r in perv[v].items() if r.get('energy_eh') is None]
        full['results'][v] = evaluate(a.q0, S, perv[v]); full['results'][v]['failed'] = fails
        b = BASE_OF.get(v)
        if b in perv:
            d = [abs(perv[v][n]['energy_eh'] - perv[b][n]['energy_eh']) * K for n in S
                 if perv[v][n].get('energy_eh') is not None and perv[b][n].get('energy_eh') is not None]
            full['effect'][v] = {'base': b, 'n': len(d), 'n_changed_gt_1e-4': int(sum(x > 1e-4 for x in d)),
                                 'max_abs_dE_kcal': float(max(d)) if d else None}
    json.dump(full, open(f'{a.out}/q1_holdout.json', 'w'), indent=1)
    # short table
    print(f'\n{"variant":16s} {"fwd-DLPNO MAD/mean/max (n)":>30s} {"fwd-wB97X MAD (n)":>18s} {"bindR-DLPNO MAD (n)":>20s}'
          f' {"q_nu MAD":>9s} {"q_lg MAD":>9s} {"BH76 sep MAD":>12s}  intrinsic I (BH76 TS)')
    for v in vnames:
        s = full['results'][v]['summary']; f = s['fwd_vs_dlpno']; w = s['fwd_vs_wb97x3c']; bF = s['bind_R_vs_dlpno']
        A0 = full['results'][v]['A0']
        print(f'{v:16s} {f["MAD"]:8.2f}/{f["mean"]:+7.2f}/{f["maxabs"]:6.2f} ({f["n"]:2d}) {w["MAD"]:10.2f} ({w["n"]:2d})'
              f' {bF.get("MAD", float("nan")):12.2f} ({bF["n"]:2d}) {s["q_nu_vs_hirsh"]["MAD"]:9.3f} {s["q_lg_vs_hirsh"]["MAD"]:9.3f}'
              f' {A0["separated_entries"].get("MAD", float("nan")):12.2f}  '
              + ' '.join(f'{k} {x:+.1f}' for k, x in A0['intrinsic'].items()))
    print('\neffect vs base (structures with |dE| > 1e-4 kcal/mol):',
          {v: (e['base'], e['n_changed_gt_1e-4'], e['n'], round(e['max_abs_dE_kcal'], 3)) for v, e in full['effect'].items()})
    print('failed single points:', {v: len(full['results'][v]['failed']) for v in vnames})
    print('written', f'{a.out}/q1_holdout.json')


if __name__ == '__main__':
    main()
