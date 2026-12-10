#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 10, 2026, RWP-Q F1.16; AI-generated, machine-run only, not reviewed).
"""F1.16: offline first-order (Hellmann-Feynman) Jacobian of the PA errors and the sentinel sets with respect to the
neighbour-effect directions of docs/REV_GFNFF_NEIGHBOUR_EFFECT_DESIGN_2026-12-12.md (section 3b):

  D3' dgam_ff_Z : dgam_i = (1 + l_Z) ff_i qa_i              (eeq_solver.cpp calculateDgam, Phase 2 only)
  D3' alp_ff_Z  : alpeeq_i = (alp_Z + (1 + m_Z) ff_Z qa_i)^2  (gfnff_method.cpp calculateAlpeeq, Phase 2 only)
  D1  a         : dxi_i += a sum_j b_ij (chi_j - chi_i)     (b_ij = topology bond, chi = chi_eeq table)
  D2  b         : dgam_i += b sum_j b_ij (J_j - J_i)        (J_Z = gam_Z + sqrt(2/pi) / alp_Z, alp unsquared)

for Z in C, N, O, S, P, H, F, Cl (alp ff is 0 for H and P: those two columns are identically zero and dropped).
Data: f116_run.py base pass (797 structures, frozen binary a8c2bedf, b2). Per structure the Phase-2 system is rebuilt in
numpy from the dump (Z, cn, qa, q2), the geometry, the element tables of gfnff_par.h, the printed dxi table and dgam
factors INFERRED from the stationarity of the dumped q2 (A q - x = mu_fragment): every atom's ff must be one of the
calculateDgam values; the rebuilt system must reproduce q2 and the dumped Phase-2 Coulomb energy.
Hellmann-Feynman: q2 minimises the Coulomb functional, so dE/dp = 1/2 q^T (dA/dp) q - q^T dx/dp at fixed q, provided no
other energy term reads q2, dgam, alpeeq or dxi (design note 2.1: Vermutung; D4 and hbq read qa).
Decisions fixed before any Jacobian was seen are marked [pre] in PRE below and printed.
usage: python3 f116_jacobian.py > f116_jacobian.out     (writes f116_jacobian.json)
"""
import json, os, sys
from math import erf, sqrt, pi
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f112_runner as R  # noqa: E402  (tables, structure lists, sentinel names)
import f112_c1_jacobian as C  # noqa: E402  (species, reactions, PA error convention, centring)

SP = f'{HERE}/f116_sp'
BOHR = 0.529177210903; KCAL = R.AU2KCAL; TS2P = 0.797884560802866
KNOWN = {'PArel': 31.009, 'AHB21': 8.751, 'CHB6': 2.406, 'IL16': 71.07, 'PA26': 1009.28, 'BH76': 27.294, 'W4-11': 46.860,
         'S66': 0.825, 'PCONF21': 1.687, 'SCONF': 1.945}
ELS = {'C': 6, 'N': 7, 'O': 8, 'S': 16, 'P': 15, 'H': 1, 'F': 9, 'Cl': 17}
METAL1 = {3, 4, 11, 12, 13, 19, 20}
PYYKKO = {1: .32, 3: 1.33, 4: 1.02, 5: .85, 6: .75, 7: .71, 8: .63, 9: .64, 11: 1.55, 13: 1.26, 14: 1.16, 15: 1.11, 16: 1.03,
          17: .99, 19: 1.96, 35: 1.14, 53: 1.33}
PRE = [
    "[pre] gate measures as F1.12: PA = RMS of the (element, role)-centred change of the 64 errors; dN = RMS over the 10 sets of "
    "the per-set RMS change of the 406 reaction energies; ratio = dPA / (20 dN); directions = generalized eigenvectors of "
    "(PA metric, sentinel metric) within each family",
    "[pre] families: D3' (14 columns: dgam_ff of C N O S P H F Cl, alp_ff of C N O S F Cl), D3'-dgam (8), D3'-alp (6), D1 (a), D2 (b), "
    "D1+D2 (a, b)",
    "[pre] step: the note fixes no number for ||u||; the step is bounded by the abort limits instead: |delta dgam_i| <= 0.45 and "
    "|delta dxi_i| <= 0.45 at every atom of the 797 structures, and |l_Z|, |m_Z| <= 1 (an ff factor at most doubled or removed)",
    "[pre] gate: a direction with ratio >= 3 AND, at a step inside the abort limits, dPA >= 20 kcal/mol AND N series "
    "[PA((CH3)2N-) - PA(NH2-), model change] <= -40 kcal/mol; sign of u chosen so that the N series shrinks",
    "[pre] second order: numpy re-solve of the rebuilt Phase-2 system (fragment sums fixed at the dumped values) for the two "
    "best directions at the gate step (or at the abort limit), curvature |e+ + e- - 2 e0| / |e+ - e-| <= 0.5",
    "[pre] HF check: central difference of the re-solved numpy energy (h = 1e-4) against the HF derivative on 3 structures "
    "(CH3O-, (CH3)2N-, one IL16 ion pair) for all 16 parameters; an FD over curcuma itself is not possible (param_json cannot "
    "express D1, D2, D3', design note 3a)",
]
DEC = [   # decisions taken during the work (after the base pass; the rebuild fixes below came after a FIRST printout of sections 5-7)
    "base pass at verbosity 3 (dxi table, neighbour counts, ensemble lines); energies equal the b2 numbers (section 1)",
    "dgam factors are inferred from the stationarity of the dumped q2 instead of re-implementing calculateDgam (the printed "
    "hybridisation label differs from the one calculateDgam uses, F1.10); every atom must take one admissible factor",
    "bond list (D1/D2): geometric Pyykkoe criterion, factor per structure matched to the printed neighbour counts and the dumped "
    "nfrag; EEQ fragments matched separately where they differ from the neighbour graph (H-transfer TS)",
    "Coulomb check reference: blended Coulomb of frag_charge_model ensembles (29 single-variant, 3 three-variant structures); "
    "minus the cation-ligand induction (formal charge only, reads no q2) for the 6 CHB6 complexes",
    "fault: run 1 used one bond factor (1.25) and the plain Coulomb term; 41 structures failed the check (CHB6, BH76 ensembles, TS "
    "fragments); bond/fragment matching and the blended/induction reference were added after its sections 5-7 had been printed "
    "(gate, families and limits unchanged; verdict the same in both runs)",
    "4 structures where the check fails (BH76 clch3clts, fch3fts, hoch3fts: 3 variants with non-integer fragment sums from "
    "rev_frag_soft_charge; hfch3ts: EEQ fragments not reproduced) stay in with the dump-based derivative (not exact)",
    "alp_ff of H and P is 0 in calculateAlpeeq: those two columns are identically zero and dropped (14 D3' columns)",
    "second order run for the two best ratios (pre) plus the D3'-dgam #1 direction and the two N columns (both post hoc); section 9 post hoc",
]


def tables():
    t = R.default_tables()
    return {k: np.array(v) for k, v in t.items()}


def read_xyz(p):
    L = open(p).read().split('\n'); n = int(L[0])
    el = [l.split()[0] for l in L[2:2 + n]]
    return el, np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def dgam_cands(Z):
    if Z == 1: return [-0.08]
    if Z == 5: return [-0.05]
    if Z == 6: return [-0.27, -0.45, -0.34]
    if Z == 7: return [-0.13, -0.14, -0.16]
    if Z == 8: return [-0.15, -0.08]
    if Z == 9: return [0.10]
    if Z in METAL1: return [-0.08]
    return {35: [-0.11], 53: [-0.07]}.get(Z, [-0.02])


def alp_ff(Z):
    if Z == 6: return 0.09
    if Z == 7: return -0.21
    if Z in (8, 16, 34): return -0.03
    if Z in (9, 17, 35, 53): return 0.50
    if Z in METAL1: return 0.3
    return 0.0


class Struct:
    """Rebuilt Phase-2 EEQ system of one structure."""

    def __init__(self, sid, rec, T):
        self.sid = sid; d = f"{SP}/{rec['dir']}"
        dump = json.load(open(f"{d}/{rec['dump']}"))
        self.el, Ra = read_xyz(f'{d}/s.xyz'); self.R = Ra / BOHR; n = self.n = len(self.el)
        self.Z = np.array([a['Z'] for a in dump['atoms']]); self.cn = np.array([a['cn'] for a in dump['atoms']])
        self.qa = np.array([a['q_phase1'] for a in dump['atoms']]); self.q = np.array([a['q_phase2'] for a in dump['atoms']])
        self.ecoul_dump = dump['e_coulomb_phase2']; self.nfrag_dump = dump['nfrag']; self.rec = rec
        z = self.Z - 1
        self.chi, self.gam, self.alp, self.cnf = T['chi_eeq'][z], T['gam_eeq'][z], T['alpha_eeq'][z], T['cnf_eeq'][z]
        self.dxi = np.array(rec['dxi']) if rec['dxi_ok'] else np.zeros(n)
        self.ffa = np.array([alp_ff(int(Z)) for Z in self.Z]); self.s = self.ffa * self.qa
        self.alpeeq = (self.alp + self.s) ** 2
        # distances, bonds, fragments
        D = np.linalg.norm(self.R[:, None] - self.R[None], axis=2); self.D = D
        rc = np.array([PYYKKO[int(Z)] for Z in self.Z]) / BOHR
        # bond list for D1/D2 and the fragments: geometric criterion, factor chosen per structure so that every atom's
        # degree equals the neighbour count printed by curcuma (generateGFNFFTorsions); metal atoms with and without bonds
        # (and, where possible, whose connected components number the dumped nfrag)
        self.deg_ok = False; self.bond_factor = None; nnb = rec['nnb'] if n > 1 else [0]; Bdeg = None
        for fac in (1.25, 1.2, 1.3, 1.15, 1.35, 1.4, 1.1, 1.45, 1.5, 1.6, 1.7):
            for nometal in (False, True):
                B = (D < fac * (rc[:, None] + rc[None])) & ~np.eye(n, dtype=bool)
                if nometal:
                    for i in range(n):
                        if self.Z[i] in METAL1: B[i, :] = B[:, i] = False
                if nnb is not None and list(B.sum(1).astype(int)) == nnb:
                    if Bdeg is None: Bdeg = (B, (fac, nometal))
                    if self.components(B)[1] == dump['nfrag']:
                        self.deg_ok = True; self.bond_factor = (fac, nometal); break
            if self.deg_ok: break
        if not self.deg_ok:
            if Bdeg is not None: B, self.bond_factor = Bdeg; self.deg_ok = True
            else: B = (D < 1.25 * (rc[:, None] + rc[None])) & ~np.eye(n, dtype=bool)
        self.B = B.astype(float)
        self.parse_log(f'{d}/out.log.gz')
        self.frag, self.nfrag = self.components(B)
        if self.nfrag != dump['nfrag']:   # EEQ fragments of curcuma differ from the neighbour graph (H-transfer TS)
            for fac in (1.2, 1.15, 1.1, 1.05, 1.0, 0.95, 0.9, 1.3, 1.4, 1.5):
                Bf = (D < fac * (rc[:, None] + rc[None])) & ~np.eye(n, dtype=bool)
                lab, nf = self.components(Bf)
                if nf == dump['nfrag']: self.frag, self.nfrag = lab, nf; break
        self.Qf = np.array([self.q[self.frag == k].sum() for k in range(self.nfrag)])

    @staticmethod
    def components(B):
        n = len(B); lab = -np.ones(n, int); f = 0
        for i in range(n):
            if lab[i] >= 0: continue
            st = [i]; lab[i] = f
            while st:
                k = st.pop()
                for j in np.where(B[k])[0]:
                    if lab[j] < 0: lab[j] = f; st.append(j)
            f += 1
        return lab, f

    def parse_log(self, path):
        """frag_charge_model ensemble variants (atom map, fragment charges, weights), blended Coulomb, cation induction."""
        import gzip, re
        t = re.sub(r'\x1b\[[0-9;]*m', '', gzip.open(path, 'rt').read())
        self.induction = sum(float(x) for x in re.findall(r'Cation-ligand induction \(workspace\): (\S+) Eh', t)[-1:])
        self.variants = []; self.coul_blended = None
        blk = t.split('frag_charge_model ensemble:')
        if len(blk) > 1:
            last = blk[-1]
            for a, qq, w in re.findall(r'variant a,([\d,]+)\|q,([-\d,]+)\s+weight (\S+)', last):
                self.variants.append((np.array([int(v) - 1 for v in a.split(',')]), np.array([float(v) for v in qq.split(',')]), float(w)))
            m = re.search(r'blended: Coulomb ([-+0-9.eE]+)', last)
            if m: self.coul_blended = float(m.group(1))

    def coul_ref(self):
        c = self.coul_blended if self.coul_blended is not None else self.rec['Coulomb']
        return c - self.induction

    def A0(self, alpeeq):
        n = self.n; A = np.zeros((n, n)); D = self.D
        a = alpeeq
        for i in range(n):
            A[i, i] = self.gam[i] + TS2P / sqrt(a[i])
            for j in range(i):
                A[i, j] = A[j, i] = erf(D[i, j] / sqrt(a[i] + a[j])) / D[i, j]
        return A

    def x0(self):
        return -self.chi + self.dxi + self.cnf * np.sqrt(self.cn)

    def infer(self):
        """dgam factors and amide-H shifts from stationarity of the dumped q2."""
        A0 = self.A0(self.alpeeq); r0 = A0 @ self.q - self.x0(); n = self.n
        self.ff = np.zeros(n); self.amide = np.zeros(n); self.unexplained = []; self.infer_dev = 0.0
        for f in range(self.nfrag):
            idx = np.where(self.frag == f)[0]
            cand = {}
            for i in idx:
                opts = [(c, 0.0) for c in dgam_cands(int(self.Z[i]))] + ([(-0.08, 0.02)] if self.Z[i] == 1 else [])
                cand[i] = [(c, s, r0[i] + c * self.qa[i] * self.q[i] + s) for c, s in opts]
            mus = [m for i in idx for *_, m in cand[i]]
            # mu with the largest support; ties -> the one supported by the most rule-default candidates
            best, bs = None, (-1, -1)
            for m in mus:
                sup = sum(1 for i in idx if any(abs(mm - m) < 2e-6 for *_, mm in cand[i]))
                dflt = sum(1 for i in idx if abs(cand[i][0][2] - m) < 2e-6)
                if (sup, dflt) > bs: bs, best = (sup, dflt), m
            for i in idx:
                ok = [(c, s, m) for c, s, m in cand[i] if abs(m - best) < 2e-6]
                if not ok:
                    self.unexplained.append(int(i)); c, s, m = min(cand[i], key=lambda t: abs(t[2] - best))
                else:
                    c, s, m = ok[0]
                self.ff[i], self.amide[i] = c, s
                self.infer_dev = max(self.infer_dev, abs(m - best)) if ok else self.infer_dev
        self.dgam = self.ff * self.qa

    def system(self, p=None):
        """A, x for parameter vector p (dict); p = None: base."""
        p = p or {}
        dg = self.dgam.copy(); s = self.s.copy(); x = self.x0() - self.amide
        for k, v in p.items():
            if v == 0.0: continue
            if k.startswith('dgam_ff_'):
                m = self.Z == ELS[k[8:]]; dg[m] += v * self.dgam[m]
            elif k.startswith('alp_ff_'):
                m = self.Z == ELS[k[7:]]; s[m] += v * self.s[m]
            elif k == 'D1_a':
                x += v * (self.B @ self.chi - self.B.sum(1) * self.chi)
            elif k == 'D2_b':
                J = self.gam + TS2P / self.alp; dg += v * (self.B @ J - self.B.sum(1) * J)
        A = self.A0((self.alp + s) ** 2); A[np.diag_indices(self.n)] += dg
        return A, x

    def solve(self, p=None):
        A, x = self.system(p); n, f = self.n, self.nfrag
        M = np.zeros((n + f, n + f)); M[:n, :n] = A
        for k in range(f):
            M[n + k, :n] = M[:n, n + k] = (self.frag == k)
        rhs = np.concatenate([x, self.Qf]); q = np.linalg.solve(M, rhs)[:n]
        return q, 0.5 * q @ A @ q - q @ x

    def hf(self, keys):
        """Hellmann-Feynman derivatives dE/dp (Eh per unit parameter) at the dumped q2."""
        q = self.q; out = {}
        J = self.gam + TS2P / self.alp
        for k in keys:
            if k.startswith('dgam_ff_'):
                m = self.Z == ELS[k[8:]]; out[k] = 0.5 * float((self.dgam[m] * q[m] ** 2).sum())
            elif k.startswith('alp_ff_'):
                m = (self.Z == ELS[k[7:]]) & (self.s != 0)
                if not m.any(): out[k] = 0.0; continue
                sa = self.alp + self.s; a = sa ** 2; da = np.where(m, 2 * sa * self.s, 0.0)
                g = 0.0
                for i in range(self.n):
                    if m[i]: g += 0.5 * q[i] ** 2 * TS2P * (-self.s[i] / sa[i] ** 2)
                    for j in range(i):
                        if da[i] == 0 and da[j] == 0: continue
                        gg = 1 / sqrt(a[i] + a[j]); r = self.D[i, j]
                        g += q[i] * q[j] * (-(gg ** 3) / sqrt(pi) * np.exp(-(r * gg) ** 2) * (da[i] + da[j]))
                out[k] = float(g)
            elif k == 'D1_a':
                out[k] = -float(q @ (self.B @ self.chi - self.B.sum(1) * self.chi))
            elif k == 'D2_b':
                out[k] = 0.5 * float(q ** 2 @ (self.B @ J - self.B.sum(1) * J))
        return out

    def increments(self, keys):
        """per-parameter max |delta dgam| / |delta dxi| / max relative change per unit parameter (abort limits)."""
        J = self.gam + TS2P / self.alp; o = {}
        for k in keys:
            if k.startswith('dgam_ff_'): o[k] = np.abs(np.where(self.Z == ELS[k[8:]], self.dgam, 0.0))
            elif k.startswith('alp_ff_'): o[k] = np.zeros(self.n)
            elif k == 'D1_a': o[k] = np.abs(self.B @ self.chi - self.B.sum(1) * self.chi)
            elif k == 'D2_b': o[k] = np.abs(self.B @ J - self.B.sum(1) * J)
        return o


def main():
    T = tables()
    X = json.load(open(f'{SP}/extract.json'))
    print(f"F1.16 offline Jacobian, base pass {X['meta']['binary']} md5 {X['meta']['md5']}, n = {X['meta']['n']} structures\n")
    for p in PRE: print('  ' + p)
    S = {sid: Struct(sid, rec, T) for sid, rec in X['structures'].items()}
    E = {sid: s.rec['E'] for sid, s in S.items()}

    # ---- 1. reproduction of the b2 numbers
    rx = C.reactions(); sp = C.species(); err0 = C.pa_errors(E)
    dev = max(abs(err0[i] - sp[i]['err_b2']) for i in range(len(sp)))
    v0 = C.rx_values(rx, E); sub = np.array([r.subset for r in rx]); ref = np.array([r.ref for r in rx])
    mad = {s: float(np.mean(np.abs(v0[sub == s] - ref[sub == s]))) for s in R.SENTINELS}
    print(f'\n1. reproduction: PA errors vs f14 err_b2 max |dev| {dev:.1e} kcal/mol (n = {len(sp)}); sentinel MAD (n reactions):')
    print('   ' + ', '.join(f"{s} {mad[s]:.3f} ({(sub == s).sum()}; known {KNOWN[s]})" for s in R.SENTINELS))
    rep_ok = dev < 1e-4 and all(abs(mad[s] - KNOWN[s]) < 0.006 for s in R.SENTINELS)
    print(f'   reproduction passed: {rep_ok}')

    # ---- 2. rebuild and validation
    for s in S.values(): s.infer()
    rows = []
    for sid, s in S.items():
        q, e = s.solve()
        rows.append((sid, s.n, s.nfrag == s.nfrag_dump, s.deg_ok, len(s.unexplained), float(np.max(np.abs(q - s.q))),
                     abs(e - s.ecoul_dump), abs(e - s.coul_ref()), s.rec['n_dump_saves']))
    rows_a = np.array([r[5:8] for r in rows])
    frag_bad = [r[0] for r in rows if not r[2]]; deg_bad = [r[0] for r in rows if not r[3]]
    unex = [(r[0], r[4]) for r in rows if r[4]]
    print(f'\n2. Phase-2 rebuild (n = {len(rows)}): fragments = dump nfrag in {len(rows) - len(frag_bad)}; bond degrees = log in '
          f'{len(rows) - len(deg_bad)}; atoms with no admissible dgam factor: {sum(u for _, u in unex)} in {len(unex)} structures')
    print(f'   max |q_rebuild - q2_dump| {rows_a[:, 0].max():.1e} (median {np.median(rows_a[:, 0]):.1e}); '
          f'|E_rebuild - e_coulomb_phase2(dump)| max {rows_a[:, 1].max():.1e} Eh; |E_rebuild - Coulomb term| max {rows_a[:, 2].max():.1e} Eh')
    hf_bad = [r[0] for r in rows if r[7] > 1e-6 or r[5] > 1e-5 or not r[2] or r[4]]
    print(f'   structures where the rebuilt functional is NOT the Coulomb term (blended for ensembles, minus cation induction) to 1e-6 Eh or q off by > 1e-5 (HF not exact): '
          f'{len(hf_bad)}: {hf_bad[:30]}')
    for r in rows:
        if r[0] in hf_bad[:30]:
            print(f'     {r[0]}: n {r[1]}, frag ok {r[2]}, deg ok {r[3]}, unexplained {r[4]}, dq {r[5]:.1e}, dE dump {r[6]:.1e}, '
                  f'dE Coulomb {r[7]:.1e}, dump saves {r[8]}')
    if frag_bad: print(f'   fragment mismatches: {frag_bad}')
    if deg_bad: print(f'   degree mismatches (D1/D2 bonds): {deg_bad[:20]} ({len(deg_bad)})')
    ffc = {}
    for s in S.values():
        for Z, f, qa in zip(s.Z, s.ff, s.qa):
            if abs(qa) > 1e-3: ffc.setdefault(int(Z), {}).setdefault(float(f), 0); ffc[int(Z)][float(f)] += 1
    print(f'   inferred dgam factors (atoms with |qa| > 1e-3): {ffc}; amide H shifts: {int(sum((s.amide > 0).sum() for s in S.values()))}')

    keys = [f'dgam_ff_{e}' for e in ELS] + [f'alp_ff_{e}' for e in ELS if alp_ff(ELS[e]) != 0] + ['D1_a', 'D2_b']
    # ---- 3. HF check against numpy central differences
    print('\n3. HF derivative vs central difference of the re-solved numpy energy (h = 1e-4), Eh per unit parameter:')
    chk = {}
    for sid in ('PA/A8_CH3O_m', 'PA/A9_Me2N', 'IL16/008'):
        s = S[sid]; g = s.hf(keys); worst = 0.0
        for k in keys:
            ep = s.solve({k: 1e-4})[1]; em = s.solve({k: -1e-4})[1]; fd = (ep - em) / 2e-4
            worst = max(worst, abs(fd - g[k]) / max(1e-6, abs(g[k])))
            chk[f'{sid}|{k}'] = (g[k], fd)
        print(f'   {sid}: max relative |HF - FD| over {len(keys)} parameters {worst:.1e}; largest |dE/dp| {max(abs(v) for v in g.values()):.3e}')

    # ---- 4. Jacobians (kcal/mol per unit parameter)
    G = {sid: s.hf(keys) for sid, s in S.items()}
    JPA = np.zeros((len(sp), len(keys))); JN = np.zeros((len(rx), len(keys)))
    for j, k in enumerate(keys):
        d = {sid: G[sid][k] for sid in S}
        JPA[:, j] = np.array([(d[f"PA/{t['neutral_job']}"] - d[f"PA/{t['ion_job']}"]) * KCAL for t in sp])
        JN[:, j] = np.array([sum(c * d[f"{R.GR.structure_dir(r.subset)}/{x}"] for x, c in zip(r.species, r.coeffs)) * KCAL for r in rx])
    lab = [t['label'] for t in sp]; iN0, iN2 = lab.index('NH2-'), lab.index('(CH3)2N-')
    ser = JPA[iN2] - JPA[iN0]
    print(f"\n4. N series (CH3)2N- minus NH2-: model {sp[iN2]['pa_b2'] - sp[iN0]['pa_b2']:+.1f}, err {err0[iN2] - err0[iN0]:+.1f} kcal/mol; "
          f'd(series)/dp per unit parameter:')
    print('   ' + ', '.join(f'{k} {v:+.1f}' for k, v in zip(keys, ser)))
    # abort limits: per unit parameter, max increment over all atoms of all 797 structures
    inc = {k: max(float(s.increments([k])[k].max()) for s in S.values()) for k in keys}
    lim = np.array([min(1.0, 0.45 / inc[k]) if k.startswith('dgam') else (1.0 if k.startswith('alp') else 0.45 / inc[k]) for k in keys])
    print('   abort limit |p_k| <= ' + ', '.join(f'{k} {l:.3g}' for k, l in zip(keys, lim)))

    g = C.groups(); n = len(sp); Jc = np.column_stack([C.center(g, JPA[:, j]) for j in range(len(keys))])
    fam = {"D3'": [k for k in keys if k[:3] in ('dga', 'alp')], "D3'-dgam": [k for k in keys if k.startswith('dgam')],
           "D3'-alp": [k for k in keys if k.startswith('alp')], 'D1': ['D1_a'], 'D2': ['D2_b'], 'D1+D2': ['D1_a', 'D2_b']}
    out = {'keys': keys, 'J_PA': JPA.tolist(), 'J_N': JN.tolist(), 'series_grad': ser.tolist(), 'limits': lim.tolist(),
           'reproduction': {'pa_dev': dev, 'mad': mad, 'ok': rep_ok}, 'hf_not_exact': hf_bad, 'hf_check': chk, 'families': {}}
    print('\n5. generalized directions per family (ratio = dPA / (20 dN), scale free); scaled to the abort limit (largest t with '
          '|t u_k| <= limit_k), sign: N series shrinks')
    print('| family | # | ratio | at limit: dPA | dN rms | worst set | N series | dPA=20 needs t/t_lim | largest components |')
    seen = 0; best = []
    for fname, fk in fam.items():
        idx = [keys.index(k) for k in fk]; Jf = Jc[:, idx]; JNf = JN[:, idx]
        A = Jf.T @ Jf / n
        BN = sum(JNf[sub == s].T @ JNf[sub == s] / (sub == s).sum() for s in R.SENTINELS) / len(R.SENTINELS)
        P = len(idx); Bm = BN + 1e-12 * np.trace(BN) / P * np.eye(P)
        L = np.linalg.cholesky(Bm); Li = np.linalg.inv(L); lam, V = np.linalg.eigh(Li @ A @ Li.T); U = Li.T @ V
        res = []
        for k in np.argsort(lam)[::-1]:
            u = U[:, k]; u = u / np.abs(u / lim[idx]).max()          # at the abort limit
            if ser[idx] @ u > 0: u = -u
            dpa = float(np.sqrt(max(u @ A @ u, 0.0))); dn = float(np.sqrt(max(u @ BN @ u, 0.0)))
            per = {s: float(np.sqrt(np.mean((JNf[sub == s] @ u) ** 2))) for s in R.SENTINELS}
            r = {'family': fname, 'ratio': dpa / (20 * dn) if dn > 0 else 0.0, 'dPA': dpa, 'dN': dn, 'worst': max(per, key=per.get), 'per_set': per,
                 'series': float(ser[idx] @ u), 't20': 20 / dpa if dpa > 0 else float('inf'), 'u': dict(zip(fk, map(float, u)))}
            r['pass'] = r['ratio'] >= 3 and dpa >= 20 and r['series'] <= -40
            res.append(r); seen += 1
        out['families'][fname] = res
        for i, r in enumerate(res[:3]):
            top = sorted(r['u'].items(), key=lambda t: -abs(t[1]) / lim[keys.index(t[0])])[:4]
            print(f"| {fname} | {i + 1} | {r['ratio']:.3f} | {r['dPA']:.1f} | {r['dN']:.2f} | {r['worst']} {r['per_set'][r['worst']]:.1f} | "
                  f"{r['series']:+.1f} | {r['t20']:.2f} | " + ', '.join(f'{a} {b:+.3f}' for a, b in top) + ' |')
        best += res
    npass = sum(r['pass'] for r in best)
    print(f'\n   directions seen: {seen}; passing the gate: {npass}')
    # series-optimal direction per family: max |series| per sentinel cost, u ~ BN^-1 s, at the abort limit
    print('\n6. series-optimal direction per family (u ~ BN^-1 grad(series)), at the abort limit:')
    out['series_opt'] = {}
    for fname, fk in fam.items():
        idx = [keys.index(k) for k in fk]; Jf = Jc[:, idx]; JNf = JN[:, idx]
        A = Jf.T @ Jf / n
        BN = sum(JNf[sub == s].T @ JNf[sub == s] / (sub == s).sum() for s in R.SENTINELS) / len(R.SENTINELS)
        u = np.linalg.solve(BN + 1e-12 * np.trace(BN) * np.eye(len(idx)), ser[idx]); u = -u / np.abs(u / lim[idx]).max()
        dpa = float(np.sqrt(max(u @ A @ u, 0.0))); dn = float(np.sqrt(max(u @ BN @ u, 0.0)))
        per = {s: float(np.sqrt(np.mean((JNf[sub == s] @ u) ** 2))) for s in R.SENTINELS}
        o = {'ratio': dpa / (20 * dn), 'dPA': dpa, 'dN': dn, 'series': float(ser[idx] @ u), 'per_set': per, 'u': dict(zip(fk, map(float, u)))}
        out['series_opt'][fname] = o; seen += 1
        print(f"   {fname}: ratio {o['ratio']:.3f}, dPA {dpa:.1f}, dN {dn:.2f}, N series {o['series']:+.1f}, worst set "
              f"{max(per, key=per.get)} {max(per.values()):.1f}")
    out['n_seen'] = seen
    # single parameters
    print('\n7. single parameters at the abort limit: dPA | dN | ratio | N series')
    for j, k in enumerate(keys):
        u = np.zeros(len(keys)); u[j] = lim[j]
        if ser @ u > 0: u = -u
        dpa = float(np.linalg.norm(Jc @ u) / np.sqrt(n))
        dn = float(np.sqrt(np.mean([np.mean((JN[sub == s] @ u) ** 2) for s in R.SENTINELS])))
        print(f'   {k:12s} p = {u[j]:+.3g}: {dpa:7.2f} {dn:7.2f} {dpa / (20 * dn):6.3f} {ser @ u:+7.1f}')
    # ---- 8. second order: numpy re-solve of every structure at +-u (u at the abort limit)
    allr = sorted(best, key=lambda r: -r['ratio'])
    picks = [('best ratio #1 [pre]', allr[0]), ('best ratio #2 [pre]', allr[1]),
             ("D3'-dgam #1 (largest N-series shrink of the D3' columns) [post hoc]", out['families']["D3'-dgam"][0])]
    # post hoc: the two N columns at their limits (the largest first-order N-series shrink inside the limits)
    uN = np.zeros(len(keys)); uN[keys.index('dgam_ff_N')] = -1.0; uN[keys.index('alp_ff_N')] = 1.0
    dpaN = float(np.linalg.norm(Jc @ uN) / np.sqrt(n)); dnN = float(np.sqrt(np.mean([np.mean((JN[sub == s] @ uN) ** 2) for s in R.SENTINELS])))
    picks.append(('N columns: dgam_ff_N -1, alp_ff_N +1 [post hoc]', {'u': {'dgam_ff_N': -1.0, 'alp_ff_N': 1.0}, 'ratio': dpaN / (20 * dnN),
                  'dPA': dpaN, 'dN': dnN, 'series': float(ser @ uN)}))
    print('\n8. second order (numpy re-solve of the rebuilt Phase-2 functional, fragment sums fixed, all 797 structures, at the '
          'abort-limit step +-u); first-order values in brackets')
    print('| direction | ratio | dPA | dN | N series | curvature PA | curvature reactions |')
    out['second_order'] = []
    E0 = {sid: s.solve()[1] for sid, s in S.items()}
    for name, r in picks:
        u = r['u']; Ep = {sid: s.solve(u)[1] - E0[sid] for sid, s in S.items()}
        Em = {sid: s.solve({k: -v for k, v in u.items()})[1] - E0[sid] for sid, s in S.items()}
        def pa(d): return np.array([(d[f"PA/{t['neutral_job']}"] - d[f"PA/{t['ion_job']}"]) * KCAL for t in sp])
        def rxv(d): return np.array([sum(c * d[f"{R.GR.structure_dir(x.subset)}/{y}"] for y, c in zip(x.species, x.coeffs)) * KCAL for x in rx])
        pp, pm, rp, rm = pa(Ep), pa(Em), rxv(Ep), rxv(Em)
        dpa = float(np.linalg.norm(C.center(g, pp)) / np.sqrt(n))
        dn = float(np.sqrt(np.mean([np.mean(rp[sub == s] ** 2) for s in R.SENTINELS])))
        serv = float(pp[iN2] - pp[iN0])
        cpa = float(np.max(np.abs(pp + pm)) / max(np.max(np.abs(pp - pm)), 1e-12))
        crx = float(np.max(np.abs(rp + rm)) / max(np.max(np.abs(rp - rm)), 1e-12))
        o = {'name': name, 'u': u, 'ratio': dpa / (20 * dn), 'dPA': dpa, 'dN': dn, 'series': serv, 'curv_pa': cpa, 'curv_rx': crx,
             'first_order': {k: r[k] for k in ('ratio', 'dPA', 'dN', 'series')}}
        out['second_order'].append(o)
        print(f"| {name} | {o['ratio']:.3f} ({r['ratio']:.3f}) | {dpa:.2f} ({r['dPA']:.2f}) | {dn:.3f} ({r['dN']:.3f}) | "
              f"{serv:+.1f} ({r['series']:+.1f}) | {cpa:.2f} | {crx:.2f} |")
    # ---- 9. post hoc: counter-question of the design note (does a re-solve without dgam compensate the term energy?)
    print('\n9. post hoc, N and O series under re-solve (numpy, exact in the rebuilt functional), kcal/mol model change:')
    out['series_resolve'] = {}
    pairs = {'N: (CH3)2N- - NH2-': ('(CH3)2N-', 'NH2-'), 'N: CH3NH- - NH2-': ('CH3NH-', 'NH2-'), 'O: CH3O- - OH-': ('CH3O-', 'OH-')}
    for pname, pv in (('dgam_ff_N = -1', {'dgam_ff_N': -1.0}), ('dgam_ff_O = -1', {'dgam_ff_O': -1.0}),
                      ('all dgam_ff = -1', {k: -1.0 for k in keys if k.startswith('dgam')}), ('alp_ff_N = +1', {'alp_ff_N': 1.0})):
        row = {}
        for sname, (a1, a0) in pairs.items():
            v = []
            for lb in (a1, a0):
                t = sp[lab.index(lb)]
                v.append(sum(sg * (S[f'PA/{t[j]}'].solve(pv)[1] - S[f'PA/{t[j]}'].solve()[1]) for sg, j in ((1, 'neutral_job'), (-1, 'ion_job'))) * KCAL)
            lin = sum(pv.get(k, 0.0) * (JPA[lab.index(a1), keys.index(k)] - JPA[lab.index(a0), keys.index(k)]) for k in keys)
            row[sname] = (v[0] - v[1], lin)
        out['series_resolve'][pname] = row
        print(f'   {pname}: ' + '; '.join(f'{k} {a:+.1f} (first order {b:+.1f})' for k, (a, b) in row.items()))
    json.dump(out, open(f'{HERE}/f116_jacobian.json', 'w'), indent=1)
    print('\nDECISIONS taken during the work:'); [print('  - ' + d) for d in DEC]


if __name__ == '__main__':
    main()
