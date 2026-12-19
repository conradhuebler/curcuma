#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q33; AI-generated, not reviewed). Emulation helpers: one curcuma -sp per structure
# (verbosity 3 + -gfnff.dump_params), parse energy, bond list, bstr per bond, hyb per atom; free valence per atom.
import subprocess, os, json, re, shutil, hashlib, math, tempfile
import numpy as np
import sys
sys.setrecursionlimit(10000)

HERE = os.path.abspath(os.path.dirname(__file__)); ROOT = os.path.abspath(HERE + '/../..')
BIN = os.environ.get('Q33_BIN', '/tmp/claude-1000/-home-conrad-src-curcuma-branches-revgfnff-curcuma/87c47f20-2a53-462d-8459-0a4904dd0de7/scratchpad/bin/curcuma')
K = 627.5095
CACHE = HERE + '/runs_cache'
os.makedirs(CACHE, exist_ok=True)

EL = ['X', 'H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar', 'K', 'Ca', 'Sc', 'Ti', 'V', 'Cr',
      'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr']
VAL = {1: 1, 3: 1, 11: 1, 19: 1, 4: 2, 12: 2, 5: 3, 13: 3, 6: 4, 14: 4, 32: 4, 7: 3, 15: 3, 33: 3, 8: 2, 16: 2, 34: 2, 9: 1, 17: 1, 35: 1,
       53: 1, 2: 0, 10: 0, 18: 0, 36: 0}
CHI = {1: 2.20, 3: 0.98, 4: 1.57, 5: 2.04, 6: 2.55, 7: 3.04, 8: 3.44, 9: 3.98, 11: 0.93, 12: 1.31, 13: 1.61, 14: 1.90, 15: 2.19, 16: 2.58,
       17: 3.16, 19: 0.82, 32: 2.01, 33: 2.18, 34: 2.55, 35: 2.96, 53: 2.66}
ONIUM = {7, 15, 33, 8, 16, 34}
# bsmat rows/cols 0..3 (gfnff_par.h): 0 = H/unknown, 1 = sp, 2 = sp2, 3 = sp3
BSMAT = [[1.0000, 1.3234, 1.0792, 1.0000], [1.3234, 1.9800, 1.4842, 1.3234], [1.0792, 1.4842, 1.2400, 1.0792], [1.0000, 1.3234, 1.0792, 1.0000]]
HYBNAME = {'sp': 1, 'sp2': 2, 'sp3': 3}
ANSI = re.compile(r'\x1b\[[0-9;]*m')
RE_BF = re.compile(r'BOND_FACTORS:\s+(\d+),\s+(\d+), bond_i=\S+ bond_j=\S+ bstr=([-\d.]+),')
RE_HDR = re.compile(r'=== GFN-FF Bond Parameters: Atom (\d+) \(Z=\d+\) - Atom (\d+) ')
RE_TOP = re.compile(r'Topology: CN1=\S+ CN2=\S+ hyb1=(\d+), hyb2=(\d+)')
RE_E = re.compile(r'Single Point Energy = (-?\d+\.\d+) Eh')


def md5s(s): return hashlib.md5(s.encode()).hexdigest()


def run_struct(xyz_text, charge=0, spin=0, extra=(), method='revgfnff', key=None):
    """One -sp at verbosity 3 with dump_params; returns dict(E, Z, xyz, bonds=[(i,j,fc,r,r0,bstr)], hyb=[...]). Cached."""
    h = md5s(xyz_text + f'|{charge}|{spin}|{method}|' + ' '.join(extra) + '|' + BIN)[:20]
    cp = f'{CACHE}/{h}.json'
    if os.path.exists(cp):
        return json.load(open(cp))
    d = tempfile.mkdtemp(dir=CACHE)
    try:
        open(f'{d}/s.xyz', 'w').write(xyz_text)
        cmd = [BIN, '-sp', 's.xyz', '-method', method, '-charge', str(charge), '-spin', str(spin), '-verbosity', '3', '-no_bmt', '-threads', '1',
               '-gfnff.cache_topology', 'false', '-gfnff.dump_params', 'p.json', *extra]
        with open(f'{d}/log', 'w') as lf:
            p = subprocess.run(cmd, cwd=d, stdout=lf, stderr=subprocess.STDOUT, timeout=1800)
        txt = ANSI.sub('', open(f'{d}/log', errors='replace').read())
        m = RE_E.findall(txt)
        out = {'E': float(m[-1]) if m else None, 'rc': p.returncode, 'key': key}
        bstr = {}
        for a, b, s in RE_BF.findall(txt):
            bstr[(int(a), int(b))] = float(s)
        # hybridisation actually used in the bstrength lookup: header line + following "Topology: ... hyb1=, hyb2=" line
        hybd = {}; cur = None
        for line in txt.splitlines():
            mh = RE_HDR.search(line)
            if mh: cur = (int(mh.group(1)), int(mh.group(2))); continue
            if cur is not None:
                mt = RE_TOP.search(line)
                if mt:
                    hybd[cur[0]] = int(mt.group(1)); hybd[cur[1]] = int(mt.group(2)); cur = None
        nat0 = int(xyz_text.split()[0])
        hyb = [hybd.get(i, -1) for i in range(nat0)]
        atoms = [l.split() for l in xyz_text.splitlines()[2:] if l.strip()]
        Z = [EL.index(a[0].capitalize()) if a[0].capitalize() in EL else 99 for a in atoms]
        bonds = []
        if os.path.exists(f'{d}/p.json'):
            pj = json.load(open(f'{d}/p.json'))
            for b in pj['bonds']:
                i, j = b['i'], b['j']
                bonds.append([i, j, b['fc'], b['distance'], b['r0_ij'], bstr.get((i, j), bstr.get((j, i))), b['exponent'], b['nr_hb'], b['hb_cn_H']])
        out.update(Z=Z, bonds=bonds, hyb=hyb, nat=len(Z))
        json.dump(out, open(cp, 'w'))
        return out
    finally:
        shutil.rmtree(d, ignore_errors=True)


def _bmatch(nodes, v, edges):
    """maximum b-matching (capacities v) by branch and bound; returns leftover units per node and pairs list"""
    cap = {i: v[i] for i in nodes}
    nbr = {i: [] for i in nodes}
    for (i, j) in edges:
        if v[i] > 0 and v[j] > 0: nbr[i].append(j); nbr[j].append(i)
    best = [None, None]; memo = {}
    def rec(cap, pairs, lost):
        if best[0] is not None and lost >= best[0]: return
        act = [i for i in nodes if cap[i] > 0]
        if not act:
            best[0] = lost; best[1] = list(pairs); return
        # atoms without available partner: all their units lost
        free = {i: [j for j in nbr[i] if cap[j] > 0] for i in act}
        dead = [i for i in act if not free[i]]
        if dead:
            c2 = dict(cap); l2 = lost
            for i in dead: l2 += c2[i]; c2[i] = 0
            rec(c2, pairs, l2); return
        key = tuple(cap[i] for i in nodes)
        if memo.get(key, 1e9) <= lost: return
        memo[key] = lost
        i = min(act, key=lambda k: (len(free[k]), -cap[k]))
        for j in free[i]:
            c2 = dict(cap); c2[i] -= 1; c2[j] -= 1
            rec(c2, pairs + [(i, j)], lost)
            if best[0] == 0: return
        c2 = dict(cap); c2[i] -= 1
        rec(c2, pairs, lost + 1)
    rec(cap, [], 0)
    used = {n: 0 for n in nodes}
    for (x, y) in best[1]: used[x] += 1; used[y] += 1
    return {n: v[n] - used[n] for n in nodes}, best[1]


def _components(nodes, edges):
    par = {i: i for i in nodes}
    def f(i):
        while par[i] != i: par[i] = par[par[i]]; i = par[i]
        return i
    for (i, j) in edges: par[f(i)] = f(j)
    g = {}
    for i in nodes: g.setdefault(f(i), []).append(i)
    return list(g.values())


def free_valence(Z, bonds, charge=0, fix_multi=False):
    """fix_multi = late decision L1: subtract the 2nd/3rd pi pair of a matched multiple bond (one Hueckel orbital per atom
    sees only one pi bond per pair; CN radical: N would otherwise get F = 1)."""
    """F_i of PREREG section 1. Returns list F, list rho, info dict."""
    n = len(Z)
    nb = [0] * n; adj = [[] for _ in range(n)]; edges = []
    for b in bonds:
        i, j = b[0], b[1]; nb[i] += 1; nb[j] += 1; adj[i].append(j); adj[j].append(i); edges.append((i, j))
    F = [0.0] * n
    if any(z not in VAL for z in Z):
        known = [z in VAL for z in Z]
    else:
        known = [True] * n
    v = {i: (max(0, VAL[Z[i]] - nb[i]) if known[i] and nb[i] > 0 else 0) for i in range(n)}  # unbonded atoms: no bonds, no effect
    nodes = list(range(n))
    promoted = set(); info = {'promotions': 0}
    for _ in range(20):
        left, pairs = _bmatch(nodes, v, edges)
        tot = sum(left.values())
        if tot < 2: break
        done = False
        for a in nodes:
            if left[a] <= 0: continue
            for X in adj[a]:
                if Z[X] not in ONIUM or X in promoted: continue
                cands = [a] if left[a] >= 2 else []
                cands += [X] if left.get(X, 0) > 0 and X != a else []
                cands += [y for y in adj[X] if y != a and left[y] > 0]
                if not cands: continue
                b = cands[0]
                v[X] += 1; v[b] -= 1; promoted.add(X); info['promotions'] += 1; done = True; break
            if done: break
        if not done: break
    left, pairs = _bmatch(nodes, v, edges)
    extra = {i: 0 for i in nodes}
    if fix_multi:
        from collections import Counter
        for (a, b), m in Counter(tuple(sorted(p)) for p in pairs).items():
            if m > 1: extra[a] += m - 1; extra[b] += m - 1
    # charge removes leftover units
    q = int(round(charge)); qblk = {}
    for _ in range(abs(q)):
        cand = [i for i in nodes if left[i] > 0]
        if not cand: break
        i = max(cand, key=lambda k: CHI.get(Z[k], 2.0)) if q < 0 else min(cand, key=lambda k: CHI.get(Z[k], 2.0))
        left[i] -= 1; v[i] -= 1; qblk[i] = qblk.get(i, 0) + (1 if q < 0 else -1)
    # blocks
    hn = [i for i in nodes if v[i] >= 1]
    for comp in _components(hn, [(i, j) for (i, j) in edges if v[i] >= 1 and v[j] >= 1]):
        comp = sorted(comp)
        if sum(left[i] for i in comp) <= 0: continue
        m = len(comp); idx = {a: k for k, a in enumerate(comp)}
        A = np.zeros((m, m))
        for (i, j) in edges:
            if i in idx and j in idx: A[idx[i], idx[j]] = A[idx[j], idx[i]] = 1.0
        w, C = np.linalg.eigh(-A)  # beta = -1 -> energies ascending
        ne = m  # one electron per orbital (charge already removed from v and leftover; PREREG: n_atoms - q_block)
        ne -= sum(-qblk.get(a, 0) for a in comp)  # cation removed electrons (qblk -1), anion added (+1)
        ne = max(0, min(2 * m, ne))
        occ = np.zeros(m); k = 0; rem = ne
        # aufbau with degeneracy split
        e = w; order = np.argsort(e)
        while rem > 0 and k < m:
            lvl = [o for o in order[k:] if abs(e[o] - e[order[k]]) < 1e-6]
            cap = 2 * len(lvl); put = min(cap, rem)
            for o in lvl: occ[o] = put / len(lvl)
            rem -= put; k += len(lvl)
        P = (C * occ) @ C.T
        for a in comp:
            s = sum(P[idx[a], idx[b]] for b in adj[a] if b in idx)
            F[a] = max(0.0, v[a] - extra[a] - s)
    rho = [0.0 if f < 0.2 else min(f, 1.0) for f in F]
    return F, rho, info


def bond_terms(rec, rho):
    """per bond: |k_b| (kcal/mol), stretch ratio, phi_a for each end with rho > 0. Returns list of (i, j, kb, ratio, phi_i, phi_j)."""
    out = []
    hyb = rec['hyb']; Z = rec['Z']
    for i, j, fc, r, r0, bs, *_ in rec["bonds"]:
        if rho[i] == 0 and rho[j] == 0: continue
        kb = abs(fc) * K
        def phi(a, b):
            if rho[a] == 0 or bs is None: return 0.0
            hb = 3 if Z[b] == 1 else (hyb[b] if b < len(hyb) and hyb[b] in (1, 2, 3) else 3)
            bcf = BSMAT[3][hb]
            return max(0.0, 1.0 - bcf / bs)
        out.append((i, j, kb, r / r0 if r0 > 0 else 1.0, phi(i, j), phi(j, i)))
    return out


def correction(rec, charge, form, par):
    """energy change (kcal/mol, positive = destabilised) of the variant; returns (dE, n_stretched_touched)."""
    F, rho, _ = free_valence(rec['Z'], rec['bonds'], charge)
    dE = 0.0; nst = 0
    for i, j, kb, ratio, pi_, pj in bond_terms(rec, rho):
        zi, zj = rec['Z'][i], rec['Z'][j]
        if form == 'V1':
            s = par.get(zi, 1.0) * rho[i] * pi_ + par.get(zj, 1.0) * rho[j] * pj
        else:
            s = par.get(zi, par['other']) * rho[i] + par.get(zj, par['other']) * rho[j]
        if s != 0 and ratio > 1.12: nst += 1
        dE += kb * s
    return dE, nst


def read_xyz_frames(path):
    lines = open(path).read().splitlines(); frames = []; i = 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i].split()[0]); frames.append('\n'.join([lines[i], ''] + lines[i + 2:i + n + 2]) + '\n'); i += n + 2
    return frames


# ---- form-6 well emulation for a depth change (Q33 late decision L2, see report) ----
RAD_A = [0.32, 0.37, 1.30, 0.99, 0.84, 0.75, 0.71, 0.64, 0.60, 0.62, 1.60, 1.40, 1.24, 1.14, 1.09, 1.04, 1.00, 1.01, 2.00, 1.74,
         1.59, 1.48, 1.44, 1.30, 1.29, 1.24, 1.18, 1.17, 1.22, 1.20, 1.23, 1.20, 1.20, 1.18, 1.17, 1.16]
A2B = 1.0 / 0.529177210903
U1, U2 = 0.20, 0.40


def well6(x, alpha, kb, D, rc, zi, zj):
    """b2 form-6 depth-dependent part: returns E_depth(D) = (1-S)(-(D-kb)) + S Em(D) (the w*Eg core part does not depend on D)."""
    t = min(1.0, max(0.0, (x / rc - U1) / (U2 - U1)))
    S = t * t * t * (10.0 + t * (-15.0 + 6.0 * t))
    if zi != 1 and zj != 1:
        xe = U2 * rc; share = 1.0 - math.exp(-alpha * xe * xe)
        a = -math.log(1.0 - math.sqrt(share)) / xe
    else:
        a = math.sqrt(alpha * kb / D)
    y = math.exp(-min(max(a * x, -50.0), 200.0))
    Em = -D * (2.0 * y - y * y)
    return (1.0 - S) * (-(D - kb)) + S * Em, S


def bond_depth_dE(bond, zi, zj, D0, D1):
    """energy change (Eh) of one bond when its depth goes D0 -> D1 (Eh, positive depths); returns (dE, S, is_HO).
    Exact form-6 (b2 strength) expression with x = r - r0_topology (dynamic r0 approximated by the topology r0)."""
    i, j, fc, r, r0, bs, alpha, nr_hb, hbcn = bond[:9]
    kb = abs(fc); rc = (RAD_A[zi - 1] + RAD_A[zj - 1]) * A2B
    if {zi, zj} == {1, 8}:
        return -(D1 - D0), None, True    # mixed H-O core (not form 6): constant shift, approximation
    x = r - r0
    if nr_hb >= 1: alpha_eff = (1.0 - 0.1 * hbcn) * alpha
    else: alpha_eff = alpha
    def part(D):
        t = min(1.0, max(0.0, (x / rc - U1) / (U2 - U1)))
        S = t * t * t * (10.0 + t * (-15.0 + 6.0 * t))
        if zi != 1 and zj != 1:
            xe = U2 * rc; share = 1.0 - math.exp(-alpha * xe * xe)
            a = -math.log(1.0 - math.sqrt(share)) / xe
        else:
            a = math.sqrt(alpha * kb / D)
        a *= math.sqrt(alpha_eff / alpha)
        y = math.exp(-min(max(a * x, -50.0), 200.0))
        return (1.0 - S) * (-(D - kb)) + S * (-D * (2.0 * y - y * y)), S
    e0, S = part(D0); e1, _ = part(D1)
    return e1 - e0, S, False


def e_v0(xyz_text, chg=0, extra=()):
    d = tempfile.mkdtemp(dir=CACHE)
    try:
        open(f'{d}/s.xyz', 'w').write(xyz_text)
        cmd = [BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(chg), '-verbosity', '0', '-no_bmt', '-threads', '1',
               '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt', *extra]
        subprocess.run(cmd, cwd=d, capture_output=True, text=True)
        return float(re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', open(f'{d}/g.txt').read()).group(1))
    finally:
        shutil.rmtree(d, ignore_errors=True)


