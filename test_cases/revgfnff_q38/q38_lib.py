#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 19, 2026, RWP-Q Q38 preparation; AI-generated, machine-run only, not reviewed).
"""Offline emulator of an X-H tail match in the b2 form-6 bond well (no source change).

One curcuma -sp per structure (copy of test_cases/revgfnff_q37/curcuma_b2, md5 477e49a0, preset b2, -threads 1) with
-gfnff.dump_params; from the dumped bond list the energy change of replacing, on a bond with an H end, the curvature-pinned
Morse range a_cp = sqrt(alpha |k_b| / D) by the Q16 tail-match range a_tm = -ln(1 - sqrt(1 - exp(-alpha x_e^2))) / x_e is
evaluated with the kernel expression of FFWorkspace::calcBonds (ff_workspace_gfnff.cpp, form 6):
    E = (1 - S) (w Eg - dD) + S Em,  Em = -D (2 y - y^2),  y = exp(-a_eff x),  a_eff = a sqrt(alpha_eff / alpha)
so dE_bond = S [Em(a_tm) - Em(a_cp)] (the core does not depend on a). Inputs as in the kernel:
    x = r - r0_dyn,  r0_dyn = (r0_base_i + cnfak_i CN'_i + r0_base_j + cnfak_j CN'_j + rabshift) ff,
    CN'_i = CN_i - c_ij(r) + 1 (rev_cn_pair), CN = GFN-FF CN (erf count, kn -7.5, 4/3 D3 radii, log cap 4.4),
    S = smootherstep of t = (x / R - 0.20) / 0.20, R = sum of the atomic radii (ATOMIC_RAD), x_e = 0.40 R,
    alpha_eff = (1 - 0.1 hb_cn_H) alpha for nr_hb >= 1, hb_cn_H = sum over bond_hb_data acceptors (kn 27.5, 1.78 x 4/3 D3 radii),
    D = |k_b| (rev_depth_scale = 1 for a bond with an H end: no pi order, no ring, ionic_h off in b2).
Not reproduced: the valence share factor on the well (it scales the well by <= 1, so |dE| here is an upper bound where the
share acts) and the react carried topology of the PT scans (frames are evaluated as fresh static single points).
H-O is outside form 6 in b2 (rev_well_mixed_pairs H-O): those bonds are listed separately, dE = 0 for them."""
import hashlib, json, math, os, re, shutil, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
BIN = os.environ.get('Q38_BIN', '')
CACHE = os.path.join(HERE, 'runs_cache')
K = 627.5094740631
A2B = 1.0 / 0.529177210903
EL = ['X', 'H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne', 'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar', 'K', 'Ca', 'Sc', 'Ti', 'V',
      'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', 'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y', 'Zr', 'Nb', 'Mo', 'Tc', 'Ru', 'Rh',
      'Pd', 'Ag', 'Cd', 'In', 'Sn', 'Sb', 'Te', 'I', 'Xe', 'Cs', 'Ba', 'La', 'Ce', 'Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho',
      'Er', 'Tm', 'Yb', 'Lu', 'Hf', 'Ta', 'W', 'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', 'Tl', 'Pb', 'Bi', 'Po', 'At', 'Rn']
# src/core/element_tables.h
ATOMIC_RAD = [0.32, 0.37, 1.30, 0.99, 0.84, 0.75, 0.71, 0.64, 0.60, 0.62, 1.60, 1.40, 1.24, 1.14, 1.09, 1.04, 1.00, 1.01, 2.00, 1.74,
              1.59, 1.48, 1.44, 1.30, 1.29, 1.24, 1.18, 1.17, 1.22, 1.20, 1.23, 1.20, 1.20, 1.18, 1.17, 1.16, 2.15, 1.90, 1.76, 1.64,
              1.56, 1.46, 1.38, 1.36, 1.34, 1.30, 1.36, 1.40, 1.42, 1.40, 1.40, 1.37, 1.36, 1.36, 2.38, 2.06, 1.94, 1.84, 1.90, 1.88,
              1.86, 1.85, 1.83, 1.82, 1.81, 1.80, 1.79, 1.77, 1.77, 1.78, 1.74, 1.64, 1.58, 1.50, 1.41, 1.36, 1.32, 1.30, 1.30, 1.32,
              1.44, 1.45, 1.50, 1.42, 1.48, 1.46]
COV_D3 = [0.32, 0.46, 1.20, 0.94, 0.77, 0.75, 0.71, 0.63, 0.64, 0.67, 1.40, 1.25, 1.13, 1.04, 1.10, 1.02, 0.99, 0.96, 1.76, 1.54,
          1.33, 1.22, 1.21, 1.10, 1.07, 1.04, 1.00, 0.99, 1.01, 1.09, 1.12, 1.09, 1.15, 1.10, 1.14, 1.17, 1.89, 1.67, 1.47, 1.39,
          1.32, 1.24, 1.15, 1.13, 1.13, 1.08, 1.15, 1.23, 1.28, 1.26, 1.26, 1.23, 1.32, 1.31, 2.09, 1.76, 1.62, 1.47, 1.58, 1.57,
          1.56, 1.55, 1.51, 1.52, 1.51, 1.50, 1.49, 1.49, 1.48, 1.53, 1.46, 1.37, 1.31, 1.23, 1.18, 1.16, 1.11, 1.12, 1.13, 1.32,
          1.30, 1.30, 1.36, 1.31, 1.38, 1.42]
U1, U2 = 0.20, 0.40
RE_E = re.compile(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh')


def md5s(s): return hashlib.md5(s.encode()).hexdigest()


def parse_xyz(txt):
    L = txt.splitlines(); n = int(L[0].split()[0]); Z, X = [], []
    for l in L[2:2 + n]:
        p = l.split(); s = p[0].capitalize(); Z.append(EL.index(s)); X.append([float(v) for v in p[1:4]])
    return Z, np.array(X) * A2B


def run_struct(xyz_text, charge=0, spin=0, extra=()):
    """-sp with -gfnff.dump_params; returns {E, rc, bonds, hb}; cached per (geometry, charge, spin, flags, binary md5)."""
    os.makedirs(CACHE, exist_ok=True)
    bmd5 = hashlib.md5(open(BIN, 'rb').read()).hexdigest() if not hasattr(run_struct, 'bmd5') else run_struct.bmd5
    run_struct.bmd5 = bmd5
    h = md5s(xyz_text + f'|{charge}|{spin}|' + ' '.join(extra) + '|' + bmd5 + '|v2')[:20]
    cp = f'{CACHE}/{h}.json'
    if os.path.exists(cp):
        return json.load(open(cp))
    d = tempfile.mkdtemp(dir=CACHE)
    try:
        open(f'{d}/s.xyz', 'w').write(xyz_text)
        cmd = [BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-spin', str(spin), '-verbosity', '0', '-no_bmt',
               '-threads', '1', '-gfnff.cache_topology', 'false', '-gfnff.dump_params', 'p.json', '-dump_gradient', 'g.txt', *extra]
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=1800)
        out = {'E': None, 'rc': p.returncode, 'bonds': [], 'hb': [], 'adj': []}
        if os.path.exists(f'{d}/g.txt'):
            m = RE_E.search(open(f'{d}/g.txt').read()); out['E'] = float(m.group(1)) if m else None
        if os.path.exists(f'{d}/p.json'):
            pj = json.load(open(f'{d}/p.json'))
            keep = ('i', 'j', 'z_i', 'z_j', 'fc', 'exponent', 'distance', 'r0_ij', 'r0_base_i', 'r0_base_j', 'cnfak_i', 'cnfak_j',
                    'rabshift', 'ff', 'nr_hb')
            out['bonds'] = [{k: b[k] for k in keep} for b in pj['bonds'] if b['z_i'] == 1 or b['z_j'] == 1]
            out['hb'] = [{'H': e['H'], 'B': e['B_atoms']} for e in pj.get('bond_hb_data', [])]
            out['adj'] = [[b['i'], b['j']] for b in pj['bonds']]
        json.dump(out, open(cp, 'w'))
        return out
    finally:
        shutil.rmtree(d, ignore_errors=True)


def S5(t):
    t = min(1.0, max(0.0, t)); return t * t * t * (10.0 + t * (-15.0 + 6.0 * t))


def gfnff_cn(Z, X):
    R = np.array([COV_D3[z - 1] * A2B * 4.0 / 3.0 for z in Z]); n = len(Z)
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2); RR = R[:, None] + R[None, :]
    from math import erf
    v = np.vectorize(erf)(-7.5 * (D - RR) / RR); c = 0.5 * (1.0 + v); np.fill_diagonal(c, 0.0)
    raw = c.sum(axis=1)
    return np.log(1 + math.exp(4.4)) - np.log(1 + np.exp(4.4 - raw)), c, D


def hb_cn(Z, D, hb):
    out = {}
    for e in hb:
        H = e['H']; s = 0.0
        for B in e['B']:
            r = D[H, B]
            if r * r > 900.0: continue
            rc = 1.78 * 4.0 / 3.0 * (COV_D3[Z[H] - 1] + COV_D3[Z[B] - 1]) * A2B
            s += 0.5 * (1.0 + math.erf(-27.5 * (r - rc) / rc))
        out[H] = out.get(H, 0.0) + s
    return out


def xh_terms(xyz_text, rec):
    """per bond with an H end and S > 0: dict(h, x, zx, u, S, dE (kcal/mol, w = 1), and the three bridging measures)."""
    Z, X = parse_xyz(xyz_text)
    CN, c, D = gfnff_cn(Z, X)
    hbc = hb_cn(Z, D, rec['hb'])
    nbH = {}
    for b in rec['bonds']:
        for a in (b['i'], b['j']):
            if Z[a] == 1: nbH[a] = nbH.get(a, 0) + 1
    out = []
    for b in rec['bonds']:
        i, j, zi, zj = b['i'], b['j'], b['z_i'], b['z_j']
        r = D[i, j]
        cni = CN[i] - c[i, j] + 1.0; cnj = CN[j] - c[i, j] + 1.0
        r0 = (b['r0_base_i'] + b['cnfak_i'] * cni + b['r0_base_j'] + b['cnfak_j'] * cnj + b['rabshift']) * b['ff']
        x = r - r0; R = (ATOMIC_RAD[zi - 1] + ATOMIC_RAD[zj - 1]) * A2B; u = x / R
        S = S5((u - U1) / (U2 - U1))
        if S <= 0.0: continue
        h, xa = (i, j) if zi == 1 else (j, i)
        if zi == 1 and zj == 1: h, xa = i, j
        zx = Z[xa]
        alpha = b['exponent']; kb = abs(b['fc']); Dw = kb
        hcn = hbc.get(h, 0.0) if b['nr_hb'] >= 1 else 0.0
        sf = math.sqrt(1.0 - 0.1 * hcn) if b['nr_hb'] >= 1 else 1.0
        a_cp = math.sqrt(alpha * kb / Dw)
        xe = U2 * R; share = 1.0 - math.exp(-alpha * xe * xe)
        a_tm = -math.log(1.0 - math.sqrt(share)) / xe
        def Em(a):
            y = math.exp(-min(max(a * sf * x, -50.0), 200.0)); return -Dw * (2.0 * y - y * y)
        dE = 0.0 if {zi, zj} == {1, 8} else S * (Em(a_tm) - Em(a_cp)) * K
        # bridging measures of the H atom h
        others = [k for k in range(len(Z)) if k not in (h, xa) and Z[k] > 1]
        n13 = 0.0
        for k in others:
            R13 = 1.3 * (ATOMIC_RAD[0] + ATOMIC_RAD[Z[k] - 1]) * A2B
            n13 += 1.0 - S5((D[h, k] / R13 - 0.95) / 0.10)        # smooth count, 1 below 0.95 R13, 0 above 1.05 R13
        e_cn = CN[h] - c[h, xa] + 1.0 - 1.0                         # pair-corrected CN of H minus 1
        # V-4: gfnff's HB coordination count (kn 27.5, 1.78 x 4/3 D3 radii) over every heavy atom k farther than two bonds from X in the
        # topology (1,3 and 1,4 partners of H excluded), independent of the HB candidate lists
        # (paths through h itself do not count, so a second topology bond of a bridging H does not hide its acceptor)
        adj = [e for e in rec.get('adj', []) if h not in e]
        nb1 = {q for e in adj for q in e if xa in e}
        nbx = nb1 | {q for e in adj for q in e if (e[0] in nb1 or e[1] in nb1)}
        nacc = 0.0
        for k in others:
            if k in nbx: continue
            rc = 1.78 * 4.0 / 3.0 * (COV_D3[0] + COV_D3[Z[k] - 1]) * A2B
            if D[h, k] * D[h, k] <= 900.0: nacc += 0.5 * (1.0 + math.erf(-27.5 * (D[h, k] - rc) / rc))
        out.append(dict(h=h, x=xa, zx=zx, HO={zi, zj} == {1, 8}, u=u, S=S, ratio=r / r0, dE=dE, n13=n13, ecn=float(e_cn), nacc=nacc,
                        hbcn=hbc.get(h, 0.0), a_cp=a_cp, a_tm=a_tm, nbH=nbH.get(h, 1), halogen=zx in (9, 17, 35, 53)))
    return out


def weight(t, variant):
    """weight times the valence-share approximation 1/nbH (an H with n topology bonds: share factor ~ 1/n; Q38 validation)"""
    sh = 1.0 / t['nbH']
    if variant.endswith('nh'):            # element-pair switch: no tail match on H-F, H-Cl, H-Br, H-I
        if t['halogen']: return 0.0
        variant = variant[:-2]
    return sh * _w(t, variant)


def _w(t, variant):
    if variant == 'V0': return 1.0
    if variant == 'V1': return 1.0 - S5(t['n13'])
    if variant == 'V2': return 1.0 - S5(t['ecn'])
    if variant == 'V3': return 1.0 - S5(t['hbcn'])
    if variant == 'V4': return 1.0 - S5(t['nacc'])
    raise ValueError(variant)


VARIANTS = ('V0', 'V1', 'V2', 'V3', 'V4', 'V0nh', 'V1nh', 'V2nh', 'V3nh', 'V4nh')
