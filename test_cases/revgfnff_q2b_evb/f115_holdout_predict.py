#!/usr/bin/env python3
# Claude Generated (Dec 12, 2026, RWP-Q F1.15 step 2, pre-registration only). Model-side prediction for the 14 hold-out anions of
# docs/REV_GFNFF_F115_HOLDOUT_PREREG_2026-12-12.md. Status: AI-generated (🤖), machine-run (⚙️), not reviewed. No ORCA.
# Per species (anion A- and conjugate acid HA, proton on the site atom):
#   1. start structure: Open Babel --gen3d from the SMILES below (heavy atoms in SMILES order, H appended), then xtb 6.7.1 GFN2 --opt
#      (gas phase, --chrg -1 / 0). These geometries serve the PREDICTION only; the reference side (r2SCAN-3c Opt+Freq, DLPNO) and the
#      final model PA are computed later on the r2SCAN-3c geometries.
#   2. curcuma -sp -method revgfnff (b2 = preset default) with /tmp/curcuma_frozen_f113 (md5 a8c2bedf...), fresh directory,
#      -gfnff.dump_charges true (Phase-2 charges), -threads 1.
#   3. n_heavy = non-H atoms within 1.25 x (sum of covalent radii) of the site atom (checked against the expected value in SPECIES);
#      dE_pol(q2) = E_pol(HA) - E_pol(A-) with the F1.14 model (Thole a = 0.39, D4 free-atom alpha, factor 1);
#      PA_model = E(HA) - E(A-) (f14 convention), predicted error from the frozen values of f115_substituent.json (b2 anions).
# usage: systemd-run --user --scope -p MemoryMax=8G python3 f115_holdout_predict.py [--workers 4] [--skip-run]
import os, re, json, argparse, subprocess, shutil, hashlib
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(f'{HERE}/../..')
OUT = f'{HERE}/f115_holdout'
BIN = '/tmp/curcuma_frozen_f113'; MD5 = 'a8c2bedfe346a9b9dcbf4724a3e1e03c'
XTB = '/opt/bin/xtb'
KCAL = 627.509474; BOHR = 0.529177210903; KJ = 4.184; A_THOLE = 0.39
ZNUM = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Si': 14, 'P': 15, 'S': 16}
RCOV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'F': 0.57, 'Si': 1.11, 'P': 1.07, 'S': 1.05}
# label, element, anion SMILES, neutral SMILES, site = heavy-atom index of the anion site in both SMILES, expected n_heavy, reason
SPECIES = [
    ('C(CN)3-', 'C', 'N#C[C-](C#N)C#N', 'N#CC(C#N)C#N', 2, 3, 'extrapolation n_heavy 3 (C training 0-2); delocalised like CH2CN-'),
    ('(CH3)2C(CN)-', 'C', 'C[C-](C)C#N', 'CC(C)C#N', 1, 3, 'extrapolation n_heavy 3; alkyl + cyano at the carbanion'),
    ('CH3C(CN)2-', 'C', 'C[C-](C#N)C#N', 'CC(C#N)C#N', 1, 3, 'extrapolation n_heavy 3; two cyano'),
    ('(CH3)2C(CHO)-', 'C', 'C[C-](C)C=O', 'CC(C)C=O', 1, 3, 'extrapolation n_heavy 3; enolate (C side) like CH3COCH2-'),
    ('C2H5NH-', 'N', 'CC[NH-]', 'CCN', 2, 1, 'ethyl at N, n_heavy 1 (in training)'),
    ('(C2H5)2N-', 'N', 'CC[N-]CC', 'CCNCC', 2, 2, 'diethyl at N, n_heavy 2 (in training, (CH3)2N- only)'),
    ('C2H5O-', 'O', 'CC[O-]', 'CCO', 2, 1, 'ethyl at O, n_heavy 1'),
    ('(CH3)2CHO-', 'O', 'CC(C)[O-]', 'CC(C)O', 3, 1, 'isopropyl at O, n_heavy 1, second-shell branching'),
    ('CF3CH2O-', 'O', 'FC(F)(F)C[O-]', 'FC(F)(F)CO', 5, 1, 'fluorinated, n_heavy 1; inductive effect not described by n_heavy'),
    ('C2H5S-', 'S', 'CC[S-]', 'CCS', 2, 1, 'ethyl at S, n_heavy 1'),
    ('(CH3)2CHS-', 'S', 'CC(C)[S-]', 'CC(C)S', 3, 1, 'isopropyl at S, n_heavy 1'),
    ('H3SiS-', 'S', '[SiH3][S-]', '[SiH3]S', 1, 1, 'silyl at S, n_heavy 1; S-Si pair absent from training'),
    ('C2H5PH-', 'P', 'CC[PH-]', 'CCP', 2, 1, 'ethyl at P, n_heavy 1'),
    ('(C2H5)2P-', 'P', 'CC[P-]CC', 'CCPCC', 2, 2, 'diethyl at P, n_heavy 2 (in training, (CH3)2P- only)'),
]


def d4_free_atom_alpha():
    s = open(f'{REPO}/src/core/energy_calculators/dispersion/d4_alphaiw_data.cpp').read()
    t = open(f'{REPO}/src/core/energy_calculators/dispersion/d4_reference_data_fixed.cpp').read()
    def tab(name):
        b = t.split(f'std::vector<std::vector<double>> {name} = {{')[1].split('};')[0]
        return [[float(x) for x in r.split(',') if x.strip()] for r in re.findall(r'\{([^{}]*)\}', b)]
    refq, refh, refcov = tab('d4_refq'), tab('d4_refh'), tab('d4_refcovcn')
    al = {}
    for el, z in ZNUM.items():
        m = re.search(rf'd4_alphaiw_data\[{z - 1}\]\[0\] = \{{([^}}]*)\}}', s)
        assert refq[z - 1][0] == 0 and refh[z - 1][0] == 0 and refcov[z - 1][0] == 0, el
        al[el] = float(m.group(1).split(',')[0])
    return al


def epol(el, R, q, AL, a=A_THOLE):
    """Copy of f114_polarization.epol (R in bohr): Thole-damped induced dipoles in the field of the point charges q, E_pol in Eh."""
    n = len(el); al = np.array([AL[e] for e in el]); E = np.zeros((n, 3)); M = np.zeros((3 * n, 3 * n))
    for i in range(n): M[3 * i:3 * i + 3, 3 * i:3 * i + 3] = np.eye(3) / al[i]
    for i in range(n):
        for j in range(n):
            if i == j: continue
            r = R[i] - R[j]; d = np.linalg.norm(r); u3 = a * (d / (al[i] * al[j]) ** (1 / 6)) ** 3; ex = np.exp(-u3)
            l3 = 1 - ex; l5 = 1 - (1 + u3) * ex
            E[i] += q[j] * l3 * r / d ** 3
            M[3 * i:3 * i + 3, 3 * j:3 * j + 3] = -(3 * l5 * np.outer(r, r) / d ** 5 - l3 * np.eye(3) / d ** 3)
    mu = np.linalg.solve(M, E.ravel()); return float(-0.5 * mu @ E.ravel())


def read_xyz(p):
    L = open(p).read().split('\n'); n = int(L[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def bonds(el, R):
    n = len(el)
    return {(i, j) for i in range(n) for j in range(i + 1, n) if np.linalg.norm(R[i] - R[j]) < 1.25 * (RCOV[el[i]] + RCOV[el[j]])}


def prep(tag, smi, charge):
    d = f'{OUT}/{tag}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(f'{d}/xtb'); os.makedirs(f'{d}/sp')
    subprocess.run(['obabel', f'-:{smi}', '-oxyz', '-O', f'{d}/start.xyz', '--gen3d'], check=True, capture_output=True)
    with open(f'{d}/xtb/xtb.log', 'w') as fo:
        r1 = subprocess.run([XTB, '../start.xyz', '--gfn', '2', '--opt', 'tight', '--chrg', str(charge), '-P', '1'], cwd=f'{d}/xtb',
                            stdout=fo, stderr=subprocess.STDOUT, env={**os.environ, 'OMP_NUM_THREADS': '1'})
    shutil.copy(f'{d}/xtb/xtbopt.xyz', f'{d}/sp/s.xyz')
    with open(f'{d}/sp/out.log', 'w') as fo:
        r2 = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-no_bmt', '-threads', '1',
                             '-verbosity', '1', '-gfnff.dump_charges', 'true'], cwd=f'{d}/sp', stdout=fo, stderr=subprocess.STDOUT, timeout=900)
    return tag, r1.returncode, r2.returncode


def read_sp(tag):
    d = f'{OUT}/{tag}/sp'; s = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{d}/out.log').read())
    E = float(re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', s).group(1))
    el, R = read_xyz(f'{d}/s.xyz'); dump = json.load(open(f'{d}/charges_dump_N{len(el)}.json'))
    assert [a['Z'] for a in dump['atoms']] == [ZNUM[e] for e in el]
    return E, el, R, np.array([a['q_phase2'] for a in dump['atoms']])


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=4); ap.add_argument('--skip-run', action='store_true')
    a = ap.parse_args()
    md5 = hashlib.md5(open(BIN, 'rb').read()).hexdigest(); assert md5 == MD5, md5
    jobs = []
    for lab, e, sa, sn, site, nh, why in SPECIES:
        k = re.sub(r'[^A-Za-z0-9]+', '_', lab).strip('_')
        jobs += [(f'{k}_A', sa, -1), (f'{k}_HA', sn, 0)]
    if not a.skip_run:
        os.makedirs(OUT, exist_ok=True)
        with ThreadPoolExecutor(a.workers) as ex:
            rc = list(ex.map(lambda t: prep(*t), jobs))
        bad = [r for r in rc if r[1] != 0 or r[2] != 0]
        print(f'{len(jobs)} structures, nonzero return codes: {bad}')
    AL = d4_free_atom_alpha()
    fr = json.load(open(f'{HERE}/f115_substituent.json'))['frozen_b2_anions']
    out = {'binary': BIN, 'md5': md5, 'xtb': '6.7.1 GFN2 --opt tight, gas phase', 'alpha_bohr3': AL, 'species': []}
    print('| species | el | n_heavy (exp) | conn. kept A / HA | PA_model b2 kcal | dE_pol kcal | pred err S0 | S1 | S2 | S5 (kcal/mol) | pred PA_DLPNO S2 |')
    for lab, e, sa, sn, site, nh_exp, why in SPECIES:
        k = re.sub(r'[^A-Za-z0-9]+', '_', lab).strip('_')
        EA, elA, RA, qA = read_sp(f'{k}_A'); EH, elH, RH, qH = read_sp(f'{k}_HA')
        conn = []
        for tag in (f'{k}_A', f'{k}_HA'):
            e0, R0 = read_xyz(f'{OUT}/{tag}/start.xyz'); e1, R1 = read_xyz(f'{OUT}/{tag}/sp/s.xyz'); conn.append(bonds(e0, R0) == bonds(e1, R1))
        assert elA[site] == e, (lab, elA[site])
        nh = sum(1 for i, j in bonds(elA, RA) if site in (i, j) and elA[j if i == site else i] != 'H')
        dE = (epol(elH, RH / BOHR, qH, AL) - epol(elA, RA / BOHR, qA, AL)) * KCAL
        pa = (EH - EA) * KCAL
        pred = {}
        for m in ('S0', 'S1', 'S2', 'S3', 'S4', 'S5'):
            c = fr[m]['c_Z_kcal'][e]; cf = fr[m]['coef']
            s = cf.get(e, cf.get('s', 0.0)) if m in ('S2', 'S4') else cf.get('s', 0.0)
            v = c + s * nh
            if m in ('S3', 'S4'): v -= dE          # err = c + s n - dE_pol (factor 1)
            if m == 'S5': v += cf['beta'] * dE
            pred[m] = v
        t = {'label': lab, 'element': e, 'site': site, 'n_heavy': nh, 'n_heavy_expected': nh_exp, 'reason': why, 'smiles_anion': sa, 'smiles_neutral': sn,
             'connectivity_kept': conn, 'E_anion_eh': EA, 'E_neutral_eh': EH, 'pa_model_b2': pa, 'dE_pol_q2': dE, 'q2_site': float(qA[site]),
             'pred_err': pred, 'pred_pa_dlpno': {m: pa - v for m, v in pred.items()}}
        out['species'].append(t)
        print(f"| {lab} | {e} | {nh} ({nh_exp}) | {conn[0]} / {conn[1]} | {pa:.1f} | {dE:+.2f} | {pred['S0']:.1f} | {pred['S1']:.1f} | {pred['S2']:.1f} | "
              f"{pred['S5']:.1f} | {pa - pred['S2']:.1f} |")
    json.dump(out, open(f'{HERE}/f115_holdout_predict.json', 'w'), indent=1)


main()
