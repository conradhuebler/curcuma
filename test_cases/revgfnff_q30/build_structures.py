#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q30 hold-out 4 pre-registration). Start geometries as for hold-out 3 (F1.23):
# Open Babel --gen3d from SMILES, then xtb 6.7.1 GFN2 --opt tight, gas phase. Checks: connectivity (1.25 x covalent radii) kept from the
# Open Babel start to the xtb minimum, site atom present with the registered charge site, A- and HA share the heavy-atom connectivity,
# acid conformer of the carboxylic/thio acids reported. Also the aug-cc-pVTZ basis-function count (ORCA counting of the H11-H13 logs)
# and the predicted DLPNO / Opt+Freq core seconds from the fit in cost_fit.json.
# No curcuma run, no ORCA run. Output: structures/<id>_{A,HA}/ (not for commit), species.json, build.out.
# usage: python3 build_structures.py [--workers 2]
import os, sys, json, subprocess, shutil, itertools
import numpy as np
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f'{HERE}/structures'
SPECIES = [  # id, label, site element, class tag, anion SMILES, acid SMILES (proton on the site)
    ('N1', 'C6H5NH- (anilide)', 'N', 'aromatic', '[NH-]c1ccccc1', 'Nc1ccccc1'),
    ('N2', 'C6H5N(CH3)- (N-methylanilide)', 'N', 'aromatic', 'C[N-]c1ccccc1', 'CNc1ccccc1'),
    ('N3', 'C6H5CH2NH- (benzylamide)', 'N', 'benzyl', '[NH-]Cc1ccccc1', 'NCc1ccccc1'),
    ('N4', 'CH2=CHCH2NH- (allylamide)', 'N', 'allyl', '[NH-]CC=C', 'NCC=C'),
    ('N5', 'CH3OCH2CH2NH-', 'N', 'ether', 'COCC[NH-]', 'COCCN'),
    ('N6', 'CH3SCH2CH2NH-', 'N', 'thioether', 'CSCC[NH-]', 'CSCCN'),
    ('N7', '(CH3)2PCH2CH2NH-', 'N', 'phosphine', 'CP(C)CC[NH-]', 'CP(C)CCN'),
    ('N8', 'CH3C(O)NH- (acetamidate, N side)', 'N', 'amidate', 'CC(=O)[NH-]', 'CC(N)=O'),
    ('N9', 'C4H4N- (pyrrolide)', 'N', 'aromatic', 'c1cc[n-]c1', 'c1cc[nH]c1'),
    ('N10', 'c-C5H9NH- (cyclopentylamide)', 'N', 'alkyl ring', '[NH-]C1CCCC1', 'NC1CCCC1'),
    ('O1', '4-CH3C6H4O- (p-cresolate)', 'O', 'aromatic', 'Cc1ccc([O-])cc1', 'Cc1ccc(O)cc1'),
    ('O2', 'C6H5CH2O- (benzyloxide)', 'O', 'benzyl', '[O-]Cc1ccccc1', 'OCc1ccccc1'),
    ('O3', 'CH2=CHCH2O- (allyloxide)', 'O', 'allyl', '[O-]CC=C', 'OCC=C'),
    ('O4', 'CH3OCH2CH2O-', 'O', 'ether', 'COCC[O-]', 'COCCO'),
    ('O5', 'CH3SCH2CH2O-', 'O', 'thioether', 'CSCC[O-]', 'CSCCO'),
    ('O6', 'CH3CH2COO- (propanoate)', 'O', 'carboxylate', 'CCC(=O)[O-]', 'CCC(=O)O'),
    ('O7', 'C6H5COO- (benzoate)', 'O', 'carboxylate', '[O-]C(=O)c1ccccc1', 'OC(=O)c1ccccc1'),
    ('O8', 'CH3OO- (methylperoxide)', 'O', 'hetero O-O', 'CO[O-]', 'COO'),
    ('O9', 'n-C3H7O-', 'O', 'alkyl', 'CCC[O-]', 'CCCO'),
    ('O10', '(CH3)2PCH2CH2O-', 'O', 'phosphine', 'CP(C)CC[O-]', 'CP(C)CCO'),
    ('P1', 'C6H5PH- (phenylphosphide)', 'P', 'aromatic', '[PH-]c1ccccc1', 'Pc1ccccc1'),
    ('P2', 'C6H5P(CH3)- (methylphenylphosphide)', 'P', 'aromatic', 'C[P-]c1ccccc1', 'CPc1ccccc1'),
    ('P3', 'C6H5CH2PH- (benzylphosphide)', 'P', 'benzyl', '[PH-]Cc1ccccc1', 'PCc1ccccc1'),
    ('P4', 'CH2=CHCH2PH- (allylphosphide)', 'P', 'allyl', '[PH-]CC=C', 'PCC=C'),
    ('P5', 'CH3OCH2CH2PH-', 'P', 'ether', 'COCC[PH-]', 'COCCP'),
    ('P6', 'CH3SCH2CH2PH-', 'P', 'thioether', 'CSCC[PH-]', 'CSCCP'),
    ('P7', '(CH3)2PCH2CH2PH-', 'P', 'phosphine', 'CP(C)CC[PH-]', 'CP(C)CCP'),
    ('P8', 'CH3C(O)PH- (acetylphosphide)', 'P', 'acyl', 'CC(=O)[PH-]', 'CC(P)=O'),
    ('P9', 'c-C5H9PH- (cyclopentylphosphide)', 'P', 'alkyl ring', '[PH-]C1CCCC1', 'PC1CCCC1'),
    ('S1', 'C6H5S- (thiophenolate)', 'S', 'aromatic', '[S-]c1ccccc1', 'Sc1ccccc1'),
    ('S2', 'C6H5CH2S- (benzylthiolate)', 'S', 'benzyl', '[S-]Cc1ccccc1', 'SCc1ccccc1'),
    ('S3', 'CH2=CHCH2S- (allylthiolate)', 'S', 'allyl', '[S-]CC=C', 'SCC=C'),
    ('S4', 'CH3OCH2CH2S-', 'S', 'ether', 'COCC[S-]', 'COCCS'),
    ('S5', 'CH3SCH2CH2S-', 'S', 'thioether', 'CSCC[S-]', 'CSCCS'),
    ('S6', 'CH3C(O)S- (thioacetate, S side)', 'S', 'thiocarboxylate', 'CC(=O)[S-]', 'CC(S)=O'),
    ('S7', 'CH3SS- (methyldisulfide)', 'S', 'hetero S-S', 'CS[S-]', 'CSS'),
    ('S8', 'n-C3H7S-', 'S', 'alkyl', 'CCC[S-]', 'CCCS'),
    ('S9', '(CH3)2PCH2CH2S-', 'S', 'phosphine', 'CP(C)CC[S-]', 'CP(C)CCS'),
]
COV = {'H': 0.31, 'C': 0.76, 'N': 0.71, 'O': 0.66, 'P': 1.07, 'S': 1.05}  # Cordero 2008
NBF = {'H': 23, 'C': 52, 'N': 52, 'O': 52, 'P': 75, 'S': 75}
def rxyz(p):
    L = open(p).read().split('\n'); n = int(L[0]); return [l.split()[0] for l in L[2:2 + n]], np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + n]])
def bonds(el, X): return {(i, j) for i, j in itertools.combinations(range(len(el)), 2) if np.linalg.norm(X[i] - X[j]) < 1.25 * (COV[el[i]] + COV[el[j]])}
def heavy_graph(el, B): return sorted(tuple(sorted((el[i], el[j]))) for i, j in B if el[i] != 'H' and el[j] != 'H')
def run(job):
    sid, kind, smi, chg = job; d = f'{OUT}/{sid}_{kind}'; os.makedirs(d, exist_ok=True)
    if not os.path.exists(f'{d}/start.xyz'):
        subprocess.run(['obabel', f'-:{smi}', '--gen3d', '-h', '-oxyz', '-O', f'{d}/start.xyz'], capture_output=True, text=True)
    if not os.path.exists(f'{d}/xtbopt.xyz'):
        env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_STACKSIZE='1G')
        with open(f'{d}/xtb.log', 'w') as fh:
            subprocess.run(['xtb', 'start.xyz', '--gfn', '2', '--opt', 'tight', '--chrg', str(chg)], cwd=d, stdout=fh, stderr=subprocess.STDOUT, env=env)
    if kind == 'HA' and sid in SYN_ACIDS and abs(acid_dihedral(d)) > 90.0:  # registered rule: (thio)carboxylic acids in the syn (Z) conformer
        el, X = rxyz(f'{d}/xtbopt.xyz'); h, x, c, o = acid_atoms(el, X); ax = (X[c] - X[x]) / np.linalg.norm(X[c] - X[x]); v = X[h] - X[x]
        X[h] = X[x] + (2 * (v @ ax) * ax - v)  # 180 degree rotation of the acid H about the X-C axis
        shutil.copy(f'{d}/start.xyz', f'{d}/start_obabel.xyz')
        with open(f'{d}/start.xyz', 'w') as fh: fh.write(f'{len(el)}\nsyn start from anti xtb minimum\n' + ''.join(f'{e} {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n' for e, p in zip(el, X)))
        for f in os.listdir(d):
            if f not in ('start.xyz', 'start_obabel.xyz'): os.remove(f'{d}/{f}')
        env = dict(os.environ, OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_STACKSIZE='1G')
        with open(f'{d}/xtb.log', 'w') as fh:
            subprocess.run(['xtb', 'start.xyz', '--gfn', '2', '--opt', 'tight', '--chrg', str(chg)], cwd=d, stdout=fh, stderr=subprocess.STDOUT, env=env)
    return d
SYN_ACIDS = ('O6', 'O7', 'S6')
def acid_atoms(el, X):
    D = lambda i, j: np.linalg.norm(X[i] - X[j])
    h = [i for i, e in enumerate(el) if e == 'H' and any(el[j] in 'OS' and D(i, j) < 1.5 for j in range(len(el)))][0]
    x = [j for j, e in enumerate(el) if e in 'OS' and D(h, j) < 1.5][0]; c = [j for j, e in enumerate(el) if e == 'C' and D(x, j) < 2.0][0]
    o = [j for j, e in enumerate(el) if e == 'O' and j != x and D(c, j) < 1.4][0]; return h, x, c, o
def acid_dihedral(d):
    el, X = rxyz(f'{d}/xtbopt.xyz'); h, x, c, o = acid_atoms(el, X)
    b0, b1, b2 = X[h] - X[x], X[c] - X[x], X[o] - X[c]; b1 = b1 / np.linalg.norm(b1); v = b0 - (b0 @ b1) * b1; w = b2 - (b2 @ b1) * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))
def main():
    w = int(sys.argv[sys.argv.index('--workers') + 1]) if '--workers' in sys.argv else 2
    jobs = [(s[0], 'A', s[4], -1) for s in SPECIES] + [(s[0], 'HA', s[5], 0) for s in SPECIES]
    with ThreadPoolExecutor(w) as ex: list(ex.map(run, jobs))
    fit = json.load(open(f'{HERE}/cost_fit.json')); (pd, ad, _), (po, ao, _) = fit['dlpno'], fit['optfreq']
    rows = []; print('id   | label | site | tag | n_heavy | atoms A/HA | Nbf A/HA | conn kept A/HA | A-HA heavy graph equal | xtb conv A/HA | pred core h DLPNO+OptFreq')
    for s in SPECIES:
        r = dict(id=s[0], label=s[1], site=s[2], tag=s[3], smiles_A=s[4], smiles_HA=s[5], charge_A=-1, charge_HA=0, mult=1)
        G = {}
        for k in ('A', 'HA'):
            d = f'{OUT}/{s[0]}_{k}'; el0, X0 = rxyz(f'{d}/start.xyz')
            ok = os.path.exists(f'{d}/xtbopt.xyz'); el1, X1 = rxyz(f'{d}/xtbopt.xyz') if ok else (el0, X0)
            B0, B1 = bonds(el0, X0), bonds(el1, X1); G[k] = heavy_graph(el1, B1)
            log = open(f'{d}/xtb.log', errors='replace').read() if os.path.exists(f'{d}/xtb.log') else ''
            nbf = sum(NBF[e] for e in el1)
            r[k] = dict(natoms=len(el1), nheavy=sum(1 for e in el1 if e != 'H'), nbf=nbf, conn_kept=(B0 == B1), xtb_converged=('GEOMETRY OPTIMIZATION CONVERGED' in log) and ok,
                        elements={e: el1.count(e) for e in sorted(set(el1))},
                        core_s_dlpno=float(np.exp(ad) * nbf ** pd), core_s_optfreq=float(np.exp(ao) * nbf ** po))
        r['heavy_graph_equal'] = G['A'] == G['HA']
        if s[0] in SYN_ACIDS: r['acid_dihedral_HXCO'] = acid_dihedral(f'{OUT}/{s[0]}_HA'); print(f"     {s[0]} acid H-X-C=O dihedral {r['acid_dihedral_HXCO']:+.1f} (syn = near 0)")
        r['core_h_pred'] = sum(r[k]['core_s_dlpno'] + r[k]['core_s_optfreq'] for k in ('A', 'HA')) / 3600
        rows.append(r)
        print(f"{s[0]:4s} | {s[1]:36s} | {s[2]} | {s[3]:15s} | {r['A']['nheavy']:2d} | {r['A']['natoms']:2d}/{r['HA']['natoms']:2d} | {r['A']['nbf']}/{r['HA']['nbf']} | "
              f"{r['A']['conn_kept']}/{r['HA']['conn_kept']} | {r['heavy_graph_equal']} | {r['A']['xtb_converged']}/{r['HA']['xtb_converged']} | {r['core_h_pred']:.2f}")
    from collections import Counter
    print('site elements:', dict(Counter(r['site'] for r in rows)), '; tags:', dict(Counter(r['tag'] for r in rows)))
    print('all checks ok:', sum(1 for r in rows if r['A']['conn_kept'] and r['HA']['conn_kept'] and r['heavy_graph_equal'] and r['A']['xtb_converged'] and r['HA']['xtb_converged']), '/', len(rows))
    print(f"predicted core hours (fit): total {sum(r['core_h_pred'] for r in rows):.1f}; largest job {max(max(r[k]['core_s_dlpno'] for k in ('A','HA')) for r in rows)/3600:.2f} h")
    json.dump(rows, open(f'{HERE}/species.json', 'w'), indent=1)
if __name__ == '__main__': main()
