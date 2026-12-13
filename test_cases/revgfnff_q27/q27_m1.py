#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q Q27 M1; AI-generated, measurement only).
"""M1: term decomposition of the cli_gfnff_21 structures (F- ... CH3Cl complex, Cl-CH3-Cl TS) in both arms.
OLD = -method revgfnff -gfnff.rev_well_tail_match_skip_h false, NEW = -method revgfnff (preset b2 incl. skip_h).
Per run: energy, verbosity-2 term table (rest = total - listed terms = CSR offset + SOFT transfer), WELLDUMP per bond.
Output: m1.json and a report on stdout (kcal/mol)."""
import json, os, re, shutil, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(f'{HERE}/../..')
BIN = os.environ.get('Q27_BIN', f'{REPO}/release_m/curcuma')
K = 627.5094740631
KJ = 4.184
BOHR = 0.52917721090
RCOV = {'H': 0.32, 'C': 0.75, 'N': 0.71, 'O': 0.64, 'F': 0.60, 'S': 1.04, 'Cl': 1.00, 'Br': 1.17, 'I': 1.36}  # GFN-FF (A)
S = {'cp': f'{REPO}/test_cases/structures/clusters/fluoride-ch3cl.sn2-complex.xyz',
     'ts': f'{REPO}/test_cases/structures/clusters/chloride-ch3cl.sn2-ts.xyz'}
ARMS = {'OLD': ['-gfnff.rev_well_tail_match_skip_h', 'false'], 'NEW': []}
CSR = ['-gfnff.rev_charge_state_ref', 'true']
R023 = ['-gfnff.rev_frag_soft_charge', 'false', '-gfnff.rev_vb_contact_rep', 'true', '-gfnff.rev_vb_bond_dissoc', 'true']
VAR = {'b2': [], 'A': ['-gfnff.rev_vb_diabat', 'A'], 'B': ['-gfnff.rev_vb_diabat', 'B'],
       'A_r023': ['-gfnff.rev_vb_diabat', 'A', *R023], 'B_r023': ['-gfnff.rev_vb_diabat', 'B', *R023],
       'evb': ['-gfnff.rev_vb_evb', 'true']}
TERMS = ['Bond', 'Angle', 'Dihedral', 'Inversion', 'sTors', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)',
         'Coulomb', 'H-bonds', 'X-bonds', 'ATM (3-body)', 'BATM', 'OverCoord']


def run(job):
    s, arm, var = job
    d = tempfile.mkdtemp(prefix='m1_', dir=f'{HERE}/runs_m1')
    try:
        shutil.copy(S[s], f'{d}/s.xyz')
        cmd = [BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', '-1', *ARMS[arm], *CSR, *VAR[var],
               '-gfnff.cache_topology', 'false', '-threads', '1', '-verbosity', '2', '-no_bmt']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600,
                           env=dict(os.environ, CURCUMA_WELLDUMP='1'))
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', out)
        res = {'E': float(m.group(1)) if m else None, 'terms': {}, 'wells': [], 'rc': p.returncode}
        # last decomposition table in the output (for evb: the diabats print their own tables, keep all)
        tabs = out.split('GFN-FF Energy Decomposition')
        res['ntab'] = len(tabs) - 1
        if len(tabs) > 1:
            t = tabs[-1]
            for name in TERMS + ['Total']:
                mm = re.search(r'\]\s+' + re.escape(name) + r'\s+([-+]\d+\.\d+)', t)
                if mm:
                    res['terms'][name] = float(mm.group(1))
        for mm in re.finditer(r'WELLDUMP (\d+)-(\d+) r=(\S+) r0=(\S+) fc=(\S+) alpha=(\S+) form=(\d+) well=(\S+) w=(\S+) E=(\S+)', out):
            res['wells'].append([int(mm.group(1)), int(mm.group(2))] + [float(mm.group(k)) for k in range(3, 11)])
        ev = re.findall(r'rev_vb_evb: E_A (-?\d+\.\d+) E_B (-?\d+\.\d+) H12 (-?\d+\.\d+) Eh, c_A\^2 (\S+), g (\S+)', out)
        if ev:
            res["evb"] = [float(x.rstrip(",")) for x in ev[-1]]
        res['soft'] = [float(x) for x in re.findall(r'transfer energy ([-+]\d+\.\d+) Eh', out)]
        res['csr'] = [float(x) for x in re.findall(r'rev_charge_state_ref: offset ([-+]\d+\.\d+) Eh', out)]
        if m is None:
            res['tail'] = out[-800:]
        return job, res
    finally:
        shutil.rmtree(d, ignore_errors=True)


def elements(path):
    L = open(path).read().split('\n'); n = int(L[0])
    return [l.split()[0] for l in L[2:2 + n]]


def main():
    os.makedirs(f'{HERE}/runs_m1', exist_ok=True)
    jobs = [(s, a, v) for s in S for a in ARMS for v in VAR]
    with ThreadPoolExecutor(8) as ex:
        R = {'|'.join(j): r for j, r in ex.map(run, jobs)}
    json.dump(R, open(f'{HERE}/m1.json', 'w'), indent=1)
    print('binary', BIN)
    for s in S:
        el = elements(S[s])
        print(f'\n=== {s} ({os.path.basename(S[s])}) ===')
        for v in VAR:
            o, n = R[f'{s}|OLD|{v}'], R[f'{s}|NEW|{v}']
            if o['E'] is None or n['E'] is None:
                print(f'{v}: failed', o.get('tail', ''), n.get('tail', '')); continue
            dE = (n['E'] - o['E']) * K
            print(f'{v:7s} E OLD {o["E"]:.8f} NEW {n["E"]:.8f} Eh; NEW - OLD {dE:+.4f} kcal/mol ({dE * KJ:+.3f} kJ/mol); bitwise {o["E"] == n["E"]}')
            if v == 'evb':
                print(f'        OLD E_A,E_B,H12,cA2,g = {o.get("evb")}; NEW = {n.get("evb")}')
                continue
            to, tn = o['terms'], n['terms']
            rest_o = to['Total'] - sum(to.get(t, 0.0) for t in TERMS); rest_n = tn['Total'] - sum(tn.get(t, 0.0) for t in TERMS)
            parts = [(t, (tn.get(t, 0) - to.get(t, 0)) * K) for t in TERMS] + [('rest (CSR + SOFT)', (rest_n - rest_o) * K)]
            print('        term changes (kcal/mol): ' + ', '.join(f'{t} {x:+.4f}' for t, x in parts if abs(x) >= 5e-5) or '        none')
            for wo, wn in zip(o['wells'], n['wells']):
                i, j = wo[0], wo[1]
                if el[i - 1] == 'H' or el[j - 1] == 'H':
                    if wo[2:] != wn[2:]:
                        print(f'        X-H well changed {el[i-1]}{i}-{el[j-1]}{j}')
                    continue
                r, r0 = wo[2], wo[3]
                u = (r - r0) * BOHR / (RCOV[el[i - 1]] + RCOV[el[j - 1]])
                print(f'        well {el[i-1]}{i}-{el[j-1]}{j}: r {r * BOHR:.4f} A, r0 {r0 * BOHR:.4f} A, u {u:.3f}, w {wo[8]:.4f}; '
                      f'E OLD {wo[9] * K:+.3f} NEW {wn[9] * K:+.3f} kcal/mol (diff {(wn[9] - wo[9]) * K:+.4f}); |fc| {abs(wo[4]) * K:.2f}')
            if len(o['wells']) != len(n['wells']):
                print('        well list length differs', len(o['wells']), len(n['wells']))
        for arm in ARMS:
            g = lambda v: R[f'{s}|{arm}|{v}']['E']
            print(f'{arm}: E_A - E_B (s1) {(g("A") - g("B")) * K:+.3f} kcal/mol ({(g("A") - g("B")) * K * KJ:+.2f} kJ/mol); '
                  f'(R0+R2+R3) {(g("A_r023") - g("B_r023")) * K:+.3f}; B - b2 {(g("B") - g("b2")) * K:+.2e}; A - b2 {(g("A") - g("b2")) * K:+.3f}')


if __name__ == '__main__':
    main()
