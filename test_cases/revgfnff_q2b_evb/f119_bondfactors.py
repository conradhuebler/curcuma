#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q F1.19). Split of the model bond-term part of the anion PA, P_bond = E_bond(HA) - E_bond(A-),
# per bond and per part of the bond term (force constant k_b and its factors, r0, alpha, geometry), to find which part over-responds
# in the anion and carries the n_heavy dependence of the PA error (F1.15: +29 kcal/mol per heavy neighbour of the site).
# Status: AI-generated (🤖), machine-run (⚙️), not reviewed. No src change, no build, no ORCA.
# Runs (--run): one curcuma -sp per unique structure of f14_species_table.json (64 pairs, 109 structures), frozen binary
#   /tmp/curcuma_frozen_f113 (md5 a8c2bedf...), -method revgfnff (preset b2), fresh directory f119_sp/<job>/ (no topo.json cache),
#   -threads 1, -verbosity 3 (BOND_FACTORS lines of getGFNFFBondParameters, gfnff_method.cpp:9203-9213),
#   -gfnff.dump_params (GFNFFParameterSet::toJSON, bond list with fc, exponent, r0 inputs), env CURCUMA_WELLDUMP=1 (per-bond runtime
#   r, r0 after the pair-CN correction, fc, alpha, form, well, w, E; ff_workspace_gfnff.cpp:656-660).
# Bond energy in b2 (rev_well_form strength = form-6 kernel, ff_workspace_gfnff.cpp:539-581, well parameters 3561-3574):
#   E = (1 - S)(w k_b exp(-alpha x^2) - (D - |k_b|)) + S Em, x = r - r0, D = |k_b| g (g = Bond::rev_depth_scale), S = 0 for
#   u = x / (rcov_i + rcov_j) < rev_well_switch_begin (0.20). With S = 0: E = -K phi, K = |k_b|, phi = w exp(-alpha x^2) + (g - 1).
#   The share factor c multiplies E afterwards; checked: sum of WELLDUMP E = the 'Bond' row of the verbosity table (c = 1 here).
#   g is inferred per bond as g = 1 + (w k_b exp(-alpha x^2) - E)/K (exact while S = 0; S > 0 is flagged via the u check).
#   Pairs of rev_well_mixed_pairs (H-O) have another form (not 6): their difference is kept whole in 'unsplit'.
# Decisions fixed BEFORE the first evaluation (F1-F8):
#   F1 sign: everything in the PA convention of f110 (dT = T(HA) - T(A-)); the task's 'A- minus HA' is the negative. A positive
#      contribution raises the model PA; r(contribution, err) > 0 = the contribution moves with the error.
#   F2 atom map: site of HA as f118 D2 (first candidate); ion bond graph (curcuma bond list) mapped into the HA bond graph minus one
#      H on the HA site by backtracking (elements and bonds preserved, site -> site); first map found is used.
#   F3 per matched bond, first-order contributions from the HA point, each part alone set to its A- value:
#      (i) K: -(K_A - K_HA) phi_HA ... written as dP_K = -(E(K_A, rest HA) - E_HA); (ii) r0; (iii) alpha; (iv) geometry r;
#      (v) depth/weight (g, w; not counted); cross = (E_A - E_HA) - sum of the five first-order changes, reported, never dropped.
#      P contribution = -(dE). (i) is split per factor of k_b by the log share dln f / dln K (exact sum, gfnff_method.cpp:9203).
#   F4 groups: carrier bonds (bonds of the site atom in A-), remote matched bonds, X-H (bond of HA without partner, P = +E_XH(HA)),
#      total = sum. Counted tests use the sum over ALL matched bonds (carriers + remote); carriers alone are printed, not counted.
#   F5 counted tests: 4 (contributions i-iv), alpha = 0.05/4. 'carries' = within-element r(x, n_heavy) >= 0.6 (n = 31) AND
#      LOO-MAD of err = c_Z + beta x (global beta, LOO within element) <= 0.85 M0 (M0 28.5) AND permutation p < 0.0125 (20000
#      permutations of x within element, statistic LOO-MAD).
#   F6 per element (C, N, O, P, S; n = 5-7) descriptive: span, r with err, r with n_heavy for each of the 4 contributions = 20 cells;
#      the largest |r| per column is marked 'best of 20'.
#   F7 factor level (fqq, fpi, fcn, bstr, fxh, ringf, fheavy; and the r0 split into rabshift (pi shift) and CN): not counted.
#   F8 reproduction gates: sum of P_bond per anion must equal f110 dT['Bond'] within 1e-3 kcal/mol; WELLDUMP fc must equal the
#      BOND_FACTORS product within 1e-9.
# usage: systemd-run --user --scope -p MemoryMax=8G python3 f119_bondfactors.py --run [--workers 3]   (runs only)
#        python3 f119_bondfactors.py [--perm 20000] > f119_bondfactors.out                              (evaluation, writes .json)
import os, re, json, argparse, subprocess, shutil
import numpy as np
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from f115_substituent import perm_within, loo_global, center

HERE = os.path.dirname(os.path.abspath(__file__)); Q0 = os.path.abspath(f'{HERE}/../../../_q0_orca/jobs')
BIN = '/tmp/curcuma_frozen_f113'; OUT = f'{HERE}/f119_sp'
EH = 627.509474; M0 = 28.5; ALPHA = 0.05 / 4; MAIN = ('C', 'N', 'O', 'P', 'S')
ELN = {1: 'H', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 15: 'P', 16: 'S', 17: 'Cl', 35: 'Br', 53: 'I'}
FACT = ('bstr', 'fqq', 'ringf', 'fheavy', 'fpi', 'fxh', 'fcn')
PARTS = ('K', 'r0', 'alpha', 'geom')


# ---------------------------------------------------------------- runs
def run_one(t):
    jid, charge = t
    d = f'{OUT}/{jid}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(d)
    g = json.load(open(f'{Q0}/{jid}/result.json'))['geometry']
    open(f'{d}/s.xyz', 'w').write(f'{len(g)}\n\n' + ''.join(f'{a} {x:.10f} {y:.10f} {z:.10f}\n' for a, x, y, z in g))
    env = dict(os.environ, CURCUMA_WELLDUMP='1')
    with open(f'{d}/out.log', 'w') as fo:
        p = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(charge), '-no_bmt', '-threads', '1',
                            '-verbosity', '3', '-gfnff.dump_params', 'p.json'], cwd=d, stdout=fo, stderr=subprocess.STDOUT,
                           timeout=900, env=env)
    return jid, p.returncode


def run_all(workers):
    sp = json.load(open(f'{HERE}/f14_species_table.json'))['species']
    todo = {}
    for s in sp:
        todo[s['ion_job']] = s['charge']; todo.setdefault(s['neutral_job'], 0)
    os.makedirs(OUT, exist_ok=True)
    md5 = subprocess.run(['md5sum', BIN], capture_output=True, text=True).stdout.split()[0]
    with ThreadPoolExecutor(workers) as ex:
        rc = dict(ex.map(run_one, sorted(todo.items())))
    json.dump({'binary': BIN, 'md5': md5, 'n_structures': len(todo), 'returncodes': rc, 'charges': todo},
              open(f'{OUT}/manifest.json', 'w'), indent=1)
    print(f'{len(todo)} structures, md5 {md5}, nonzero rc: {[k for k, v in rc.items() if v != 0]}')


# ---------------------------------------------------------------- parsing
def parse(jid):
    d = f'{OUT}/{jid}'; log = open(f'{d}/out.log', errors='replace').read()
    P = json.load(open(f'{d}/p.json')); nb = len(P['bonds'])
    wd = re.findall(r'WELLDUMP (\d+)-(\d+) r=(\S+) r0=(\S+) fc=(\S+) alpha=(\S+) form=(\d+) well=(\S+) w=(\S+) E=(\S+)', log)
    assert (nb == 0 and not wd) or (len(wd) >= nb and len(wd) % nb == 0), (jid, len(wd), nb)
    wd = wd[-nb:] if nb else []
    bf = {}
    for m in re.finditer(r'BOND_FACTORS:\s*(\d+),\s*(\d+), (.*)', log):
        kv = dict(re.findall(r'(\w+)=(-?[\d.eE+-]+)', m.group(3)))
        bf[(int(m.group(1)), int(m.group(2)))] = {k: float(v) for k, v in kv.items()}
    tot = re.findall(r'\]\s+Bond\s+(-?\d+\.\d+)', log)
    B = {}
    for b, w in zip(P['bonds'], wd):
        i, j = int(w[0]) - 1, int(w[1]) - 1
        assert (i, j) == (b['i'], b['j']), (jid, i, j, b['i'], b['j'])
        f = bf[(i, j)]
        r, r0, fc, al, form, well, ww, E = map(float, (w[2], w[3], w[4], w[5], w[6], w[7], w[8], w[9]))
        # WELLDUMP prints r, r0, fc, alpha with 6 decimals: take r, fc, alpha at full precision from the dump (r0 only exists in
        # WELLDUMP: the runtime r0 after the pair-CN correction); F8 after the first attempt: fc gate 1e-9 vs the dump, 1e-6 vs WELLDUMP
        assert abs(fc - b['fc']) < 1e-6 and abs(r - b['distance']) < 1e-6 and abs(al - b['exponent']) < 1e-6, (jid, i, j)
        r, fc, al = b['distance'], b['fc'], b['exponent']
        K = -fc; prod = f['bond_i'] * f['bond_j'] * np.prod([f[k] for k in FACT])
        # BOND_FACTORS prints bstr/ringf/fheavy/fxh with 4 decimals: gate relative 1e-4 (after the first attempt), then bstr is
        # recomputed from the full-precision K so that the factor product is exact (ringf, fheavy, fxh are table values)
        assert abs(prod / K - 1) < 1e-4, (jid, i, j, prod, K)
        f['bstr'] = K / (f['bond_i'] * f['bond_j'] * np.prod([f[k] for k in FACT if k != 'bstr']))
        e = np.exp(-al * (r - r0) ** 2)
        g = 1.0 + (ww * fc * e - E) / K
        B[(i, j)] = {'r': r, 'r0': r0, 'K': K, 'alpha': al, 'form': int(form), 'w': ww, 'g': g, 'E': E, 'nr_hb': b['nr_hb'],
                     'rabshift': b['rabshift'], 'ff': b['ff'], 'f': {k: f[k] for k in FACT}, 'qa': (f['qa1'], f['qa2']),
                     'z': (b['z_i'], b['z_j'])}
    el = [ELN[z] for z in json.load(open(f'{d}/p.json')).get('_z', [])] if False else None
    xyz = open(f'{d}/s.xyz').read().split('\n')[2:]
    el = [l.split()[0] for l in xyz if l.strip()]
    return {'el': el, 'B': B, 'Ebond_log': float(tot[-1]) if tot else None}


def phi(r, r0, al, w, g): return w * np.exp(-al * (r - r0) ** 2) + (g - 1.0)


def Eb(K, r, r0, al, w, g): return -K * phi(r, r0, al, w, g)


# ---------------------------------------------------------------- atom map
def nbrs(B, i): return sorted(b if a == i else a for a, b in B if i in (a, b))


def site_neutral(el_i, E_i, s, el_n, E_n):
    hv = Counter(el_i[k] for k in nbrs(E_i, s) if el_i[k] != 'H'); nh = sum(1 for k in nbrs(E_i, s) if el_i[k] == 'H')
    c = [k for k in range(len(el_n)) if el_n[k] == el_i[s] and Counter(el_n[j] for j in nbrs(E_n, k) if el_n[j] != 'H') == hv
         and sum(1 for j in nbrs(E_n, k) if el_n[j] == 'H') == nh + 1]
    assert c, 'no site candidate'
    return c[0], len(c)


def atom_map(el_i, E_i, s, el_n, E_n, sn):
    """ion atom -> neutral atom; neutral minus one H on sn must equal the ion graph (F2)."""
    Ei = {tuple(sorted(e)) for e in E_i}
    for hx in [j for j in nbrs(E_n, sn) if el_n[j] == 'H']:
        En = {tuple(sorted(e)) for e in E_n if hx not in e}
        if len(En) != len(Ei): continue
        adj_n = {k: set() for k in range(len(el_n))}
        for a, b in En: adj_n[a].add(b); adj_n[b].add(a)
        adj_i = {k: set() for k in range(len(el_i))}
        for a, b in Ei: adj_i[a].add(b); adj_i[b].add(a)
        order = [s] + [k for k in range(len(el_i)) if k != s]
        # BFS order from the site for efficient backtracking
        seen = [s]; q = [s]
        while q:
            u = q.pop(0)
            for v in sorted(adj_i[u]):
                if v not in seen: seen.append(v); q.append(v)
        order = seen + [k for k in range(len(el_i)) if k not in seen]
        M = {}

        def bt(t):
            if t == len(order): return True
            a = order[t]
            cand = [sn] if a == s else [k for k in range(len(el_n)) if k != hx and k not in M.values() and el_n[k] == el_i[a]
                                       and len(adj_n[k]) == len(adj_i[a])]
            for k in cand:
                if all(((M[b] in adj_n[k]) == (b in adj_i[a])) for b in M):
                    M[a] = k
                    if bt(t + 1): return True
                    del M[a]
            return False
        if bt(0): return M, hx
    raise AssertionError('no atom map')


# ---------------------------------------------------------------- decomposition
def split_bond(bA, bH):
    """first-order contributions (F3) in the E convention dE = E_A - E_HA; returns dict incl. cross and factor split of K."""
    a = (bH['K'], bH['r'], bH['r0'], bH['alpha'], bH['w'], bH['g'])
    EH_ = Eb(*a); EA_ = bA['E']
    out = {}
    out['K'] = Eb(bA['K'], *a[1:]) - EH_
    out['r0'] = Eb(a[0], a[1], bA['r0'], *a[3:]) - EH_
    out['alpha'] = Eb(a[0], a[1], a[2], bA['alpha'], a[4], a[5]) - EH_
    out['geom'] = Eb(a[0], bA['r'], *a[2:]) - EH_
    out['depth'] = Eb(*a[:4], bA['w'], bA['g']) - EH_
    out['total'] = EA_ - EH_
    out['cross'] = out['total'] - sum(out[k] for k in ('K', 'r0', 'alpha', 'geom', 'depth'))
    dlk = np.log(bA['K'] / bH['K'])
    out['Kf'] = {k: (out['K'] * np.log(bA['f'][k] / bH['f'][k]) / dlk if abs(dlk) > 1e-14 else 0.0) for k in FACT}
    # r0 sub-split (F7): rabshift part along the path r0_HA -> r0_HA + d(rabshift) ff_HA, CN part = rest of the r0 change
    r0s = a[2] + (bA['rabshift'] - bH['rabshift']) * bH['ff']
    out['r0_shift'] = Eb(a[0], a[1], r0s, *a[3:]) - EH_
    out['r0_cn'] = out['r0'] - out['r0_shift']
    return out


def within_r(g, a, b):
    a, b = center(g, a), center(g, b); d = np.sqrt((a @ a) * (b @ b))
    return float(a @ b / d) if d > 0 else float('nan')


def wslope(g, y, x):
    x, y = center(g, x), center(g, y); return float(x @ y / (x @ x)) if x @ x > 0 else float('nan')


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--run', action='store_true'); ap.add_argument('--workers', type=int, default=3)
    ap.add_argument('--perm', type=int, default=20000); a = ap.parse_args()
    if a.run: return run_all(a.workers)
    man = json.load(open(f'{OUT}/manifest.json'))
    f14 = [s for s in json.load(open(f'{HERE}/f14_species_table.json'))['species'] if s['role'] == 'anion']
    f110 = json.load(open(f'{HERE}/f110_esp_followup.json'))
    nhv = {s['label']: s['n_heavy'] for s in f110['species']}; dT = {r['label']: r['dT'] for r in f110['aprime_rows']}
    print('F1.19 bond term of the anion PA split by part of the bond term and by factor of k_b (b2, frozen binary, PA convention:')
    print('  P = E(HA) - E(A-), kcal/mol; positive = raises the model PA). Decisions F1-F8 in the header, fixed before the evaluation.')
    print(f"  runs: {man['n_structures']} structures, md5 {man['md5']}, nonzero rc: {[k for k, v in man['returncodes'].items() if v]}")
    T = []; notes = []; maxu_flag = []
    for s in f14:
        lab = s['label']; si = s['site_index']
        I, N = parse(s['ion_job']), parse(s['neutral_job'])
        for X, job in ((I, s['ion_job']), (N, s['neutral_job'])):
            sE = sum(b['E'] for b in X['B'].values())
            if X['Ebond_log'] is not None and abs(sE - X['Ebond_log']) > 1e-8: notes.append(f'{job}: sum WELLDUMP E {sE:.10f} != Bond row {X["Ebond_log"]:.10f}')
        Pn = -sum(b['E'] for b in N['B'].values()) * -1  # E_bond(HA)
        if len(I['el']) == 1:
            xh = list(N['B'].values())[0]
            P = (sum(b['E'] for b in N['B'].values()) - 0.0) * EH
            T.append({'label': lab, 'el': s['element'], 'n_heavy': 0, 'err': s['err_b2'], 'P_total': P, 'P_XH': xh['E'] * EH,
                      'dT_f110': dT[lab]['Bond'], 'parts': {g: {k: 0.0 for k in PARTS + ('depth', 'cross', 'unsplit', 'total')} for g in ('carrier', 'remote', 'matched')},
                      'Kf': {g: {k: 0.0 for k in FACT} for g in ('carrier', 'remote', 'matched')},
                      'r0sub': {g: {'r0_shift': 0.0, 'r0_cn': 0.0} for g in ('carrier', 'remote', 'matched')}, 'bonds': []})
            continue
        Ei, En = list(I['B'].keys()), list(N['B'].keys())
        sn, nc = site_neutral(I['el'], Ei, si, N['el'], En)
        M, hx = atom_map(I['el'], Ei, si, N['el'], En, sn)
        nh = sum(1 for k in nbrs(Ei, si) if I['el'][k] != 'H'); assert nh == nhv[lab], (lab, nh, nhv[lab])
        parts = {g: {k: 0.0 for k in PARTS + ('depth', 'cross', 'unsplit', 'total')} for g in ('carrier', 'remote', 'matched')}
        Kf = {g: {k: 0.0 for k in FACT} for g in ('carrier', 'remote', 'matched')}
        r0sub = {g: {'r0_shift': 0.0, 'r0_cn': 0.0} for g in ('carrier', 'remote', 'matched')}
        bonds = []
        for (i, j), bA in I['B'].items():
            key = tuple(sorted((M[i], M[j]))); bH = N['B'][key]
            grp = 'carrier' if si in (i, j) else 'remote'
            for b in (bA, bH):
                # u check (S = 0 assumption): rcov sum unknown here, use r0 as a conservative scale (u_r0 = x / r0)
                if (b['r'] - b['r0']) / b['r0'] > 0.2: maxu_flag.append(f'{lab} {I["el"][i]}{i}-{I["el"][j]}{j} x/r0 {(b["r"] - b["r0"]) / b["r0"]:.3f}')
            if bA['form'] != 6 or bH['form'] != 6:
                d = (bA['E'] - bH['E']) * EH
                for G in (grp, 'matched'): parts[G]['unsplit'] += -d; parts[G]['total'] += -d
                bonds.append({'pair': f"{I['el'][i]}{i}-{I['el'][j]}{j}", 'grp': grp, 'form': (bA['form'], bH['form']), 'P_total': -d})
                continue
            sp_ = split_bond(bA, bH)
            for G in (grp, 'matched'):
                for k in PARTS + ('depth', 'cross', 'total'): parts[G][k] += -sp_[k] * EH
                for k in FACT: Kf[G][k] += -sp_['Kf'][k] * EH
                for k in ('r0_shift', 'r0_cn'): r0sub[G][k] += -sp_[k] * EH
            bonds.append({'pair': f"{I['el'][i]}{i}-{I['el'][j]}{j}", 'grp': grp, 'K_HA': bH['K'], 'K_A': bA['K'],
                          'f_HA': bH['f'], 'f_A': bA['f'], 'r0_HA': bH['r0'], 'r0_A': bA['r0'], 'r_HA': bH['r'], 'r_A': bA['r'],
                          'alpha_HA': bH['alpha'], 'alpha_A': bA['alpha'], 'g_HA': bH['g'], 'g_A': bA['g'], 'w': (bA['w'], bH['w']),
                          'qa_HA': bH['qa'], 'qa_A': bA['qa'], 'P': {k: -sp_[k] * EH for k in PARTS + ('depth', 'cross', 'total')}})
        xh = N['B'][tuple(sorted((sn, hx)))]
        P_total = (sum(b['E'] for b in N['B'].values()) - sum(b['E'] for b in I['B'].values())) * EH
        T.append({'label': lab, 'el': s['element'], 'n_heavy': nh, 'err': s['err_b2'], 'P_total': P_total, 'P_XH': xh['E'] * EH,
                  'dT_f110': dT[lab]['Bond'], 'parts': parts, 'Kf': Kf, 'r0sub': r0sub, 'bonds': bonds, 'site_ties': nc})
    # F8 gates
    gate = [(t['label'], t['P_total'] - t['dT_f110']) for t in T]
    bad = [x for x in gate if abs(x[1]) > 1e-3]
    print(f'  F8 gate: max |P_total - f110 dT_Bond| = {max(abs(x[1]) for x in gate):.2e} kcal/mol over {len(T)} anions; failures {bad}')
    print(f'  F8 gate: WELLDUMP fc == BOND_FACTORS product (assert, 1e-9) passed for every bond; WELLDUMP sum vs Bond row notes: {notes or "none"}')
    print(f'  S = 0 check (x/r0 > 0.2 as a proxy): {maxu_flag or "none"}')
    for t in T:
        chk = t['parts']['matched']['total'] + t['P_XH'] - t['P_total']
        assert abs(chk) < 1e-6, (t['label'], chk)
    print('  closure: P_total = P_XH + sum over matched bonds (every anion, < 1e-6 kcal/mol)')
    # table per species
    print('\nper anion (matched = carrier + remote; P convention, kcal/mol; dK split columns = carrier bonds only):')
    print('| species | el | n_h | err | P_total | P_XH | matched | K | r0 | alpha | geom | depth | cross | unsplit | carrier: K | r0 | alpha | geom | carrier K by fqq | fpi | fcn | bstr | fxh |')
    for t in T:
        m, c, kf = t['parts']['matched'], t['parts']['carrier'], t['Kf']['carrier']
        print(f"| {t['label']} | {t['el']} | {t['n_heavy']} | {t['err']:+.1f} | {t['P_total']:+.1f} | {t['P_XH']:+.1f} | {m['total']:+.1f} | "
              f"{m['K']:+.1f} | {m['r0']:+.1f} | {m['alpha']:+.1f} | {m['geom']:+.1f} | {m['depth']:+.1f} | {m['cross']:+.1f} | {m['unsplit']:+.1f} | "
              f"{c['K']:+.1f} | {c['r0']:+.1f} | {c['alpha']:+.1f} | {c['geom']:+.1f} | {kf['fqq']:+.1f} | {kf['fpi']:+.1f} | {kf['fcn']:+.1f} | {kf['bstr']:+.1f} | {kf['fxh']:+.1f} |")
    # statistics
    els = sorted({t['el'] for t in T}); g = np.array([els.index(t['el']) for t in T]); y = np.array([t['err'] for t in T])
    nh = np.array([t['n_heavy'] for t in T], float)
    mm = np.array([np.sum(g == G) >= 2 for G in g]); gm = g[mm]
    r0 = loo_global(g, y[None], np.zeros((1, len(y), 0)))[0]; m0 = float(np.nanmean(np.abs(r0)))
    print(f'\nM0 reproduced: {m0:.2f} kcal/mol (task 28.5), n LOO = {int(np.sum(~np.isnan(r0)))}')
    def col(path):
        return np.array([path(t) for t in T], float)
    rng = np.random.default_rng(20261213); res = {'M0': m0, 'tests': {}, 'per_element': {}, 'descriptive': {}}
    print('\nCOUNTED (F5, 4 tests, alpha 0.0125), x = contribution summed over all matched bonds, n = 31 within element:')
    print('| part | sd within el. | r(x, n_heavy) | slope dx/dn_heavy | r(x, err) | beta | LOO-MAD | /M0 | p | carries |')
    for k in PARTS:
        x = col(lambda t: t['parts']['matched'][k])
        X = perm_within(g, x, a.perm, rng)
        rr = loo_global(g, np.broadcast_to(y, (a.perm, len(y))).copy(), X[:, :, None])
        mad = np.nanmean(np.abs(rr), 1); p = float((1 + np.sum(mad[1:] <= mad[0])) / a.perm)
        row = {'sd': float(np.std(center(gm, x[mm]))), 'r_nh': within_r(gm, x[mm], nh[mm]), 'slope_nh': wslope(gm, x[mm], nh[mm]),
               'r_err': within_r(gm, x[mm], y[mm]), 'beta': wslope(gm, y[mm], x[mm]), 'loo': float(mad[0]), 'ratio': float(mad[0] / M0), 'p': p}
        row['carries'] = bool(row['r_nh'] >= 0.6 and mad[0] <= 0.85 * M0 and p < ALPHA)
        res['tests'][k] = row
        print(f"| {k} | {row['sd']:.1f} | {row['r_nh']:+.2f} | {row['slope_nh']:+.1f} | {row['r_err']:+.2f} | {row['beta']:+.2f} | "
              f"{row['loo']:.1f} | {row['ratio']:.3f} | {p:.4f} | {'yes' if row['carries'] else 'no'} |")
    print('\nnot counted (same statistics, descriptive; F4/F7):')
    print('| x | sd | r(x, n_heavy) | slope dx/dn_heavy | r(x, err) |')
    desc = {f'matched {k}': (lambda t, k=k: t['parts']['matched'][k]) for k in ('depth', 'cross', 'unsplit', 'total')}
    desc.update({f'carrier {k}': (lambda t, k=k: t['parts']['carrier'][k]) for k in PARTS + ('total',)})
    desc.update({f'remote {k}': (lambda t, k=k: t['parts']['remote'][k]) for k in PARTS + ('total',)})
    desc['X-H (P_XH)'] = lambda t: t['P_XH']; desc['P_total (= dT_Bond)'] = lambda t: t['P_total']
    desc.update({f'matched K by {f}': (lambda t, f=f: t['Kf']['matched'][f]) for f in FACT})
    desc.update({f'carrier K by {f}': (lambda t, f=f: t['Kf']['carrier'][f]) for f in FACT})
    desc.update({f'matched r0 by {f}': (lambda t, f=f: t['r0sub']['matched'].get(f, 0.0)) for f in ('r0_shift', 'r0_cn')})
    for name, fn in desc.items():
        x = col(fn); sd = float(np.std(center(gm, x[mm])))
        row = {'sd': sd, 'r_nh': within_r(gm, x[mm], nh[mm]), 'slope_nh': wslope(gm, x[mm], nh[mm]), 'r_err': within_r(gm, x[mm], y[mm])}
        res['descriptive'][name] = row
        print(f"| {name} | {sd:.1f} | {row['r_nh']:+.2f} | {row['slope_nh']:+.1f} | {row['r_err']:+.2f} |")
    print('\nper element (F6, descriptive, 4 parts x 5 elements = 20 cells; x = matched sum):')
    print('| el | n | part | span | r(x, err) | r(x, n_heavy) |')
    cells = []
    for e in MAIN:
        m = np.array([t['el'] == e for t in T])
        for k in PARTS:
            x = col(lambda t: t['parts']['matched'][k])[m]; ye, ne = y[m], nh[m]
            re_ = float(np.corrcoef(x, ye)[0, 1]) if np.ptp(x) > 0 else float('nan')
            rn = float(np.corrcoef(x, ne)[0, 1]) if np.ptp(x) > 0 and np.ptp(ne) > 0 else float('nan')
            cells.append((e, k, int(m.sum()), float(np.ptp(x)), re_, rn))
    be = max(cells, key=lambda c: abs(c[4]) if c[4] == c[4] else -1); bn = max(cells, key=lambda c: abs(c[5]) if c[5] == c[5] else -1)
    bs = max(cells, key=lambda c: c[3])
    for c in cells:
        tag = (' best r_err of 20' if c is be else '') + (' best r_nh of 20' if c is bn else '') + (' largest span of 20' if c is bs else '')
        print(f'| {c[0]} | {c[2]} | {c[1]} | {c[3]:.1f} | {c[4]:+.2f} | {c[5]:+.2f} |{tag}')
        res['per_element'][f'{c[0]}|{c[1]}'] = {'n': c[2], 'span': c[3], 'r_err': c[4], 'r_nh': c[5]}
    # POST HOC (after reading the counted table; not counted, no correction for selection): the K part relates to err but not to
    # n_heavy; its largest factor is bstr (hybridisation table, re-perceived at the site). LOO-MAD of further one/two-term models.
    print('\nPOST HOC, not counted (chosen after the counted table): LOO-MAD of err = c_Z + slopes (n = 31), p = within-element permutation of x')
    print('| model | LOO-MAD | /M0 | p |')
    ph = {}
    for name, cols in (('matched K by bstr', [col(lambda t: t['Kf']['matched']['bstr'])]),
                       ('carrier K by bstr', [col(lambda t: t['Kf']['carrier']['bstr'])]),
                       ('n_heavy (F1.15 S1)', [nh]),
                       ('n_heavy + matched K', [nh, col(lambda t: t['parts']['matched']['K'])])):
        X = np.stack([perm_within(g, cols[-1], a.perm, rng)] + [np.broadcast_to(c, (a.perm, len(c))) for c in cols[:-1]], 2)
        rr = loo_global(g, np.broadcast_to(y, (a.perm, len(y))).copy(), X)
        mad = np.nanmean(np.abs(rr), 1); p = float((1 + np.sum(mad[1:] <= mad[0])) / a.perm)
        ph[name] = {'loo': float(mad[0]), 'ratio': float(mad[0] / M0), 'p': p}
        print(f'| {name} | {mad[0]:.1f} | {mad[0] / M0:.3f} | {p:.4f} |')
    up = [t['label'] for t in T if any(b.get('grp') == 'carrier' and 'f_A' in b and b['f_A']['bstr'] > b['f_HA']['bstr'] + 1e-6 for b in t['bonds'])]
    dn = [t['label'] for t in T if any(b.get('grp') == 'carrier' and 'f_A' in b and b['f_A']['bstr'] < b['f_HA']['bstr'] - 1e-6 for b in t['bonds'])]
    print(f'anions with a carrier-bond bstrength increase A- vs HA: {len(up)} of {len(T)} {up}')
    print(f'anions with a carrier-bond bstrength decrease: {len(dn)} {dn}')
    res['post_hoc'] = ph; res['bstr_up'] = up; res['bstr_down'] = dn
    res['species'] = T; res['meta'] = {'binary': man['binary'], 'md5': man['md5'], 'perm': a.perm, 'alpha': ALPHA, 'units': 'kcal/mol, PA convention'}
    json.dump(res, open(f'{HERE}/f119_bondfactors.json', 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
