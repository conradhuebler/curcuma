#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q16 way 1, step 1; AI-generated, machine-run only, not reviewed).
"""Q16 way 1, step 1: energy-term decomposition of the Q15 rigid-stretch curves (static topology, one fresh -sp per frame).
For every species of ../revgfnff_q15/frames and every arm below: the verbosity-2 decomposition rows (Bond, Angle, ..., OverCoord)
and the CURCUMA_WELLDUMP line of the stretched bond (r, r0, fc, alpha, form, well, w, E) per frame.
Arms: gfnff, b2 (revgfnff default), b1s, b0, and b2 with one preset or rev rule taken back at a time.
usage: python3 q16_terms.py BIN [--arms a,b] [--jobs 8] [--out q16_terms.json]    (runs in runs_terms/, not for commit)"""
import argparse, json, os, re, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FR = os.path.join(HERE, '..', 'revgfnff_q15', 'frames')
R = ['-method', 'revgfnff']
ARMS = {
    'gfnff': ['-method', 'gfnff'],
    'b2': R, 'b1s': R + ['-gfnff.rev_preset', 'b1s'], 'b0': R + ['-gfnff.rev_preset', 'b0'],
    'b2_gauss': R + ['-gfnff.rev_well_form', 'gauss'], 'b2_mg3': R + ['-gfnff.rev_well_form', 'mg3'],
    'b2_sigmapi': R + ['-gfnff.rev_well_form', 'sigmapi'],
    'b2_pi040': R + ['-gfnff.rev_well_strength_pi', '0.40'], 'b2_ring4_0': R + ['-gfnff.rev_well_strength_ring4', '0'],
    'b2_ionic0': R + ['-gfnff.rev_well_strength_ionic', '0'],
    'b2_noshare': R + ['-gfnff.rev_valence_share', 'false'], 'b2_noover': R + ['-gfnff.rev_over_coord', 'false'],
    'b2_norepbl': R + ['-gfnff.rev_blend_repulsion', 'false'], 'b2_nobw': R + ['-gfnff.rev_bond_weight', 'false'],
    'b2_notw': R + ['-gfnff.rev_term_weights', 'false'],
    'b2_k2off': R + ['-gfnff.rev_share_halogen_donor', 'false', '-gfnff.rev_over_exclude_halogen_pairs', 'false'],
    'b2_pteoff': R + ['-gfnff.rev_share_h_first', 'false', '-gfnff.rev_share_halonium_rule', 'false', '-gfnff.rev_x_bridge_share', 'false'],
    'b2_softoff': R + ['-gfnff.rev_frag_soft_charge', 'false'],
    'b2_hbqoff': R + ['-gfnff.hb_qassist', 'off', '-gfnff.hb_coop_term', 'off'],
}
ROW = re.compile(r'\[RESULT\]\s+(Bond|Angle|Dihedral|Inversion|sTors|Dispersion|Repulsion \(bonded\)|Repulsion \(nonbond\)|Coulomb|H-bonds|X-bonds|'
                 r'ATM \(3-body\)|BATM|OverCoord|Total)\s+([-+]\d+\.\d+)')
WD = re.compile(r'WELLDUMP (\d+)-(\d+) r=(\S+) r0=(\S+) fc=(\S+) alpha=(\S+) form=(\d+) well=(\S+) w=(\S+) E=(\S+)')
ANSI = re.compile(r'\x1b\[[0-9;]*m')


def split_frames(sp, d):
    L = open(f'{FR}/{sp}.xyz').read().split('\n'); n = int(L[0]); out = []
    for k in range(15):
        p = f'{d}/f{k:02d}.xyz'; open(p, 'w').write('\n'.join(L[k * (n + 2):(k + 1) * (n + 2)]) + '\n'); out.append(p)
    return out


def run(binary, arm, sp, meta):
    d = tempfile.mkdtemp(prefix=f'{sp}_{arm}_', dir=f'{HERE}/runs_terms')
    i, j = meta['i'] + 1, meta['j'] + 1; res = []
    env = dict(os.environ, CURCUMA_WELLDUMP='1')
    for k, p in enumerate(split_frames(sp, d)):
        cmd = [binary, '-sp', os.path.basename(p), *ARMS[arm], '-charge', str(meta['charge']), '-no_bmt', '-threads', '1',
               '-verbosity', '2', '-gfnff.cache_topology', 'false']
        q = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600, env=env)
        t = ANSI.sub('', q.stdout + q.stderr)
        if k == 0: open(f'{d}/run0.log', 'w').write(' '.join(cmd) + '\n' + t)
        rows = {}
        idx = t.rfind('Energy Decomposition')
        for m in ROW.finditer(t[idx:]): rows.setdefault(m.group(1), float(m.group(2)))
        wells = []
        for m in WD.finditer(t):
            a, b = int(m.group(1)), int(m.group(2))
            wells.append({'a': a, 'b': b, 'r': float(m.group(3)), 'r0': float(m.group(4)), 'fc': float(m.group(5)), 'alpha': float(m.group(6)),
                          'form': int(m.group(7)), 'well': float(m.group(8)), 'w': float(m.group(9)), 'E': float(m.group(10))})
        # the last evaluation of the run is the one whose decomposition is printed: keep the last block of WELLDUMP lines
        nb = len({(w['a'], w['b']) for w in wells}); wells = wells[-nb:] if nb else []
        st = [w for w in wells if {w['a'], w['b']} == {i, j}]
        res.append({'rc': q.returncode, 'rows': rows, 'stretched': st[0] if st else None,
                    'bond_other': sum(w['E'] for w in wells if {w['a'], w['b']} != {i, j}), 'bond_well_sum': sum(w['E'] for w in wells)})
    return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--arms', default=','.join(ARMS)); ap.add_argument('--jobs', type=int, default=8)
    ap.add_argument('--out', default='q16_terms.json'); a = ap.parse_args()
    b = os.path.abspath(a.curcuma); os.makedirs(f'{HERE}/runs_terms', exist_ok=True)
    meta = json.load(open(f'{FR}/meta.json'))['species']
    tasks = [(arm, sp) for sp in meta for arm in a.arms.split(',')]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda t: run(b, t[0], t[1], meta[t[1]]), tasks))
    old = json.load(open(f'{HERE}/{a.out}')) if os.path.exists(f'{HERE}/{a.out}') else {}
    old['binary'] = b
    for (arm, sp), r in zip(tasks, res):
        old.setdefault(sp, {})[arm] = r
        bad = [k for k, x in enumerate(r) if x['rc'] != 0 or 'Total' not in x['rows']]
        if bad: print('FAILED', sp, arm, bad)
    json.dump(old, open(f'{HERE}/{a.out}', 'w'))
    print(f'{len(tasks)} arm x species, done')


if __name__ == '__main__':
    main()
