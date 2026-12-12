#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 2026, RWP-Q Q17 criterion K6, copy of ../revgfnff_q16/q16_bitwise.py; AI-generated, machine-tested only).
"""Q17 md5 gate of rev_well_tail_match_skip_h (switch off = HEAD ae05139d), the Q16 gate with JC := skip_h false and one more G1 pair
REF + X == NEW + X + JC (the Q16 switch unchanged). Q16 text follows:
 JC below = '-gfnff.rev_well_tail_match false' (switch off, explicit);
BK = rev_anion_bond_factor N:1.2896,P:1.2896 without rev_anion_hyb_protonated (must have no effect); extra G1 arms: REF + V1a == NEW + V1a +
rev_anion_bond_factor N:1.0,P:1.0 (end point = V1a) and REF + V1a + rev_anion_hyb_bond_keep == NEW + the same (Q15 switch unchanged).
REF = HEAD df1afa39 built unchanged in a worktree, NEW = this change.
Gates as in Q14 (text below), G1 with the extra arm NEW + BK == REF; the last G3 block compares B0 + V1a with and without JC.

G1  975 structures (f120_run.structures(), -sp, md5 of -dump_gradient): REF == NEW (absent) == NEW + JC;
    REF + rev_anion_hyb_protonated == NEW + rev_anion_hyb_protonated; REF + V1a == NEW + V1a + JC (static: JC never acts)
G2  5 structures x 3 modes (q12_bitwise.STR5 x MODES = 15 single points): REF == NEW == NEW + JC; REF + V1a == NEW + V1a + JC
G3  react MD 20 / 250 fs (q12_bitwise protocol) on 2 structures: REF == NEW == NEW + JC; REF + protonated == NEW + protonated;
    plus amide-water30 (q -1, rule fires, ensemble active) 20 / 250 fs: REF + B0 + V1a == NEW + B0 + V1a == NEW + B0 + V1a + JC
usage: systemd-run --user --scope -p MemoryMax=16G python3 q16_bitwise.py --ref REF --new NEW [--jobs 6] [--out DIR]
"""
import argparse, os, shutil, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q15')); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q12')); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q14')); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13'))
import q12_bitwise as Q  # noqa: E402
from q13_md import B0, V1A  # noqa: E402

F = Q.F
JC = ['-gfnff.rev_well_tail_match_skip_h', 'false']   # Q17 switch, explicitly off
X = ['-gfnff.rev_well_tail_match', 'true']
BK = ['-gfnff.rev_anion_bond_factor', 'N:1.2896,P:1.2896']    # way 2 without rev_anion_hyb_protonated
Y1 = ['-gfnff.rev_anion_bond_factor', 'N:1.0,P:1.0']
KEEP = ['-gfnff.rev_anion_hyb_bond_keep', 'true']
PR = ['-gfnff.rev_anion_hyb_protonated', 'true']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True); ap.add_argument('--new', required=True)
    ap.add_argument('--jobs', type=int, default=6); ap.add_argument('--out', default=f'{HERE}/runs_bitwise')
    ap.add_argument('--skip-g1', action='store_true')
    a = ap.parse_args()
    ref, new = os.path.abspath(a.ref), os.path.abspath(a.new)
    os.makedirs(a.out, exist_ok=True)
    tmp = tempfile.mkdtemp(dir=a.out, prefix='_tmp')
    ok = True
    if not a.skip_g1:
        st = F.structures()
        rv = ['-method', 'revgfnff']
        arms = [('ref', ref, rv), ('new', new, rv), ('jc', new, rv + JC), ('ref_pr', ref, rv + PR), ('new_pr', new, rv + PR),
                ('ref_v1a', ref, rv + V1A), ('new_v1a_jc', new, rv + V1A + JC), ('bk', new, rv + BK), ('new_v1a_y1', new, rv + V1A + Y1),
                ('ref_keep', ref, rv + V1A + KEEP), ('new_keep', new, rv + V1A + KEEP), ('ref_x', ref, rv + X), ('new_x_jc', new, rv + X + JC)]
        jobs = [(s, arm, b, args) for s in st for arm, b, args in arms]
        with ThreadPoolExecutor(a.jobs) as ex:
            res = list(ex.map(lambda j: (j[0][0], j[1], F.run_one(j[2], j[3], j[0][1], j[0][2], j[0][3], tmp)['md5']), jobs))
        by = {}
        for sid, arm, h in res:
            by.setdefault(sid, {})[arm] = h
        bad = [k for k, v in by.items() if not (v['ref'] is not None and v['ref'] == v['new'] == v['jc'] == v['bk'])]
        badp = [k for k, v in by.items() if not (v['ref_pr'] is not None and v['ref_pr'] == v['new_pr'])]
        badv = [k for k, v in by.items() if not (v['ref_v1a'] is not None and v['ref_v1a'] == v['new_v1a_jc'] == v['new_v1a_y1'])]
        badk = [k for k, v in by.items() if not (v['ref_keep'] is not None and v['ref_keep'] == v['new_keep'])]
        badx = [k for k, v in by.items() if not (v['ref_x'] is not None and v['ref_x'] == v['new_x_jc'])]
        nch = sum(1 for v in by.values() if v['ref_v1a'] != v['ref'])
        print(f'G1: {len(by)} structures; off: ref == new == new+JC == new+BK {len(by) - len(bad)} (different/failed {len(bad)} {bad[:5]}); '
              f'protonated ref == new {len(by) - len(badp)} ({badp[:5]}); V1a ref == new+JC == new+Y(1,1) {len(by) - len(badv)} ({badv[:5]}); '
              f'V1a+bond_keep ref == new {len(by) - len(badk)} ({badk[:5]}); '
              f'X ref == new+JC {len(by) - len(badx)} ({badx[:5]}); V1a differs from off in {nch} (information)')
        ok &= not bad and not badp and not badv and not badk and not badx
    b2 = []
    for x, q in Q.STR5:
        for m, args in Q.MODES.items():
            h = [F.run_one(b, ar, f'{Q.S}/{x}', q, 1, tmp)['md5'] for b, ar in ((ref, args), (new, args), (new, args + JC))]
            v = [F.run_one(b, ar, f'{Q.S}/{x}', q, 1, tmp)['md5'] for b, ar in ((ref, args + V1A), (new, args + V1A + JC))]
            e1 = h[0] is not None and h[0] == h[1] == h[2]; e2 = v[0] is not None and v[0] == v[1]
            print(f'G2: {x} {m}: off {"equal" if e1 else "DIFF"}; V1a {"equal" if e2 else "DIFF"}')
            if not e1: b2.append((x, m, 'off'))
            if not e2: b2.append((x, m, 'V1a'))
    print(f'G2: 15 x 2 comparisons, different: {b2}')
    ok &= not b2
    b3 = []
    for x, q in Q.STR5[:2]:
        for t in (20, 250):
            h = [Q.md_hash(b, f'{Q.S}/{x}', q, t, e, tmp) for b, e in ((ref, []), (new, []), (new, JC))]
            p = [Q.md_hash(b, f'{Q.S}/{x}', q, t, PR, tmp) for b in (ref, new)]
            print(f'G3: {x} {t} fs: off {h[0][:10]} {h[1][:10]} {h[2][:10]}; protonated {p[0][:10]} {p[1][:10]}')
            if not (h[0] == h[1] == h[2] and not h[0].startswith('FAIL')): b3.append((x, t, 'off'))
            if not (p[0] == p[1] and not p[0].startswith('FAIL')): b3.append((x, t, 'pr'))
    for t in (20, 250):
        x = 'amide-water30.xyz'
        h = [Q.md_hash(b, f'{Q.S}/{x}', -1, t, e, tmp) for b, e in ((ref, B0 + V1A), (new, B0 + V1A), (new, B0 + V1A + JC))]
        print(f'G3: {x} {t} fs B0+V1a: ref {h[0][:10]} new {h[1][:10]} new+JC {h[2][:10]}')
        if not (h[0] == h[1] == h[2] and not h[0].startswith('FAIL')): b3.append((x, t, 'B0V1a'))
    for t in (20, 250):
        x = 'methylamide-water25.xyz'   # Q14: the CH3NH- system, switch absent == false (B0 + V1a)
        h = [Q.md_hash(b, f'{Q.S}/{x}', -1, t, e, tmp) for b, e in ((ref, B0 + V1A), (new, B0 + V1A),
                                                                    (new, B0 + V1A + JC))]
        print(f'G3: {x} {t} fs B0+V1a: ref {h[0][:10]} new {h[1][:10]} new+JC {h[2][:10]}')
        if not (h[0] == h[1] == h[2] and not h[0].startswith('FAIL')): b3.append((x, t, 'mamide'))
    print(f'G3: different: {b3}')
    ok &= not b3
    shutil.rmtree(tmp, ignore_errors=True)
    print('ALL EQUAL' if ok else 'DIFFERENCES FOUND')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
