#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 2026, RWP-Q Q23, mechanism of ../revgfnff_q17/q17_bitwise.py; AI-generated, machine-tested only).
"""Q23 md5 gate of the preset change b2 := b2 + rev_well_tail_match_skip_h true.
REF = the binary of HEAD e76a7dc0 (source identical to the Q17 build 796ddf66), NEW = this change.
JC = '-gfnff.rev_well_tail_match_skip_h false' (old b2), XH = '... true' (Q17 switch explicit).

G1  975 structures (f120_run.structures(), -sp, md5 of -dump_gradient):
    b0:  REF == NEW (rev_preset b0);  b1s: REF == NEW (rev_preset b1s);
    old b2: REF (default) == NEW + JC;  new b2: REF + XH == NEW (default) == NEW + rev_preset b2 (explicit);
    information: number of structures where NEW (default) != REF (default)
G2  5 structures x modes b2, b2_react, b1s, b0, gfnff (15 + 10 single points): b2 modes REF == NEW + JC and REF + XH == NEW;
    b1s/b0/gfnff REF == NEW
G3  react MD 20 / 250 fs (q12_bitwise protocol, -method revgfnff = preset b2) on 2 structures: REF == NEW + JC, REF + XH == NEW;
    amide-water30 and methylamide-water25 (q -1) B0 + V1a: REF == NEW + JC, REF + XH == NEW
usage: python3 q23_bitwise.py --ref REF --new NEW [--jobs 8] [--out DIR]
"""
import argparse, os, shutil, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q12')); sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13'))
import q12_bitwise as Q  # noqa: E402
from q13_md import B0, V1A  # noqa: E402

F = Q.F
JC = ['-gfnff.rev_well_tail_match_skip_h', 'false']
XH = ['-gfnff.rev_well_tail_match_skip_h', 'true']
P0 = ['-gfnff.rev_preset', 'b0']
P1 = ['-gfnff.rev_preset', 'b1s']
P2 = ['-gfnff.rev_preset', 'b2']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True); ap.add_argument('--new', required=True)
    ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--out', default=f'{HERE}/runs_bitwise')
    ap.add_argument('--skip-g1', action='store_true')
    a = ap.parse_args()
    ref, new = os.path.abspath(a.ref), os.path.abspath(a.new)
    os.makedirs(a.out, exist_ok=True)
    tmp = tempfile.mkdtemp(dir=a.out, prefix='_tmp')
    ok = True
    if not a.skip_g1:
        st = F.structures()
        rv = ['-method', 'revgfnff']
        arms = [('ref_b0', ref, rv + P0), ('new_b0', new, rv + P0), ('ref_b1s', ref, rv + P1), ('new_b1s', new, rv + P1),
                ('ref', ref, rv), ('new_jc', new, rv + JC), ('ref_xh', ref, rv + XH), ('new', new, rv), ('new_p2', new, rv + P2)]
        jobs = [(s, arm, b, args) for s in st for arm, b, args in arms]
        with ThreadPoolExecutor(a.jobs) as ex:
            res = list(ex.map(lambda j: (j[0][0], j[1], F.run_one(j[2], j[3], j[0][1], j[0][2], j[0][3], tmp)['md5']), jobs))
        by = {}
        for sid, arm, h in res:
            by.setdefault(sid, {})[arm] = h
        def bad(p, q, r=None):
            return [k for k, v in by.items() if not (v[p] is not None and v[p] == v[q] and (r is None or v[q] == v[r]))]
        b0, b1, bo, bn = bad('ref_b0', 'new_b0'), bad('ref_b1s', 'new_b1s'), bad('ref', 'new_jc'), bad('ref_xh', 'new', 'new_p2')
        changed = sorted(k for k, v in by.items() if v['new'] != v['ref'])
        n = len(by)
        print(f'G1: {n} structures; b0 ref == new {n - len(b0)} ({b0[:5]}); b1s ref == new {n - len(b1)} ({b1[:5]}); '
              f'old b2 ref == new+JC {n - len(bo)} ({bo[:5]}); new b2 ref+XH == new == new+preset b2 {n - len(bn)} ({bn[:5]})')
        print(f'G1: new b2 differs from old b2 in {len(changed)} of {n} (information): {changed}')
        ok &= not b0 and not b1 and not bo and not bn
    b2 = []
    modes = dict(Q.MODES)
    modes['b1s'] = ['-method', 'revgfnff'] + P1
    modes['b0'] = ['-method', 'revgfnff'] + P0
    for x, q in Q.STR5:
        for m, args in modes.items():
            if m.startswith('b2'):
                h = [F.run_one(b, ar, f'{Q.S}/{x}', q, 1, tmp)['md5'] for b, ar in ((ref, args), (new, args + JC))]
                v = [F.run_one(b, ar, f'{Q.S}/{x}', q, 1, tmp)['md5'] for b, ar in ((ref, args + XH), (new, args))]
                e1 = h[0] is not None and h[0] == h[1]; e2 = v[0] is not None and v[0] == v[1]
                print(f'G2: {x} {m}: ref == new+JC {"equal" if e1 else "DIFF"}; ref+XH == new {"equal" if e2 else "DIFF"}; '
                      f'old vs new b2 {"same" if h[0] == v[1] else "changed"}')
                if not e1: b2.append((x, m, 'jc'))
                if not e2: b2.append((x, m, 'xh'))
            else:
                h = [F.run_one(b, args, f'{Q.S}/{x}', q, 1, tmp)['md5'] for b in (ref, new)]
                e1 = h[0] is not None and h[0] == h[1]
                print(f'G2: {x} {m}: ref == new {"equal" if e1 else "DIFF"}')
                if not e1: b2.append((x, m, 'eq'))
    print(f'G2: different: {b2}')
    ok &= not b2
    b3 = []
    cases = [(x, q, []) for x, q in Q.STR5[:2]] + [('amide-water30.xyz', -1, B0 + V1A), ('methylamide-water25.xyz', -1, B0 + V1A)]
    for x, q, e in cases:
        for t in (20, 250):
            h = [Q.md_hash(b, f'{Q.S}/{x}', q, t, ee, tmp) for b, ee in ((ref, e), (new, e + JC), (ref, e + XH), (new, e))]
            print(f'G3: {x} {t} fs{" B0+V1a" if e else ""}: ref {h[0][:10]} new+JC {h[1][:10]}; ref+XH {h[2][:10]} new {h[3][:10]}')
            if not (h[0] == h[1] and not h[0].startswith('FAIL')): b3.append((x, t, 'jc'))
            if not (h[2] == h[3] and not h[2].startswith('FAIL')): b3.append((x, t, 'xh'))
    print(f'G3: different: {b3}')
    ok &= not b3
    shutil.rmtree(tmp, ignore_errors=True)
    print('ALL EQUAL' if ok else 'DIFFERENCES FOUND')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
