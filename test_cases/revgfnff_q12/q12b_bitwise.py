#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP8 Q12b; AI-generated, machine-tested only; the gates of q12_bitwise.py).
"""Skip-off md5 gate of react_contact_window_pair_skip: REF = the Q12 binary (fc0253e9), NEW = this change.

G1  975 structures (f120_run.structures(), -sp, md5 of -dump_gradient): REF == NEW (absent) == NEW with
    react_contact_window_pair true + skip F-H (static single points never enter the react scan)
G2  5 structures x 3 modes: REF == NEW (absent) == NEW (skip '' explicit); and REF pair true == NEW pair true (skip
    absent); NEW pair true + skip F-H printed as information
G3  react MD 20 / 250 fs (q12_bitwise protocol) on 2 structures: REF == NEW == NEW skip ''; REF pair true == NEW pair true
    == NEW pair true + skip ''; NEW pair true + skip F-H as information (the fluoride-water run has F-H pairs)
usage: systemd-run --user --scope -p MemoryMax=16G python3 q12b_bitwise.py --ref REF --new NEW [--jobs 6] [--out DIR]
"""
import argparse, os, shutil, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import q12_bitwise as Q  # noqa: E402

F = Q.F
PW = [Q.FLAG, 'true']
SK = '-gfnff.react_contact_window_pair_skip'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True); ap.add_argument('--new', required=True)
    ap.add_argument('--jobs', type=int, default=6); ap.add_argument('--out', default=f'{HERE}/bitwise_b')
    ap.add_argument('--skip-g1', action='store_true')
    a = ap.parse_args()
    ref, new = os.path.abspath(a.ref), os.path.abspath(a.new)
    os.makedirs(a.out, exist_ok=True)
    tmp = tempfile.mkdtemp(dir=a.out, prefix='_tmp')
    ok = True
    if not a.skip_g1:
        st = F.structures()
        rv = ['-method', 'revgfnff']
        arms = [('ref', ref, rv), ('new', new, rv), ('on', new, rv + PW + [SK, 'F-H'])]
        jobs = [(s, arm, b, args) for s in st for arm, b, args in arms]
        with ThreadPoolExecutor(a.jobs) as ex:
            res = list(ex.map(lambda j: (j[0][0], j[1], F.run_one(j[2], j[3], j[0][1], j[0][2], j[0][3], tmp)['md5']), jobs))
        by = {}
        for sid, arm, h in res:
            by.setdefault(sid, {})[arm] = h
        bad = [k for k, v in by.items() if not (v['ref'] is not None and v['ref'] == v['new'] == v['on'])]
        print(f'G1: {len(by)} structures, ref == new == on+skip: {len(by) - len(bad)}, different or failed: {len(bad)} {bad[:10]}')
        ok &= not bad
    n2 = 0; b2 = []
    for x, q in Q.STR5:
        for m, args in Q.MODES.items():
            h = [F.run_one(b, ar, f'{Q.S}/{x}', q, 1, tmp)['md5'] for b, ar in ((ref, args), (new, args), (new, args + [SK, '']))]
            p = [F.run_one(b, args + PW, f'{Q.S}/{x}', q, 1, tmp)['md5'] for b in (ref, new)]
            hs = F.run_one(new, args + PW + [SK, 'F-H'], f'{Q.S}/{x}', q, 1, tmp)['md5']
            print(f'G2: {x} {m}: off {"equal" if h[0] is not None and h[0] == h[1] == h[2] else "DIFF"}; pair true ref/new '
                  f'{"equal" if p[0] is not None and p[0] == p[1] else "DIFF"}; info skip F-H vs pair true: {"equal" if hs == p[1] else "differs"}')
            n2 += 2
            if not (h[0] is not None and h[0] == h[1] == h[2]):
                b2.append((x, m, 'off'))
            if not (p[0] is not None and p[0] == p[1]):
                b2.append((x, m, 'pair'))
    print(f'G2: {n2} comparisons, different: {b2}')
    ok &= not b2
    b3 = []
    for x, q in Q.STR5[:2]:
        for t in (20, 250):
            h = [Q.md_hash(b, f'{Q.S}/{x}', q, t, e, tmp) for b, e in ((ref, []), (new, []), (new, [SK, '']))]
            p = [Q.md_hash(b, f'{Q.S}/{x}', q, t, e, tmp) for b, e in ((ref, PW), (new, PW), (new, PW + [SK, '']))]
            hs = Q.md_hash(new, f'{Q.S}/{x}', q, t, PW + [SK, 'F-H'], tmp)
            print(f'G3: {x} {t} fs: off {h[0][:10]} {h[1][:10]} {h[2][:10]}; pair {p[0][:10]} {p[1][:10]} {p[2][:10]}; '
                  f'info skip F-H {hs[:10]} ({"= pair" if hs == p[1] else "differs from pair"}, {"= off" if hs == h[1] else "differs from off"})')
            for v in (h, p):
                if not (v[0] == v[1] == v[2] and not v[0].startswith('FAIL')):
                    b3.append((x, t))
    print(f'G3: different: {b3}')
    ok &= not b3
    shutil.rmtree(tmp, ignore_errors=True)
    print('ALL EQUAL' if ok else 'DIFFERENCES FOUND')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
