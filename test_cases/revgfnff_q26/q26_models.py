#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q26; AI-generated, machine-run only, not reviewed).
"""Q26 model arms A (B0) and B (V1a) on the 66 cluster frames: -sp, fresh topology, flags of q25_scan.py. Writes q26_models.json. usage: q26_models.py BIN [--jobs 7]"""
import argparse, glob, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q25'))
import q25_scan as S  # noqa: E402


def one(b, xyz, arm):
    t = os.path.basename(xyz)[:-4]; wd = f'{HERE}/runs_models/{t}_{arm}'; os.makedirs(wd, exist_ok=True)
    if not os.path.exists(f'{wd}/out.log'):
        with open(f'{wd}/out.log', 'w') as lf:
            subprocess.run([b, '-sp', xyz, *S.FLAGS, *S.ARMS[arm]], cwd=wd, stdout=lf, stderr=subprocess.STDOUT)
    d = S.parse(f'{wd}/out.log'); d.update(id=t, arm=arm); return d


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--jobs', type=int, default=7); a = ap.parse_args()
    b = os.path.abspath(a.curcuma); files = sorted(glob.glob(f'{HERE}/frames/c*_r*.xyz'))
    with ThreadPoolExecutor(a.jobs) as ex: rows = list(ex.map(lambda t: one(b, *t), [(f, arm) for f in files for arm in ('A', 'B')]))
    json.dump(rows, open(f'{HERE}/q26_models.json', 'w'), indent=1)
    print(len(rows), 'points', sum(r['FINAL'] is None for r in rows), 'without energy')
