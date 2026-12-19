#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q46; AI-generated, machine-run only, not reviewed).
"""Q46 K1: bitwise gate of the merge of origin/feature/gfnff-large-systems into revgfnff.

975 structures of test_cases/revgfnff_q2b_evb/f120_run.structures() x arms {revgfnff (preset b2), gfnff}, one -sp each
(f120_run.run_one: -threads 1, -verbosity 0, -no_bmt, -gfnff.cache_topology false, -dump_gradient; md5 of the dump).
REF and NEW binaries are compared per structure and arm; for a differing run |dE| and max |dg| are reported.
The structure list lives in the revgfnff main checkout (untracked campaign data), passed with --root.
usage: python3 q46_k1_bitwise.py --ref REF --new NEW --root /path/to/revgfnff/curcuma [--jobs 8] [--out FILE.json]
"""
import argparse, json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor


def run(binary, args, xyz, q, u, tmp):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        shutil.copy(xyz, f'{d}/s.xyz')
        cmd = [binary, '-sp', 's.xyz', *args, '-charge', str(q), '-spin', str(u), '-verbosity', '0', '-no_bmt',
               '-threads', '1', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=1800)
        if not os.path.exists(f'{d}/g.txt'):
            return {'rc': p.returncode, 'txt': None}
        return {'rc': p.returncode, 'txt': open(f'{d}/g.txt').read()}
    except subprocess.TimeoutExpired:
        return {'rc': 'timeout', 'txt': None}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def parse(txt):
    m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt)
    g = []
    for l in txt.splitlines():
        if l.startswith('#') or not l.strip():
            continue
        try:
            g += [float(x) for x in l.split()[-3:]]
        except ValueError:
            pass
    return (float(m.group(1)) if m else None), g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True); ap.add_argument('--new', required=True); ap.add_argument('--root', required=True)
    ap.add_argument('--jobs', type=int, default=8); ap.add_argument('--out', default='q46_k1.json')
    a = ap.parse_args()
    sys.path.insert(0, os.path.join(a.root, 'test_cases', 'revgfnff_q2b_evb'))
    import f120_run as F  # noqa: E402
    st = F.structures()
    arms = {'revgfnff': ['-method', 'revgfnff'], 'gfnff': ['-method', 'gfnff']}
    tmp = tempfile.mkdtemp(prefix='q46k1_')
    jobs = [(s, arm, which) for s in st for arm in arms for which in ('ref', 'new')]
    bins = {'ref': os.path.abspath(a.ref), 'new': os.path.abspath(a.new)}
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: run(bins[j[2]], arms[j[1]], j[0][1], j[0][2], j[0][3], tmp), jobs))
    by = {}
    for (s, arm, which), r in zip(jobs, res):
        by.setdefault((s[0], arm), {})[which] = r
    out = {'n_structures': len(st), 'arms': {}}
    for arm in arms:
        eq, diff, fail = 0, [], []
        for (sid, ar), v in by.items():
            if ar != arm:
                continue
            r, n = v['ref'], v['new']
            if r['txt'] is None or n['txt'] is None:
                fail.append({'id': sid, 'rc_ref': r['rc'], 'rc_new': n['rc']}); continue
            if r['txt'] == n['txt']:
                eq += 1; continue
            er, gr = parse(r['txt']); en, gn = parse(n['txt'])
            dg = max((abs(x - y) for x, y in zip(gr, gn)), default=float('nan')) if len(gr) == len(gn) else float('nan')
            diff.append({'id': sid, 'dE_Eh': (en - er) if er is not None and en is not None else None, 'max_dg': dg})
        out['arms'][arm] = {'equal': eq, 'differ': sorted(diff, key=lambda d: -abs(d['dE_Eh'] or 0)), 'failed': fail}
        print(f'{arm}: equal {eq}, differ {len(diff)}, failed {len(fail)}')
    json.dump(out, open(a.out, 'w'), indent=1)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    main()
