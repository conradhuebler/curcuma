#!/usr/bin/env python3
# Claude Generated (Dec 2026, H1; AI-generated): census of the react-mode single points that the H1 fix changes.
# Same 975 structures and run() as q46_k1_bitwise.py, arms revgfnff + topology_mode react (R) and R + frag ensemble +
# proton assignment (RE, the scorecard's REACT flags). usage: k1_react.py REF NEW ROOT JOBS OUT.json
import json, os, shutil, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, f'{HERE}/../revgfnff_q46')
from q46_k1_bitwise import run, parse  # noqa: E402
ref, new, root, jobs_n, outfn = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
sys.path.insert(0, os.path.join(root, 'test_cases', 'revgfnff_q2b_evb'))
import f120_run as F  # noqa: E402
st = F.structures()
R = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react']
arms = {'R': R, 'RE': R + ['-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true']}
tmp = tempfile.mkdtemp(prefix='h1k1r_')
jobs = [(s, arm, w) for s in st for arm in arms for w in ('ref', 'new')]
bins = {'ref': ref, 'new': new}
with ThreadPoolExecutor(jobs_n) as ex:
    res = list(ex.map(lambda j: run(bins[j[2]], arms[j[1]], j[0][1], j[0][2], j[0][3], tmp), jobs))
by = {}
for (s, arm, w), r in zip(jobs, res):
    by.setdefault((s[0], arm), {})[w] = r
out = {}
for arm in arms:
    eq, diff, fail = 0, [], []
    for (sid, ar), v in by.items():
        if ar != arm: continue
        r, n = v['ref'], v['new']
        if r['txt'] is None or n['txt'] is None:
            fail.append({'id': sid, 'rc_ref': r['rc'], 'rc_new': n['rc']}); continue
        if r['txt'] == n['txt']:
            eq += 1; continue
        er, gr = parse(r['txt']); en, gn = parse(n['txt'])
        dg = max((abs(x - y) for x, y in zip(gr, gn)), default=float('nan')) if len(gr) == len(gn) else float('nan')
        diff.append({'id': sid, 'dE_Eh': (en - er) if er is not None and en is not None else None, 'max_dg': dg})
    diff.sort(key=lambda d: -abs(d['dE_Eh'] or 0))
    out[arm] = {'equal': eq, 'differ': diff, 'failed': fail}
    dEs = [abs(d['dE_Eh']) for d in diff if d['dE_Eh'] is not None]
    print(f'{arm}: equal {eq}, differ {len(diff)}, failed {len(fail)}; max |dE| {max(dEs) if dEs else 0:.2e} Eh; '
          f'top: ' + ', '.join(f"{d['id']} {d['dE_Eh']:+.2e}" for d in diff[:6]))
json.dump(out, open(outfn, 'w'), indent=1)
shutil.rmtree(tmp, ignore_errors=True)
