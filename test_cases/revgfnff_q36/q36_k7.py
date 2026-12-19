#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q36; AI-generated, not for commit). Bitwise gate of the onium-mode cleanup: the 975
# structures of the Q35 K7 set (f120_run.structures()) x REF (curcuma_ref_d5cb30cf, the Q35 binary) and NEW (release_m/curcuma)
# for the kept modes default, off, false, any_neutral, any_q; md5 of -dump_gradient (energy and gradient). Q35 K7 mechanism.
import hashlib, json, os, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.abspath(os.path.dirname(__file__)); ROOT = os.path.abspath(HERE + '/../..')
REF = ROOT + '/test_cases/revgfnff_q35/curcuma_ref_d5cb30cf'
NEW = os.environ.get('Q36_NEW', ROOT + '/release_m/curcuma')
sys.path.insert(0, ROOT + '/test_cases/revgfnff_q2b_evb')
import f120_run as F


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


CI = '-gfnff.rev_share_onium_counterion'; rv = ['-method', 'revgfnff']
MODES = {'default': rv, 'off': rv + [CI, 'off'], 'false': rv + [CI, 'false'], 'any_neutral': rv + [CI, 'any_neutral'],
         'any_q': rv + [CI, 'any_q']}
st = F.structures()
tmp = HERE + '/runs_bw'; os.makedirs(tmp, exist_ok=True)
jobs = [(s, b, m) for s in st for b in ('ref', 'new') for m in MODES]
with ThreadPoolExecutor(8) as ex:
    res = list(ex.map(lambda j: (j[0][0], j[1], j[2], F.run_one(REF if j[1] == 'ref' else NEW, MODES[j[2]], j[0][1], j[0][2],
                                                                   j[0][3], tmp)), jobs))
by = {}
for sid, b, m, r in res: by.setdefault(sid, {})[(b, m)] = r['md5']
print(f'REF {REF} md5 {md5(REF)}; NEW {NEW} md5 {md5(NEW)}; structures {len(by)}')
out = {'n': len(by), 'ref_md5': md5(REF), 'new_md5': md5(NEW)}
for m in MODES:
    miss = sum(1 for v in by.values() if v[('ref', m)] is None or v[('new', m)] is None)
    d = sorted(k for k, v in by.items() if v[('ref', m)] != v[('new', m)])
    out[m] = {'missing': miss, 'diff': d}
    print(f'{m:12s}: REF vs NEW {len(by)} structures x 2 single points, {len(d)} differences, {miss} missing {d[:6]}')
for m in ('any_neutral', 'any_q'):
    d = sorted(k for k, v in by.items() if v[('new', m)] != v[('new', 'default')])
    print(f'information: NEW {m} != NEW default in {len(d)} of {len(by)}')
json.dump(out, open(HERE + '/q36_k7.json', 'w'), indent=1)
