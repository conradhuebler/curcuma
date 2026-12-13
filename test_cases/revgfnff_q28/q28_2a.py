#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, RWP-Q Q28 2a; AI-generated, measurement only).
"""2a of test_cases/revgfnff_q28/PREREG.md: recompute the OLD arm of Q27 M2/M3 (plain b2, stage-1b diabats r023 A/B, coded EVB)
with -gfnff.rev_well_tail_match_skip_h false given explicitly, fresh cache, and compare every value with the Q27 OLD cache.
Arguments, structures and evaluation are those of q27_m2.py (imported; its run() is reused with the run directory redirected)."""
import json, os, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
Q27 = os.path.normpath(f'{HERE}/../revgfnff_q27')
sys.path.insert(0, Q27)
import q27_m2 as Q  # noqa: E402

OLD = ['-gfnff.rev_well_tail_match_skip_h', 'false']
assert Q.ARMS['OLD'] == OLD
Q.ARMS = {'OLD': OLD}
os.makedirs(f'{HERE}/runs_2a', exist_ok=True)
_mk = tempfile.mkdtemp
Q.tempfile.mkdtemp = lambda prefix='m2_', dir=None: _mk(prefix='q28_2a_', dir=f'{HERE}/runs_2a')   # redirect run directories


def main():
    cpath = f'{HERE}/q28_2a_cache.json'
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    b2names = sorted(k.split('|', 1)[1] for k in Q.M.R if k.startswith('b2|'))
    names = Q.V.names()
    jobs = [('OLD', 'b2', n) for n in b2names] + [('OLD', k, n) for n in names for k in ('r023_A', 'r023_B', 'evb')]
    todo = [j for j in jobs if '|'.join(j) not in cache]
    print(f'binary {Q.BIN}; {len(jobs)} jobs, {len(todo)} to run', flush=True)
    with ThreadPoolExecutor(8) as ex:
        for key, r in ex.map(Q.run, todo):
            cache[key] = r
    json.dump(cache, open(cpath, 'w'))
    old = json.load(open(f'{Q27}/q27_m2_cache.json'))
    keys = ['|'.join(j) for j in jobs]
    failed = [k for k in keys if cache[k]['E'] is None]
    diff = [(k, f, cache[k].get(f), old[k].get(f)) for k in keys for f in set(cache[k]) | set(old[k]) if f != 'tail' and cache[k].get(f) != old[k].get(f)]
    print(f'failed {len(failed)}; values compared {sum(len(cache[k]) for k in keys)}; differing from Q27 OLD cache: {len(diff)}')
    for d in diff[:10]:
        print('   ', d)
    T = Q.table(cache, 'OLD', 'r023')
    ev = Q.evb_report(cache, 'OLD', T)
    I, b = np.array(ev['I']), np.array(ev['bind'])
    print(f'RESULT 2a: I MAD {np.mean(np.abs(I)):.4f} (n = {len(I)}), fwd MAD {np.mean(np.abs(ev["fw"])):.4f}, rev MAD {np.mean(np.abs(ev["rv"])):.4f}, '
          f'complex binding MAD {np.mean(np.abs(b)):.4f} (n = {len(b)}); bitwise identical to Q27: {len(diff) == 0 and not failed}')
    json.dump({'n_jobs': len(jobs), 'failed': failed, 'n_diff': len(diff), 'I': ev['I'], 'fw': ev['fw'], 'rv': ev['rv'], 'bind': ev['bind'],
               'sym': ev['sym']}, open(f'{HERE}/q28_2a_summary.json', 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
