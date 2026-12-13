#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q29). Runner only: -sp -verbosity 2 for the 54 hold-out pairs and the 64 training pairs, two arms.
# Reads geometries from _q0_orca jobs (r2SCAN-3c); see PREREG.md D6. usage: python3 run_terms.py [--workers 4]
import os, json, subprocess, shutil, argparse
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); Q = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca/jobs'
EV = os.path.abspath(f'{HERE}/../revgfnff_q2b_evb'); BIN = os.path.abspath(f'{HERE}/../../release_m/curcuma')
ARMS = {'def': [], 'v1a': ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']}
def structs():
    S = {}
    for s in json.load(open(f'{EV}/f14_species_table.json'))['species']:
        S[s['ion_job']] = s['charge']; S.setdefault(s['neutral_job'], 0)
    tr = set(S)
    for f in ('f115_holdout_eval', 'f117_holdout2_eval', 'f124_holdout3_eval'):
        for s in json.load(open(f'{EV}/{f}.json'))['species']:
            S[s['job_A']] = -1; S[s['job_HA']] = 0
    return S, tr
def job(t):
    arm, jid, ch = t; d = f'{HERE}/runs_{arm}/{jid}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(d); g = json.load(open(f'{Q}/{jid}/result.json'))['geometry']
    open(f'{d}/s.xyz', 'w').write(f'{len(g)}\n\n' + ''.join(f'{a} {x:.10f} {y:.10f} {z:.10f}\n' for a, x, y, z in g))
    with open(f'{d}/out.log', 'w') as fo:
        p = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', *ARMS[arm], '-charge', str(ch), '-no_bmt', '-threads', '1', '-verbosity', '2',
                            '-gfnff.cache_topology', 'false'], cwd=d, stdout=fo, stderr=subprocess.STDOUT, timeout=900)
    return f'{arm}/{jid}', p.returncode
if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=4); a = ap.parse_args()
    S, tr = structs(); T = [(arm, j, c) for arm in ARMS for j, c in sorted(S.items())]
    md5 = subprocess.run(['md5sum', BIN], capture_output=True, text=True).stdout.split()[0]
    with ThreadPoolExecutor(a.workers) as ex: rc = dict(ex.map(job, T))
    json.dump({'binary': BIN, 'md5': md5, 'n_runs': len(T), 'n_structures': len(S), 'charges': S, 'train_jobs': sorted(tr), 'rc': rc}, open(f'{HERE}/manifest.json', 'w'), indent=1)
    print(len(T), 'runs', len(S), 'structures', md5, 'nonzero rc', [k for k, v in rc.items() if v])
