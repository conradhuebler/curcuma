#!/usr/bin/env python3
# Claude Generated (Dec 13, 2026, Q31 hold-out 4). Runner only (copy of revgfnff_q29/run_terms.py): -sp -verbosity 2 on the r2SCAN-3c geometries
# of the 38 pairs, arms def and v1a, release_m/curcuma (md5 af2ddea1), per PREREG section 4. Pair jobs come from _q0_orca/p14_species.json
# (re-optimisation jobs replace the saddle job there). usage: python3 run_model.py [--workers 2]   -> runs_def/, runs_v1a/ (not for commit), model_manifest.json
import os, json, subprocess, shutil, argparse, hashlib
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); Q = '/home/conrad/src/curcuma_branches/revgfnff/_q0_orca'
BIN = os.path.abspath(f'{HERE}/../../release_m/curcuma')
ARMS = {'def': [], 'v1a': ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']}
def job(t):
    arm, jid, ch = t; d = f'{HERE}/runs_{arm}/{jid}'
    if os.path.exists(d): shutil.rmtree(d)
    os.makedirs(d); g = json.load(open(f'{Q}/jobs/{jid}/result.json'))['geometry']
    open(f'{d}/s.xyz', 'w').write(f'{len(g)}\n\n' + ''.join(f'{a} {x:.10f} {y:.10f} {z:.10f}\n' for a, x, y, z in g))
    with open(f'{d}/out.log', 'w') as fo:
        p = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', *ARMS[arm], '-charge', str(ch), '-no_bmt', '-threads', '1', '-verbosity', '2',
                            '-gfnff.cache_topology', 'false'], cwd=d, stdout=fo, stderr=subprocess.STDOUT, timeout=900)
    return f'{arm}/{jid}', p.returncode
if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--workers', type=int, default=2); a = ap.parse_args()
    pairs = json.load(open(f'{Q}/p14_species.json'))['pairs']; T = []
    for p in pairs:
        for arm in ARMS:
            T += [(arm, p['anion_job'], -1), (arm, p['acid_job'], 0)]
    with ThreadPoolExecutor(a.workers) as ex: rc = dict(ex.map(job, T))
    md5 = hashlib.md5(open(BIN, 'rb').read()).hexdigest()
    json.dump({'binary': BIN, 'md5': md5, 'n_runs': len(rc), 'rc': rc}, open(f'{HERE}/model_manifest.json', 'w'), indent=1)
    print('runs', len(rc), 'nonzero rc', sum(1 for v in rc.values() if v), 'md5', md5)
