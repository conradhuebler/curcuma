#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, design study B, measurement M1). Runner: curcuma -sp with gfn2 and gfnff on the
# existing PA structures (64 tuning species, hold-out 4). Runs go to a scratch directory given as argv[1];
# result table m1_energies.json next to this script. At most 2 workers, 1 thread each.
import os, sys, json, csv, re, subprocess, shutil
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
TC = os.path.dirname(HERE)
SCR = os.path.abspath(sys.argv[1])
BIN = os.path.abspath(sys.argv[2])
ANSI = re.compile(r'\x1b\[[0-9;]*m')

jobs = {}  # key -> (xyz, charge)
sp = json.load(open(f'{TC}/revgfnff_q2b_evb/f110_esp_followup.json'))['species']
for s in sp:
    jobs['a:' + s['ion_job']] = (f'{TC}/revgfnff_q2b_evb/f110_sp/{s["ion_job"]}/s.xyz', s['Q'])
    jobs['a:' + s['neutral_job']] = (f'{TC}/revgfnff_q2b_evb/f110_sp/{s["neutral_job"]}/s.xyz', 0)
for r in csv.DictReader(open(f'{TC}/revgfnff_q30/holdout4_terms.csv')):
    for role, ch in (('A', -1), ('HA', 0)):
        d = f'{TC}/revgfnff_q30/runs_def/H14b_{r["id"]}_{role}'
        if not os.path.isdir(d):
            d = f'{TC}/revgfnff_q30/runs_def/H14_{r["id"]}_{role}'
        jobs[f'b:{r["id"]}_{role}'] = (d + '/s.xyz', ch)


def run(item):
    key, (xyz, ch), method = item
    d = f'{SCR}/{method}/{key.replace(":", "_")}'
    os.makedirs(d, exist_ok=True)
    shutil.copyfile(xyz, d + '/s.xyz')
    extra = ['-gfnff.cache_topology', 'false'] if method == 'gfnff' else []
    with open(d + '/out.log', 'w') as fo:
        p = subprocess.run([BIN, '-sp', 's.xyz', '-method', method, '-charge', str(ch), '-no_bmt', '-threads', '1',
                            '-verbosity', '1', *extra], cwd=d, stdout=fo, stderr=subprocess.STDOUT, timeout=1800)
    e = None
    for line in open(d + '/out.log', errors='replace'):
        m = re.search(r'Single Point Energy\s*=\s*(-?\d+\.\d+)', ANSI.sub('', line))
        if m:
            e = float(m.group(1))
    return key, method, p.returncode, e


items = [(k, v, m) for m in ('gfn2', 'gfnff') for k, v in jobs.items()]
out = {'gfn2': {}, 'gfnff': {}, 'rc_nonzero': [], 'charges': {k: v[1] for k, v in jobs.items()}}
with ThreadPoolExecutor(2) as ex:
    for key, method, rc, e in ex.map(run, items):
        out[method][key] = e
        if rc != 0 or e is None:
            out['rc_nonzero'].append([key, method, rc])
out['md5'] = subprocess.run(['md5sum', BIN], capture_output=True, text=True).stdout.split()[0]
json.dump(out, open(f'{HERE}/m1_energies.json', 'w'), indent=1)
print('jobs', len(jobs), 'failed', len(out['rc_nonzero']))
