#!/usr/bin/env python3
# AI-generated (Fable review energetics, 2026-12-19). Not for commit. Batch single points with term decomposition.
import subprocess, os, json, shutil, sys, hashlib
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.abspath(os.path.dirname(__file__)); ROOT = os.path.abspath(HERE + '/../..')
CUR = ROOT + '/release_m/curcuma'; K = 627.5095
assert hashlib.md5(open(CUR, 'rb').read()).hexdigest().startswith('431ed077')
os.environ['TMPDIR'] = HERE + '/tmp'; os.makedirs(HERE + '/tmp', exist_ok=True)
KEEP = ['-batch_reuse_topology', 'true', '-gfnff.reuse_topology_check', 'false']
REACT = KEEP + ['-gfnff.topology_mode', 'react']
def read_frames(path):
    lines = open(path).read().splitlines(); frames = []; i = 0
    while i < len(lines) and lines[i].strip():
        n = int(lines[i].split()[0]); frames.append(lines[i:i + n + 2]); i += n + 2
    return frames
def run(tag, frames, method, mode, extra, chg=0, rundir='runs_misc'):
    d = f'{HERE}/{rundir}/{tag}'; shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    open(f'{d}/f.xyz', 'w').write('\n'.join('\n'.join(f) for f in frames) + '\n')
    cmd = [CUR, '-sp', 'f.xyz', '-method', method, '-batch', 'true', '-batch_out', 'r.jsonl', '-verbosity', '0', '-threads', '1',
           '-charge', str(chg), '-gfnff.cache_topology', 'false']
    if mode == 'const': cmd += KEEP
    if mode == 'react': cmd += REACT
    cmd += extra
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True)
    open(f'{d}/log.txt', 'w').write(' '.join(cmd) + '\n' + p.stdout[-3000:] + '\n' + p.stderr[-3000:])
    recs = [json.loads(l) for l in open(f'{d}/r.jsonl')] if os.path.exists(f'{d}/r.jsonl') else []
    out = {'e': [r.get('energy_eh') for r in recs], 'terms': {}, 'rc': p.returncode}
    for r in recs:
        for k, v in (r.get('terms') or {}).items(): out['terms'].setdefault(k, []).append(v)
    return out
def pmap(jobs, workers=2):
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(lambda j: (j[0], run(*j[1], **j[2])), jobs))
