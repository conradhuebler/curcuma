#!/usr/bin/env python3
# Claude Generated (Dec 22, 2026, RWP-Q Q59; AI-generated, machine-run only).
"""Q59: CPU vs CUDA on a 1536-atom water cluster (8x8x8, as check_gfnff_gpu_farfield.py), far-field threshold g r >= 6.5,
shortcut on (default) and off; plain gfnff and revgfnff b2. Two frames (frame 1 displaced +-0.02 A) like q59_parity.py."""
import json, os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q59_parity as P
sys.path.insert(0, HERE + '/../scripts')
from check_gfnff_gpu_farfield import write_cluster
binary = os.path.abspath(sys.argv[1]); P.THREADS = 4
tmp = tempfile.mkdtemp(dir=HERE + '/runs'); xyz = tmp + '/cl.xyz'; write_cluster(xyz, 8); at = P.read_frame0(xyz); P.write2(at, xyz + '2', 7)
out = {}
for name, args in (('PLAIN', ['-method', 'gfnff']), ('B0', P.RV), ('PLAIN_off', ['-method', 'gfnff', '-gfnff.farfield_shortcut', 'false']),
                   ('B0_off', P.RV + ['-gfnff.farfield_shortcut', 'false'])):
    r = {m: P.run(binary, xyz + '2', 0, 0, args, m, tmp) for m in ('cpu', 'gpu')}
    de, dg = P.diff(r['cpu']['frames'], r['gpu']['frames'])
    out[name] = {'dE': de, 'dg': dg, 'rc': [r['cpu']['rc'], r['gpu']['rc']], 'gputot': r['gpu']['gputot'], 'fb': r['gpu']['fb'][:2], 'natoms': len(at)}
    print(name, out[name], flush=True)
json.dump(out, open(HERE + '/q59_farfield.json', 'w'), indent=1)
