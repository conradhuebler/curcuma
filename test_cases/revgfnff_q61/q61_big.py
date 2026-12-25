#!/usr/bin/env python3
# Claude Generated (Dec 25, 2026, RWP-Q Q61; AI-generated, machine-run only).
"""Q61: CPU (4 threads, 4 partitions per thread from 4000 atoms) vs CUDA on mixture2.xyz (6200 atoms), two frames
(frame 1 displaced +-0.02 A), plain gfnff and revgfnff b2; reports dE, dg and E_hbcoop is read separately by -verbosity 2 post hoc."""
import json, os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q61_parity as P
binary = os.path.abspath(sys.argv[1]); P.THREADS = 4
tmp = tempfile.mkdtemp(dir=HERE + '/runs'); xyz = tmp + '/m2.xyz'
at = P.read_frame0(P.ROOT + '/test_cases/molecules/larger/mixture2.xyz'); P.write2(at, xyz, 11)
out = {}
for name, args in (('PLAIN', ['-method', 'gfnff']), ('B0', P.RV)):
    r = {m: P.run(binary, xyz, 0, 0, args, m, tmp) for m in ('cpu', 'gpu', 'strict')}
    de, dg = P.diff(r['cpu']['frames'], r['gpu']['frames'])
    out[name] = {'dE': de, 'dg': dg, 'rc': [r[m]['rc'] for m in r], 'gputot': r['gpu']['gputot'], 'fb': r['gpu']['fb'][:3],
                 'hyb': r['gpu']['hyb'], 'natoms': len(at), 'E_cpu': [f.get('energy_eh') for f in r['cpu']['frames']],
                 'E_gpu': [f.get('energy_eh') for f in r['gpu']['frames']]}
    print(name, out[name], flush=True)
json.dump(out, open(HERE + '/q61_big.json', 'w'), indent=1)
