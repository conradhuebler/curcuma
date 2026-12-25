#!/usr/bin/env python3
# Claude Generated (Dec 2026, H1; AI-generated): FD gate (revgfnff react, h = 1e-4 A) on the two K1 structures the fix changes
# (IL16/230, IL16/231): 12 coordinates with the largest |g_head - g_fix| plus 6 random (seed 5). usage: fd_il16.py HEAD FIX ROOT
import json, os, re, subprocess, sys, tempfile
import numpy as np
HEAD, FIX, ROOT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(ROOT, 'test_cases', 'revgfnff_q2b_evb'))
import f120_run as F  # noqa: E402
ARGS = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.cache_topology', 'false', '-no_bmt', '-threads', '1', '-verbosity', '0']
h = 1e-4


def read(xyz):
    L = open(xyz).read().splitlines(); n = int(L[0].split()[0])
    return [l.split()[0] for l in L[2:2 + n]], np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])


def write(fn, sym, Xs):
    with open(fn, 'w') as f:
        for X in Xs: f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {a:.12f} {b:.12f} {c:.12f}\n' for s, (a, b, c) in zip(sym, X)))


def grad(b, sym, X, q, u):
    d = tempfile.mkdtemp(prefix='il_', dir=f'{HERE}/runs'); write(f'{d}/c.xyz', sym, [X])
    subprocess.run([b, '-sp', 'c.xyz', *ARGS, '-charge', str(q), '-spin', str(u), '-dump_gradient', 'g.txt'], cwd=d, capture_output=True)
    txt = open(f'{d}/g.txt').read()
    return np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1, 3)


def fd(b, sym, X, q, u, coords):
    d = tempfile.mkdtemp(prefix='ilfd_', dir=f'{HERE}/runs'); Xs = []
    for a, c in coords:
        for s in (1, -1):
            Y = X.copy(); Y[a, c] += s * h; Xs.append(Y)
    write(f'{d}/fd.xyz', sym, Xs)
    subprocess.run([b, '-sp', 'fd.xyz', *ARGS, '-charge', str(q), '-spin', str(u), '-batch', 'true', '-batch_out', 'fd.jsonl'], cwd=d, capture_output=True)
    E = {json.loads(l)['frame']: json.loads(l)['energy_eh'] for l in open(f'{d}/fd.jsonl')}
    return np.array([(E[2 * k] - E[2 * k + 1]) / (2 * h) for k in range(len(coords))])


for sid, xyz, q, u in F.structures():
    if sid not in ('IL16/230', 'IL16/231'): continue
    sym, X = read(xyz); gh, gf = grad(HEAD, sym, X, q, u), grad(FIX, sym, X, q, u)
    diff = np.abs(gh - gf).ravel(); top = list(np.argsort(-diff)[:12])
    rng = np.random.default_rng(5); top += [int(k) for k in rng.integers(0, diff.size, 6)]
    coords = [(k // 3, k % 3) for k in top]
    for name, b, g in (('head', HEAD, gh), ('fix', FIX, gf)):
        f = fd(b, sym, X, q, u, coords); e = np.abs(f - np.array([g[a, c] for a, c in coords]))
        print(f'{sid} N={len(sym)} q={q} {name}: max|ana-FD| {e.max():.2e} Eh/A over {len(coords)} coordinates (max |g_head-g_fix| {diff.max():.1e})', flush=True)
