#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 22, 2026, RWP-Q Q55; AI-generated, machine-run only, not reviewed).
"""Q55 helpers: one curcuma -sp per call in a fresh temp directory (-threads 1, -no_bmt, -gfnff.cache_topology false),
energy at full precision from -dump_gradient, atomic charges from -dump_atomic_charges. Atom sets as in the Q2 campaign
of the new-force-field session (metrics.py there): adjacency r < 1.2 (r_i + r_j); side chain = component of the carbonyl
C (two O neighbours) after cutting the bond to its quaternary C; protonated = N with 4 partners; free Cl = no partner."""
import hashlib, os, re, shutil, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.environ.get('Q55_RUNS', os.path.join(HERE, 'runs'))   # Q56 reruns the Q55 scripts into its own runs directory
REF = '/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q51/curcuma_release_m'
EH2KCAL = 627.5094740631
RC = {'H': .31, 'C': .76, 'N': .71, 'O': .66, 'Cl': .99, 'Na': 1.66, 'F': .57, 'Br': 1.20, 'S': 1.05, 'B': .84, 'P': 1.07,
      'I': 1.39, 'Li': 1.28, 'K': 2.03, 'Si': 1.11}


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


def rxyz(p):
    L = open(p).read().splitlines(); n = int(L[0])
    at = [l.split()[0] for l in L[2:2 + n]]
    X = np.array([[float(x) for x in l.split()[1:4]] for l in L[2:2 + n]])
    return at, X


def wxyz(p, at, X, comment=''):
    with open(p, 'w') as f:
        f.write(f'{len(at)}\n{comment}\n')
        for a, x in zip(at, X): f.write(f'{a:2s} {x[0]:16.10f} {x[1]:16.10f} {x[2]:16.10f}\n')


def sp(binary, xyz, q, args, u=0, keep_log=None, timeout=3600):
    d = tempfile.mkdtemp(dir=RUNS, prefix='_tmp')
    try:
        shutil.copy(xyz, f'{d}/s.xyz')
        cmd = [binary, '-sp', 's.xyz', *args, '-charge', str(q), '-spin', str(u), '-verbosity', '2' if keep_log else '0', '-no_bmt',
               '-threads', '1', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt', '-dump_atomic_charges', 'q.txt']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=timeout)
        if keep_log: open(keep_log, 'w').write(re.sub(r'\x1b\[[0-9;]*m', '', p.stdout) + p.stderr)
        if not os.path.exists(f'{d}/g.txt'): return {'E': None, 'rc': p.returncode, 'err': (p.stdout + p.stderr)[-400:]}
        txt = open(f'{d}/g.txt').read()
        m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt)
        g = []
        for l in txt.splitlines():
            if l.startswith('#') or not l.strip(): continue
            try: g.append([float(x) for x in l.split()[-3:]])
            except ValueError: pass
        qs = None
        if os.path.exists(f'{d}/q.txt'):
            qs = []
            for l in open(f'{d}/q.txt'):
                if l.startswith('#') or not l.strip(): continue
                try: qs.append(float(l.split()[-1]))
                except ValueError: pass
        return {'E': float(m.group(1)) if m else None, 'rc': p.returncode, 'q': qs, 'g': g, 'md5': hashlib.md5(txt.encode()).hexdigest()}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def adjacency(at, X):
    X = np.asarray(X); n = len(at)
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    r = np.array([RC[a] for a in at])
    return {i: [int(j) for j in np.nonzero(D[i] < 1.2 * (r[i] + r))[0] if j != i] for i in range(n)}


def fragments(at, X):
    adj = adjacency(at, X); n = len(at); lab = [-1] * n; out = []
    for i in range(n):
        if lab[i] >= 0: continue
        st = [i]; lab[i] = len(out); comp = []
        while st:
            k = st.pop(); comp.append(k)
            for m in adj[k]:
                if lab[m] < 0: lab[m] = len(out); st.append(m)
        out.append(sorted(comp))
    return out


def side_chains(at, X):
    adj = adjacency(at, X); out = []
    for c in [i for i in range(len(at)) if at[i] == 'C' and sum(at[k] == 'O' for k in adj[i]) == 2]:
        quat = [k for k in adj[c] if at[k] == 'C']
        if len(quat) != 1: continue
        seen = {c}; st = [c]
        while st:
            k = st.pop()
            for m in adj[k]:
                if m not in seen and not (k == c and m == quat[0]): seen.add(m); st.append(m)
        Nn = [k for k in seen if at[k] == 'N']
        if len(Nn) != 1 or len(seen) > 25: continue
        out.append((sorted(seen), len(adj[Nn[0]]) == 4))
    return out


def free_cl(at, X):
    adj = adjacency(at, X)
    return [i for i, a in enumerate(at) if a == 'Cl' and not adj[i]]


def formula(at, idx):
    c = {}
    for i in idx: c[at[i]] = c.get(at[i], 0) + 1
    return ''.join(f'{k}{v if v > 1 else ""}' for k, v in sorted(c.items()))
