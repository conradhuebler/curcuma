#!/usr/bin/env python3
"""Claude Generated (Dec 6, 2026): FD gate of the assembled rev_vb_evb surface: -dump_gradient (Eh/A) against central
differences of -sp energies, h = 1e-4 A, every Cartesian component. Structures: symmetric TS Cl_Cl, asymmetric TS F_Cl,
the Cl_Cl reactant complex with the Nu group shifted by 3 A and 8 A along C->Nu (beyond the crossing)."""
import os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q2b_diabats as D, q2b_evb as M, q2b_vb as V   # noqa: E402
BIN = os.environ.get('Q2B_BIN', D.BIN)
ANSI = re.compile(r'\x1b\[[0-9;]*m')


def sp(sym, xyz, ch, atoms, grad):
    d = tempfile.mkdtemp(prefix='q2bfd_', dir=f'{HERE}/_tmp')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
        cmd = [BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-gfnff.rev_vb_evb', 'true', *D.CSR, '-gfnff.rev_vb_atoms', atoms,
               '-charge', str(ch), '-no_bmt', '-threads', '1', '-verbosity', '1', '-dump_gradient', 'g.txt']
        subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        txt = open(f'{d}/g.txt').read()   # full-precision energy from the dump header (the SPE line has 8 decimals)
        if grad:
            return np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1, 3)
        return float(re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt).group(1))
    finally:
        shutil.rmtree(d, ignore_errors=True)


def fd(label, sym, xyz, ch, atoms, h=1e-4):
    G = sp(sym, xyz, ch, atoms, True)
    jobs = []
    for i in range(len(sym)):
        for k in range(3):
            for s in (1, -1):
                x = xyz.copy(); x[i, k] += s * h; jobs.append(x)
    with ThreadPoolExecutor(10) as ex:
        e = list(ex.map(lambda x: sp(sym, x, ch, atoms, False), jobs))
    g = np.array([(e[2 * j] - e[2 * j + 1]) / (2 * h) for j in range(len(jobs) // 2)]).reshape(-1, 3)
    print(f'{label}: max |g - g_fd| {np.max(np.abs(G - g)):.2e} Eh/A (n = {G.size} components), max |g| {np.max(np.abs(G)):.3f}')


os.makedirs(f'{HERE}/_tmp', exist_ok=True)
if '--complex-only' not in sys.argv:
    for n in ('A1_ts_Cl_Cl', 'A1_ts_F_Cl'):
        sym, xyz, ch = M.S[n]; c, nu, x = V.atoms_of(n); fd(n, sym, np.array(xyz), ch, f'{c},{nu},{x}')
# complex Cl- ... CH3Cl: the far (non-bonded) partner's group is moved away along C -> partner
n = 'A1_cplx_Cl_Cl_F'
sym, xyz, ch = M.S[n]; c, nu, x = V.atoms_of(n); xyz = np.array(xyz)
me, ga, gb = M.Q.ts_groups(sym, xyz, 'Cl', 'Cl')
far, grp = (nu, ga) if np.linalg.norm(xyz[nu] - xyz[c]) > np.linalg.norm(xyz[x] - xyz[c]) else (x, gb)
u = (xyz[far] - xyz[c]) / np.linalg.norm(xyz[far] - xyz[c])
for dr in (3.0, 8.0):
    xx = xyz.copy()
    for i in grp:
        xx[i] += dr * u
    fd(f'{n}, far partner {far} + {dr:.0f} A (r = {np.linalg.norm(xx[far] - xx[c]):.2f} A)', sym, xx, ch, f'{c},{nu},{x}')
