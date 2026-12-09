#!/usr/bin/env python3
"""Claude Generated (Dec 6, 2026, RWP-Q Q2b stage 2b): FD gate of the full rev_vb_evb surface with the 2b switches:
-dump_gradient (Eh/A) against central differences of the dumped energy, h = 1e-4 A, every Cartesian component.
Cases (each run for the switch set given by argv: 'onesided', 'selected' (R6 + onesided) and 'fade'):
  Cl_Cl TS, F_Cl TS, the Cl_Cl reactant complex as is (onesided g ~ 1) and with the far partner moved +3 A (g << 1),
  and one point exactly in the C1 seam region of the onesided g (x slightly > 0)."""
import os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import q2b_diabats as D, q2b_evb as M, q2b_vb as V   # noqa: E402
BIN = os.environ.get('Q2B_BIN', D.BIN)
SETS = {'onesided': ['-gfnff.rev_vb_evb_coupling', 'onesided'],
        'selected': ['-gfnff.rev_vb_evb_coupling', 'onesided', '-gfnff.rev_vb_cn_exclude', 'true'],
        'c3': ['-gfnff.rev_vb_evb_coupling', 'onesided', '-gfnff.rev_vb_cn_exclude', 'true', '-gfnff.rev_vb_contact_rep_rho', '0.3'],  # stage 2c
        'fade': ['-gfnff.rev_vb_evb_coupling', 'onesided', '-gfnff.rev_vb_bond_fade', 'true',
                 '-gfnff.rev_vb_bond_fade_center', '1.5', '-gfnff.rev_vb_bond_fade_width', '-15']}
LINE = re.compile(r'rev_vb_evb: .* g (\S+), s_Nu')


def sp(sym, xyz, ch, atoms, extra, grad):
    d = tempfile.mkdtemp(prefix='q2bfd2b_', dir=f'{HERE}/_tmp')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n' for s, p in zip(sym, xyz)))
        cmd = [BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-gfnff.rev_vb_evb', 'true', *D.CSR, *extra, '-gfnff.rev_vb_atoms', atoms,
               '-charge', str(ch), '-no_bmt', '-threads', '1', '-verbosity', '2' if grad else '1', '-dump_gradient', 'g.txt']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        txt = open(f'{d}/g.txt').read()
        if grad:
            g = LINE.findall(re.sub(r'\x1b\[[0-9;]*m', '', p.stdout))
            return np.array([float(x) for x in '\n'.join(l for l in txt.splitlines() if not l.startswith('#')).split()]).reshape(-1, 3), g[-1] if g else '?'
        return float(re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt).group(1))
    finally:
        shutil.rmtree(d, ignore_errors=True)


def fd(label, sym, xyz, ch, atoms, extra, h=1e-4):
    G, g = sp(sym, xyz, ch, atoms, extra, True)
    jobs = []
    for i in range(len(sym)):
        for k in range(3):
            for s in (1, -1):
                x = xyz.copy(); x[i, k] += s * h; jobs.append(x)
    with ThreadPoolExecutor(10) as ex:
        e = list(ex.map(lambda x: sp(sym, x, ch, atoms, extra, False), jobs))
    gf = np.array([(e[2 * j] - e[2 * j + 1]) / (2 * h) for j in range(len(jobs) // 2)]).reshape(-1, 3)
    print(f'  {label}: g {g}; max |g - g_fd| {np.max(np.abs(G - gf)):.2e} Eh/A (n = {G.size} components), max |g| {np.max(np.abs(G)):.3f}', flush=True)


os.makedirs(f'{HERE}/_tmp', exist_ok=True)
for setname in (sys.argv[1:] or ['onesided', 'selected', 'fade']):
    ex = SETS[setname]; print(f'set {setname}: {ex}')
    for n in ('A1_ts_Cl_Cl', 'A1_ts_F_Cl'):
        sym, xyz, ch = M.S[n]; c, nu, x = V.atoms_of(n); fd(n, sym, np.array(xyz), ch, f'{c},{nu},{x}', ex)
    n = 'A1_cplx_Cl_Cl_F'
    sym, xyz, ch = M.S[n]; c, nu, x = V.atoms_of(n); xyz = np.array(xyz)
    me, ga, gb = M.Q.ts_groups(sym, xyz, 'Cl', 'Cl')
    far, grp = (nu, ga) if np.linalg.norm(xyz[nu] - xyz[c]) > np.linalg.norm(xyz[x] - xyz[c]) else (x, gb)
    u = (xyz[far] - xyz[c]) / np.linalg.norm(xyz[far] - xyz[c])
    for dr in (0.0, 3.0):
        xx = xyz.copy()
        for i in grp:
            xx[i] += dr * u
        fd(f'{n}, far partner {far} + {dr:.0f} A (r = {np.linalg.norm(xx[far] - xx[c]):.2f} A)', sym, xx, ch, f'{c},{nu},{x}', ex)
    # seam of the onesided g: symmetric TS Cl_Cl with both partners moved out so that x = 0.002 (g ~ 1, dg/dx ~ 0)
    n = 'A1_ts_Cl_Cl'; sym, xyz, ch = M.S[n]; c, nu, x = V.atoms_of(n); xyz = np.array(xyz)
    R = (0.75 + 0.99) * 0.001   # x = 0.002 split over the two pairs: each r grows by 0.001 R
    xx = xyz.copy()
    for a in (nu, x):
        xx[a] += R * (xyz[a] - xyz[c]) / np.linalg.norm(xyz[a] - xyz[c])
    fd('A1_ts_Cl_Cl stretched to x = +0.002 (onesided seam)', sym, xx, ch, f'{c},{nu},{x}', ex)
