#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 20, 2026, RWP-Q Q50 K3; AI-generated, machine-run only, not reviewed).
"""Q50 K3: finite-difference gate of the assembled surface with the switches merged from feature/hybrid-qmmm-gfnff.

(a) FD: central differences (h = 1e-4 A) of -sp energies against -dump_gradient (Eh/A), every Cartesian component,
    arms gfnff and revgfnff (b2), three structures with hb_basicity_scale "N:0.5;Nconj:0.15", pair_repulsion with a region,
    hb_scale_cross 0.5 (CHCl3 dimer: xbond false). Amino-N hydrogens of aniline are reported separately (inversion
    neighbour-order flip, docs/HYBRID_QM_FF.md).
(b) Invariance of the scoped H-bond factors: hb_scale_inside = _cross = _outside = s with a region equals hb_scale s,
    single points (gfnff, revgfnff, revgfnff react on a proton-transfer TS where corners are blended).
(c) pair_repulsion with topology_mode react must be refused.
usage: python3 q50_k3_fd.py BIN --q49 <revgfnff checkout>/test_cases/revgfnff_q49/geoms --root <worktree>
"""
import argparse, math, os, re, shutil, subprocess, tempfile


def chcl3_dimer():
    c = math.cos(math.radians(109.5)); s = math.sin(math.radians(109.5))
    mol = [["C", 0.0, 0.0, 0.0], ["H", 0.0, 0.0, 1.07]]
    for k in range(3):
        a = math.radians(120 * k)
        mol.append(["Cl", 1.76 * s * math.cos(a), 1.76 * s * math.sin(a), 1.76 * c])
    cl = mol[2]; h = mol[1]
    d = [cl[i + 1] - h[i + 1] for i in range(3)]; n = math.sqrt(sum(x * x for x in d)); u = [x / n for x in d]
    t = [d[i] + 2.4 * u[i] for i in range(3)]
    return mol + [[x[0]] + [x[i + 1] + t[i] for i in range(3)] for x in mol]


def read(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0])
    return [[l.split()[0]] + [float(x) for x in l.split()[1:4]] for l in L[2:2 + n]]


def write(path, at):
    with open(path, 'w') as f:
        f.write(f'{len(at)}\n\n' + '\n'.join(f'{a[0]} {a[1]:.10f} {a[2]:.10f} {a[3]:.10f}' for a in at) + '\n')


def sp(b, at, args, q=0, grad=True):
    d = tempfile.mkdtemp(prefix='q50k3_')
    try:
        write(f'{d}/s.xyz', at)
        cmd = [b, '-sp', 's.xyz', *args, '-charge', str(q), '-no_bmt', '-threads', '1', '-verbosity', '0',
               '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        if not os.path.exists(f'{d}/g.txt'):
            return None, None, p.returncode, p.stdout + p.stderr
        txt = open(f'{d}/g.txt').read()
        g = [list(map(float, l.split()[-3:])) for l in txt.splitlines() if l.strip() and not l.startswith('#')]
        e = float(re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt).group(1))
        return e, g, p.returncode, p.stdout + p.stderr
    finally:
        shutil.rmtree(d, ignore_errors=True)


def fd_case(b, name, at, args, q=0, skip=(), h=1e-4):
    e0, g, rc, out = sp(b, at, args, q)
    if e0 is None:
        print(f'{name}: FAILED rc={rc}: {out[-300:]}'); return
    worst = 0.0; worst_skip = 0.0
    for i in range(len(at)):
        for c in range(3):
            e = []
            for s in (+1, -1):
                at2 = [list(x) for x in at]; at2[i][1 + c] += s * h
                e.append(sp(b, at2, args, q)[0])
            dev = abs((e[0] - e[1]) / (2 * h) - g[i][c])
            if i in skip: worst_skip = max(worst_skip, dev)
            else: worst = max(worst, dev)
    extra = f', amino-H atoms {[i + 1 for i in skip]}: {worst_skip:.3e}' if skip else ''
    print(f'{name}: natoms {len(at)}, {3 * len(at)} components, max |g - g_FD| = {worst:.3e} Eh/A{extra}', flush=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('bin'); ap.add_argument('--q49', required=True); ap.add_argument('--root', required=True)
    a = ap.parse_args(); b = os.path.abspath(a.bin)
    nh3 = read(f'{a.q49}/nh3.xyz'); anil = read(f'{a.q49}/aniline.xyz'); dim = chcl3_dimer()
    sw_n = ['-gfnff.hb_basicity_scale', 'N:0.5;Nconj:0.15', '-gfnff.hb_scale_cross', '0.5']
    arms = {'gfnff': ['-method', 'gfnff'], 'revgfnff': ['-method', 'revgfnff']}
    print('== (a) FD of the assembled surface')
    for arm, m in arms.items():
        fd_case(b, f'{arm} NH3-H2O', nh3, m + sw_n + ['-gfnff.pair_repulsion', 'N-H:3000:3.5;O-H:3000:3.5', '-gfnff.pair_repulsion_region', '1-4'])
        fd_case(b, f'{arm} aniline-H2O', anil, m + sw_n + ['-gfnff.pair_repulsion', 'N-H:3000:3.5;O-H:3000:3.5:x', '-gfnff.pair_repulsion_region', '1-14'],
                skip=(7, 8))
        fd_case(b, f'{arm} CHCl3 dimer', dim, m + ['-gfnff.pair_repulsion', 'Cl-H:56350:4.3:x', '-gfnff.pair_repulsion_region', '1-5',
                                                    '-gfnff.xbond', 'false', '-gfnff.hb_scale_cross', '0.5'])
    print('== (b) scoped factors all = s against hb_scale s')
    ts = read(f'{a.root}/test_cases/structures/clusters/formic-acid-water.proton-transfer-ts.xyz')
    h3o = read(f'{a.root}/test_cases/structures/clusters/hydronium-water2.xyz')
    cases = [('gfnff NH3-H2O', nh3, ['-method', 'gfnff'], '1-4', 0), ('revgfnff aniline-H2O', anil, ['-method', 'revgfnff'], '1-14', 0),
             ('revgfnff react formic-acid-water TS', ts, ['-method', 'revgfnff', '-gfnff.topology_mode', 'react'], '1-5', 0),
             ('revgfnff react hydronium-water2', h3o, ['-method', 'revgfnff', '-gfnff.topology_mode', 'react'], '1-4', 1)]
    for name, at, m, reg, q in cases:
        ea, ga, *_ = sp(b, at, m + ['-gfnff.hb_scale', '0.7'], q)
        eb, gb, rc, out = sp(b, at, m + ['-gfnff.pair_repulsion_region', reg] + sum([[f'-gfnff.hb_scale_{k}', '0.7'] for k in ('inside', 'cross', 'outside')], []), q)
        e1, *_ = sp(b, at, m, q)
        if ea is None or eb is None:
            print(f'{name}: FAILED rc={rc} {out[-300:]}'); continue
        dg = max(abs(x - y) for r, s in zip(ga, gb) for x, y in zip(r, s))
        print(f'{name}: E(hb_scale 0.7) {ea:.12f}, scoped {eb:.12f}, |dE| {abs(ea - eb):.2e} Eh, max |dg| {dg:.2e} Eh/A; E(scale 1) - E(0.7) {e1 - ea:+.3e} Eh', flush=True)
    print('== (c) pair_repulsion with topology_mode react')
    e, g, rc, out = sp(b, h3o, ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.pair_repulsion', 'O-H:3000:3.5'], 1)
    msg = [l for l in out.splitlines() if 'pair_repulsion' in l]
    print(f'react + pair_repulsion: rc={rc}, gradient written={e is not None}, message: {msg[:1]}')


if __name__ == '__main__':
    main()
