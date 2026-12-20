#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 20, 2026, RWP-Q Q50 K6; AI-generated, machine-run only, not reviewed).
"""Q50 K6: gfn2-in-gfnff and gfn2-pairs on the acetic-acid dimer (the example of the branch tests).

gfn2-in-gfnff (region 1-8, mechanical and electrostatic embedding is not tested here): E against
E_gfnff(all) + E_gfn2(region) - E_gfnff(region) from separate runs; gfn2-pairs: E against full gfn2 (two molecules = one pair,
exact). Both: every Cartesian component against central differences (h = 1e-4 A, -dump_gradient in Eh/A).
usage: python3 q50_k6_hybrid.py BIN --root <worktree>
"""
import argparse, os, re, shutil, subprocess, tempfile


def read(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0])
    return [[l.split()[0]] + [float(x) for x in l.split()[1:4]] for l in L[2:2 + n]]


def sp(b, at, args):
    d = tempfile.mkdtemp(prefix='q50k6_')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(at)}\n\n' + '\n'.join(f'{a[0]} {a[1]:.10f} {a[2]:.10f} {a[3]:.10f}' for a in at) + '\n')
        p = subprocess.run([b, '-sp', 's.xyz', *args, '-no_bmt', '-threads', '1', '-verbosity', '0', '-dump_gradient', 'g.txt'],
                           cwd=d, capture_output=True, text=True, timeout=600)
        txt = open(f'{d}/g.txt').read()
        g = [list(map(float, l.split()[-3:])) for l in txt.splitlines() if l.strip() and not l.startswith('#')]
        return float(re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt).group(1)), g
    finally:
        shutil.rmtree(d, ignore_errors=True)


def fd(b, at, args, h=1e-4):
    e0, g = sp(b, at, args); worst = 0.0
    for i in range(len(at)):
        for c in range(3):
            e = []
            for s in (+1, -1):
                at2 = [list(x) for x in at]; at2[i][1 + c] += s * h; e.append(sp(b, at2, args)[0])
            worst = max(worst, abs((e[0] - e[1]) / (2 * h) - g[i][c]))
    return e0, worst


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('bin'); ap.add_argument('--root', required=True); a = ap.parse_args()
    b = os.path.abspath(a.bin); at = read(f'{a.root}/test_cases/structures/clusters/acetic-acid-dimer.xyz')
    reg = at[:8]
    e_h, w_h = fd(b, at, ['-method', 'gfn2-in-gfnff', '-xtb.hybrid_qm_atoms', '1-8'])
    e_all = sp(b, at, ['-method', 'gfnff'])[0]; e_rq = sp(b, reg, ['-method', 'gfn2'])[0]; e_rf = sp(b, reg, ['-method', 'gfnff'])[0]
    print(f'gfn2-in-gfnff: E {e_h:.10f} Eh, combination {e_all + e_rq - e_rf:.10f} Eh, |dE| {abs(e_h - e_all - e_rq + e_rf):.2e} Eh; '
          f'FD max |g - g_FD| {w_h:.3e} Eh/A ({3 * len(at)} components)')
    e_p, w_p = fd(b, at, ['-method', 'gfn2-pairs'])
    e_f = sp(b, at, ['-method', 'gfn2'])[0]
    print(f'gfn2-pairs: E {e_p:.10f} Eh, full gfn2 {e_f:.10f} Eh, |dE| {abs(e_p - e_f):.2e} Eh; FD max |g - g_FD| {w_p:.3e} Eh/A')


if __name__ == '__main__':
    main()
