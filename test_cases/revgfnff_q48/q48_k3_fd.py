#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q48 K3, adapted from Q46; AI-generated, machine-run only, not reviewed).
"""Q48 K3: finite-difference gate of the fully assembled surface on the thin EEQ path (revgfnff b2,
-gfnff.solve_method ppcg -gfnff.eeq_matrix_free true): -dump_gradient vs central differences of -sp energies, h = 1e-4 A,
-threads 1, 6 seeded Cartesian components (the solvated SN2 TS: components on its first 6 atoms, the TS itself, where the
soft-charge contacts are). Gradient contract: Eh/Angstrom.
usage: python3 q48_k3_fd.py BIN Q48RUNS [--nc 6]
"""
import argparse, os, random, re, shutil, subprocess, sys, tempfile

ROOT = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/../..')
THIN = ['-method', 'revgfnff', '-gfnff.solve_method', 'ppcg', '-gfnff.eeq_matrix_free', 'true']
CASES = [
    ('thin hydronium-water2', 'clusters/hydronium-water2.xyz', 1, THIN),
    ('thin ahb21-fluoride-water', 'clusters/ahb21-fluoride-water.xyz', -1, THIN),
    ('thin formic-acid-water TS', 'clusters/formic-acid-water.proton-transfer-ts.xyz', 0, THIN),
    ('thin water167_h3o', 'RUNS/structs/water167_h3o.xyz', 1, THIN),
    ('thin water167_sn2ts (soft)', 'RUNS/structs/water167_sn2ts.xyz', -1, THIN),
    ('thin hydronium-water2 eeq_phase2_reg', 'clusters/hydronium-water2.xyz', 1, THIN + ['-gfnff.eeq_phase2_reg', 'true']),
    ('thin hydronium-water2 coulomb_14_oo_scale 0.9', 'clusters/hydronium-water2.xyz', 1, THIN + ['-gfnff.coulomb_14_oo_scale', '0.9']),
    # added after the PREREG (named in the report): structures where the two opt-in hooks act at all
    ('extra thin hydronium-water.hh0.60 eeq_phase2_reg', 'clusters/hydronium-water.hh0.60.xyz', 1, THIN + ['-gfnff.eeq_phase2_reg', 'true']),
    ('extra thin ethanediolate coulomb_14_oo_scale 0.9', 'small/ethanediolate.xyz', -2, THIN + ['-gfnff.coulomb_14_oo_scale', '0.9']),
]


def read(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0])
    return n, L[1], [l.split()[:4] for l in L[2:2 + n]]


def write(path, n, comment, at):
    with open(path, 'w') as f:
        f.write(f'{n}\n{comment}\n' + '\n'.join(f'{a[0]} {float(a[1]):.10f} {float(a[2]):.10f} {float(a[3]):.10f}' for a in at) + '\n')


def sp(binary, args, d, q, grad=False):
    cmd = [binary, '-sp', 's.xyz', *args, '-charge', str(q), '-no_bmt', '-threads', '1', '-verbosity', '0',
           '-gfnff.cache_topology', 'false']
    if grad: cmd += ['-dump_gradient', 'g.txt']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=3600)
    if grad:
        txt = open(f'{d}/g.txt').read()
        g = [list(map(float, l.split()[-3:])) for l in txt.splitlines() if l.strip() and not l.startswith('#')]
        return float(re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt).group(1)), g
    m = re.findall(r'Single Point Energy = (-?\d+\.\d+)', re.sub(r'\x1b\[[0-9;]*m', '', p.stdout))
    if m: return float(m[-1]), None
    # energy-only fallback: also dump (energy line at full precision)
    return sp(binary, args, d, q, grad=True)[0], None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('bin'); ap.add_argument('runs'); ap.add_argument('--nc', type=int, default=6); a = ap.parse_args()
    b = os.path.abspath(a.bin); h = 1e-4
    for name, rel, q, args in CASES:
        d = tempfile.mkdtemp(prefix='q48fd_')
        n, com, at = read(rel.replace('RUNS', os.path.abspath(a.runs)) if rel.startswith('RUNS') else f'{ROOT}/test_cases/structures/{rel}')
        write(f'{d}/s.xyz', n, com, at)
        E0, g = sp(b, args, d, q, grad=True)
        rnd = random.Random(48); na = 6 if 'sn2ts' in rel else n; comps = [(rnd.randrange(na), rnd.randrange(3)) for _ in range(a.nc)]
        worst = 0.0
        for i, c in comps:
            e = []
            for s in (+1, -1):
                at2 = [list(x) for x in at]; at2[i][1 + c] = str(float(at2[i][1 + c]) + s * h)
                write(f'{d}/s.xyz', n, com, at2)
                e.append(sp(b, args, d, q, grad=True)[0])
            fd = (e[0] - e[1]) / (2 * h)
            worst = max(worst, abs(fd - g[i][c]))
        shutil.rmtree(d, ignore_errors=True)
        print(f'{name}: natoms {n}, {len(comps)} components, max |g - g_FD| = {worst:.3e} Eh/A', flush=True)


if __name__ == '__main__':
    main()
