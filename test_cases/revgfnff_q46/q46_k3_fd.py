#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q46 K3; AI-generated, machine-run only, not reviewed).
"""Q46 K3: finite-difference gate of the fully assembled surface (-dump_gradient vs central differences of -sp energies).

Cases: (1) revgfnff b2 on two charged clusters and a neutral TS; (2) gfnff with -gfnff.pme true on the generated 2160-atom
orthorhombic water box of check_gfnff_rocm_pme.py (unitcell in the comment line). Per case NC Cartesian components (seeded), h = 1e-4 A, -threads 1.
Gradient contract: Eh/Angstrom. Reports max |g_analytic - g_FD| per case.
usage: python3 q46_k3_fd.py BIN [--nc 6]
"""
import argparse, os, random, re, shutil, subprocess, sys, tempfile

ROOT = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + '/../..')
CASES = [
    ('revgfnff_b2 hydronium-water2', 'clusters/hydronium-water2.xyz', 1, ['-method', 'revgfnff']),
    ('revgfnff_b2 ahb21-fluoride-water', 'clusters/ahb21-fluoride-water.xyz', -1, ['-method', 'revgfnff']),
    ('revgfnff_b2 formic-acid-water TS', 'clusters/formic-acid-water.proton-transfer-ts.xyz', 0, ['-method', 'revgfnff']),
    # the library file water216-box.sc-s1 carries no unitcell line (comment rewritten by structlib), so the orthorhombic
    # 2160-atom box of test_cases/scripts/check_gfnff_rocm_pme.py (write_box) is generated instead
    ('gfnff_pme water box 8x9x10', 'GEN_BOX', 0, ['-method', 'gfnff', '-gfnff.pme', 'true']),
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
    ap = argparse.ArgumentParser(); ap.add_argument('bin'); ap.add_argument('--nc', type=int, default=6); a = ap.parse_args()
    b = os.path.abspath(a.bin); h = 1e-4
    for name, rel, q, args in CASES:
        d = tempfile.mkdtemp(prefix='q46fd_')
        if rel == 'GEN_BOX':
            sys.path.insert(0, f'{ROOT}/test_cases/scripts')
            import check_gfnff_rocm_pme as C  # noqa: E402
            C.write_box(f'{d}/box.xyz'); n, com, at = read(f'{d}/box.xyz')
        else:
            n, com, at = read(f'{ROOT}/test_cases/structures/{rel}')
        write(f'{d}/s.xyz', n, com, at)
        E0, g = sp(b, args, d, q, grad=True)
        rnd = random.Random(46); comps = [(rnd.randrange(n), rnd.randrange(3)) for _ in range(a.nc)]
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
