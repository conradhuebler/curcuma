#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 20, 2026, RWP-Q Q50 K4; AI-generated, machine-run only, not reviewed).
"""Q50 K4: GPU behaviour of the switches merged from feature/hybrid-qmmm-gfnff (CUDA build of the merge).

(1) every new switch with -gpu cuda (methods gfnff and revgfnff) prints the CPU-only warning and is counted: with
    -gpu_strict true the run stops (rc != 0); (2) default gfnff / revgfnff CPU against -gpu cuda on two structures
    (energy and gradient of -dump_gradient).
usage: python3 q50_k4_gpu.py BIN --q49 <geoms dir> --root <worktree>
"""
import argparse, os, re, shutil, subprocess, tempfile


def run(b, xyz, args, q=0):
    d = tempfile.mkdtemp(prefix='q50k4_')
    try:
        shutil.copy(xyz, f'{d}/s.xyz')
        p = subprocess.run([b, '-sp', 's.xyz', *args, '-charge', str(q), '-no_bmt', '-threads', '1', '-gfnff.cache_topology', 'false',
                            '-dump_gradient', 'g.txt'], cwd=d, capture_output=True, text=True, timeout=600)
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        e = g = None
        if os.path.exists(f'{d}/g.txt'):
            txt = open(f'{d}/g.txt').read()
            e = float(re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt).group(1))
            g = [float(x) for l in txt.splitlines() if l.strip() and not l.startswith('#') for x in l.split()[-3:]]
        return p.returncode, out, e, g
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('bin'); ap.add_argument('--q49', required=True); ap.add_argument('--root', required=True)
    a = ap.parse_args(); b = os.path.abspath(a.bin)
    anil = f'{a.q49}/aniline.xyz'; dim = f'{a.root}/test_cases/structures/clusters/acetic-acid-dimer.xyz'
    switches = [['-gfnff.hb_basicity_scale', 'N:0.5'], ['-gfnff.pair_repulsion', 'N-H:3000:3.5'],
                ['-gfnff.hb_scale_cross', '0.5', '-gfnff.pair_repulsion_region', '1-14'], ['-gfnff.xbond', 'false']]
    print('== (1) switches with -gpu cuda')
    for m in ('gfnff', 'revgfnff'):
        for sw in switches:
            rc, out, e, _ = run(b, anil, ['-method', m, '-gpu', 'cuda', *sw, '-verbosity', '1'])
            warn = [l.strip() for l in out.splitlines() if 'CPU only' in l]
            rc2, *_ = run(b, anil, ['-method', m, '-gpu', 'cuda', '-gpu_strict', 'true', *sw, '-verbosity', '0'])
            print(f'{m} {sw[0]}: rc {rc}, energy written {e is not None}, warning: {warn[0][:110] if warn else "NONE"}; strict rc {rc2}')
    print('== (2) default CPU against CUDA')
    for m in ('gfnff', 'revgfnff'):
        for xyz in (anil, dim):
            _, _, e1, g1 = run(b, xyz, ['-method', m, '-verbosity', '0'])
            rc, out, e2, g2 = run(b, xyz, ['-method', m, '-gpu', 'cuda', '-gpu_strict', 'true', '-verbosity', '0'])
            if e2 is None:
                print(f'{m} {os.path.basename(xyz)}: GPU run failed rc {rc}'); continue
            print(f'{m} {os.path.basename(xyz)}: |dE| {abs(e1 - e2):.2e} Eh, max |dg| {max(abs(x - y) for x, y in zip(g1, g2)):.2e} Eh/A (strict rc {rc})')


if __name__ == '__main__':
    main()
