#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q48 K6; AI-generated, machine-run only, not reviewed).
"""Q48 K6: CPU vs CUDA (plugin ABI 53) with the thin revgfnff EEQ on the host EEQ route.

Method of Q45/Q46 (q46_k4_parity.py): one `-sp -batch true -batch_reuse_topology true -gradient true` run with two frames
(frame 1 = every coordinate displaced by a seeded +-0.02 A), CPU vs `-gpu cuda -gpu_strict false`, 1 thread. Cases:
soft charge (water667_sn2ts, 1968 atoms, auto -> thin; water167_sn2ts with forced thin), coulomb_14_oo_scale 0.9
(ethanediolate, forced thin), plain b2 (water667_h3o, auto -> thin, no hook). Reports max |dE|, |dg| over both frames
and the fallback / host-route lines.
usage: q48_k6_gpu.py BIN Q48RUNS
"""
import argparse, json, os, re, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q46'))
import q46_k4_parity as P  # noqa: E402

LIB = os.path.abspath(os.path.join(HERE, '..', 'structures'))
THIN = ['-gfnff.solve_method', 'ppcg', '-gfnff.eeq_matrix_free', 'true']


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('bin'); ap.add_argument('runs'); a = ap.parse_args()
    R = os.path.abspath(a.runs)
    cases = [('soft water667_sn2ts auto', f'{R}/structs/water667_sn2ts.xyz', -1, ['-method', 'revgfnff']),
             ('soft water167_sn2ts thin', f'{R}/structs/water167_sn2ts.xyz', -1, ['-method', 'revgfnff', *THIN]),
             ('c14 ethanediolate thin', f'{LIB}/small/ethanediolate.xyz', -2, ['-method', 'revgfnff', *THIN, '-gfnff.coulomb_14_oo_scale', '0.9']),
             ('plain water667_h3o auto', f'{R}/structs/water667_h3o.xyz', 1, ['-method', 'revgfnff'])]
    tmp = tempfile.mkdtemp(prefix='q48k6_')
    out = []
    for name, xyz, q, args in cases:
        at = P.read_frame0(xyz); p2 = f'{tmp}/two.xyz'; P.write2(at, p2, 48)
        c = P.run(os.path.abspath(a.bin), p2, q, 0, args, 'cpu', tmp)
        g = P.run(os.path.abspath(a.bin), p2, q, 0, args, 'gpu', tmp)
        de, dg = P.diff(c['frames'], g['frames'])
        row = {'case': name, 'dE': de, 'dg': dg, 'fb': g['fb'], 'hyb': g['hyb'], 'rc': (c['rc'], g['rc'])}
        out.append(row)
        print(f"{name}: max|dE| {de} max|dg| {dg} rc {row['rc']} hybrid-lines {g['hyb']} fallback {g['fb'][:3]}", flush=True)
    json.dump(out, open('q48_k6.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
