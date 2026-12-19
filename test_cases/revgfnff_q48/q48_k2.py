#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q48 K2; AI-generated, machine-run only, not reviewed).
"""Q48 K2: revgfnff b2 -sp on water clusters, dense vs thin vs default: wall time, max RSS, EEQ memory checkpoints.

Runs sequentially (one curcuma at a time, -threads 6). Max RSS = ru_maxrss of the child (os.wait4).
The EEQ memory report of the last Phase-2 solve ('GFNFFMEMCP eeq:p2_after_solve', -gfnff.dev_memcp 1) lists every
solver buffer above 0 bytes.
usage: q48_k2.py BIN STRUCTDIR [--reps 1] [--out q48_k2.json]
"""
import argparse, json, os, re, shutil, subprocess, tempfile, time

ARMS = {'dense': ['-gfnff.solve_method', 'cholesky'],
        'thin': ['-gfnff.solve_method', 'auto', '-gfnff.eeq_matrix_free', 'true'],
        'default': []}
CASES = [('water167', 0), ('water667', 0), ('water1666', 0), ('water167_h3o', 1), ('water667_h3o', 1),
         ('water1666_h3o', 1), ('water667_sn2ts', -1)]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('bin'); ap.add_argument('structs')
    ap.add_argument('--reps', type=int, default=1); ap.add_argument('--out', default='q48_k2.json')
    a = ap.parse_args()
    rows = []
    for name, q in CASES:
        for arm, args in ARMS.items():
            reps = 3 if name.startswith('water1666') and a.reps > 1 else 1
            for r in range(reps):
                d = tempfile.mkdtemp(prefix='q48k2_')
                shutil.copy(f'{a.structs}/{name}.xyz', f'{d}/s.xyz')
                cmd = [os.path.abspath(a.bin), '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(q), '-no_bmt',
                       '-threads', '6', '-verbosity', '1', '-gfnff.cache_topology', 'false', '-gfnff.dev_memcp', '1',
                       '-dump_gradient', 'g.txt', *args]
                t = time.time()
                fo, fe = open(f'{d}/o.txt', 'w'), open(f'{d}/e.txt', 'w')
                p = subprocess.Popen(cmd, cwd=d, stdout=fo, stderr=fe)
                _, status, ru = os.wait4(p.pid, 0)
                wall = time.time() - t
                fo.close(); fe.close()
                out, err = open(f'{d}/o.txt').read(), open(f'{d}/e.txt').read()
                rc = os.waitstatus_to_exitcode(status)
                hwm = [float(x) for x in re.findall(r'hwm_mb=(\d+)', err)]
                p2 = [l for l in err.splitlines() if l.startswith('GFNFFMEMCP eeq:p2_after_solve')]
                p1 = [l for l in err.splitlines() if 'eeq:' in l and 'p1' in l]
                E = None
                if os.path.exists(f'{d}/g.txt'):
                    m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', open(f'{d}/g.txt').read())
                    E = float(m.group(1)) if m else None
                solver = sorted(set(re.findall(r'EEQ solver \(final charges\): [^\n\x1b]*', re.sub(r'\x1b\[[0-9;]*m', '', out))))
                row = {'case': name, 'arm': arm, 'rep': r, 'rc': rc, 'wall_s': wall, 'maxrss_mb': ru.ru_maxrss / 1024.0, 'hwm_mb': max(hwm) if hwm else None,
                       'E': E, 'p2_last': p2[-1] if p2 else None, 'p1_lines': p1[-2:], 'solver': solver}
                rows.append(row)
                print(f"{name:15s} {arm:8s} rc={rc} wall={wall:7.2f}s maxrss={row['maxrss_mb']:.0f} MB E={E}", flush=True)
                shutil.rmtree(d, ignore_errors=True)
    json.dump(rows, open(a.out, 'w'), indent=1)


if __name__ == '__main__':
    main()
