#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q48 K4; AI-generated, machine-run only, not reviewed).
"""Q48 K4: revgfnff b2 react MD, dense vs thin EEQ: NVE 250 fs, dt 0.5 fs, 4 seeds (start 300 K velocities).

Per run: Etot drift (last - first, Eh) and std of Etot from the status table (every 0.5 fs), react events from the
'REACT summary' line (formed + broken, rebuilds), crash yes/no. The react time-step cap (0.125 fs at 300 K) applies. Thin = ppcg + eeq_matrix_free (the structure has < 500 atoms).
usage: q48_k4_md.py BIN XYZ [--jobs 6]
"""
import argparse, json, os, re, shutil, statistics, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor

ARMS = {'dense': ['-gfnff.solve_method', 'cholesky'],
        'thin': ['-gfnff.solve_method', 'ppcg', '-gfnff.eeq_matrix_free', 'true']}


def run(binary, xyz, arm, seed):
    d = tempfile.mkdtemp(prefix=f'q48k4_{arm}_{seed}_')
    shutil.copy(xyz, f'{d}/s.xyz')
    cmd = [binary, '-md', 's.xyz', '-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-charge', '0', '-no_bmt',
           '-threads', '1', '-verbosity', '1', '-md.max_time', '250', '-md.time_step', '0.5', '-md.thermostat', 'none',
           '-md.temperature', '300', '-md.seed', str(seed), '-md.print_frequency', '0.5', *ARMS[arm]]
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=7200)
    out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
    res = {'arm': arm, 'seed': seed, 'rc': p.returncode, 'dir': d}
    et = []
    for l in out.splitlines():   # status table: Time Epot <Epot> Ekin <Ekin> Etot ... (ps, Eh)
        f = l.split()
        if len(f) >= 7:
            try:
                float(f[0]); et.append(float(f[5]))
            except ValueError:
                pass
    res['n_frames'] = len(et)
    if len(et) > 1:
        res['drift'] = et[-1] - et[0]; res['std'] = statistics.pstdev(et)
    m = re.search(r'REACT summary: (\d+) formed, (\d+) broken, (\d+) rebuilds', out)
    res['formed'], res['broken'], res['rebuilds'] = (int(m.group(1)), int(m.group(2)), int(m.group(3))) if m else (0, 0, 0)
    res['react_events'] = res['formed'] + res['broken']
    res['tail'] = out.splitlines()[-3:]
    return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('bin'); ap.add_argument('xyz'); ap.add_argument('--jobs', type=int, default=6)
    ap.add_argument('--out', default='q48_k4.json'); a = ap.parse_args()
    jobs = [(arm, s) for arm in ARMS for s in (11, 12, 13, 14)]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: run(os.path.abspath(a.bin), os.path.abspath(a.xyz), *j), jobs))
    for r in res:
        print(f"{r['arm']:6s} seed {r['seed']} rc={r['rc']} frames={r['n_frames']} drift={r.get('drift')} std={r.get('std')} formed={r['formed']} broken={r['broken']} rebuilds={r['rebuilds']}")
    for arm in ARMS:
        dr = [abs(r['drift']) for r in res if r['arm'] == arm and 'drift' in r]
        print(f"{arm}: median |drift| = {statistics.median(dr) if dr else None}")
    json.dump(res, open(a.out, 'w'), indent=1)


if __name__ == '__main__':
    main()
