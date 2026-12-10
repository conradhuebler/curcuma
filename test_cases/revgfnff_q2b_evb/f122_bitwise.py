#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 14, 2026, RWP-Q F1.22; AI-generated, machine-run only, not reviewed).
"""F1.22 md5 gate of rev_anion_hyb_protonated by fragment charge, on the 975 structures of F1.20 (f120_run.structures()).

New binary, -method revgfnff, arms off (switch false) and on (true), md5 of the -dump_gradient file (run_one of f120_run.py),
plus a verbosity-3 'on' pass for every anion (atoms the rule re-perceives). Compared with the F1.20 cache
f120_sp/energies.json (binary 6d127e2d):
  G1 new off == F1.20 off                       every structure (switch off unchanged)
  G2 new on  == new off                         every structure with charge >= 0 (no negative group without charge-group input)
  G3 new on  == F1.20 on                        every anion; a difference is listed with its fragment count (pass-2 bond list of
                                                the verbosity-3 log: 'Detected N molecular fragments') and the fired atoms of both
Cache f122_sp/energies.json keyed by id|arm|binary md5 (f122_sp/ not for commit).
usage: systemd-run --user --scope -p MemoryMax=16G python3 f122_bitwise.py --new BIN [--jobs 6] > f122_bitwise.out
"""
import argparse, json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f120_run as F  # noqa: E402

SP = f'{HERE}/f122_sp'
ARMS = {'off': ['-method', 'revgfnff', F.FLAG, 'false'], 'on': ['-method', 'revgfnff', F.FLAG, 'true']}
NFRAG = re.compile(r'Detected (\d+) molecular fragments')


def v3(binary, xyz, q, u, tmp):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        shutil.copy(xyz, f'{d}/s.xyz')
        p = subprocess.run([binary, '-sp', 's.xyz', *ARMS['on'], '-charge', str(q), '-spin', str(u), '-verbosity', '3', '-no_bmt',
                            '-threads', '1', '-gfnff.cache_topology', 'false'], cwd=d, capture_output=True, text=True, timeout=1800)
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout)
        nf = [int(x) for x in NFRAG.findall(out)]
        return {'hyb': sorted(set(tuple(map(int, m)) for m in F.HYBLINE.findall(out))), 'nfrag': max(nf) if nf else None,
                'skipped': len(re.findall(r'not changed: group', out)), 'rc': p.returncode}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--new', required=True); ap.add_argument('--jobs', type=int, default=6); a = ap.parse_args()
    new = os.path.abspath(a.new); m = F.md5(new)[:12]
    old = json.load(open(f'{HERE}/f120_sp/energies.json')); OLD = '6d127e2df4a6'
    os.makedirs(SP, exist_ok=True); tmp = tempfile.mkdtemp(dir=SP, prefix='_tmp')
    cp = f'{SP}/energies.json'; cache = json.load(open(cp)) if os.path.exists(cp) else {}
    S = F.structures()
    todo = [(s, arm) for arm in ARMS for s in S if f'{s[0]}|{arm}|{m}' not in cache]
    todo += [(s, 'on_v3') for s in S if s[2] < 0 and f'{s[0]}|on_v3|{m}' not in cache]
    print(f'{len(S)} structures, new binary {m}; {len(todo)} runs to do', flush=True)

    def work(t):
        (sid, xyz, q, u), arm = t
        return v3(new, xyz, q, u, tmp) if arm == 'on_v3' else F.run_one(new, ARMS[arm], xyz, q, u, tmp)
    with ThreadPoolExecutor(a.jobs) as ex:
        for t, r in zip(todo, ex.map(work, todo)):
            cache[f'{t[0][0]}|{t[1]}|{m}'] = r
    json.dump(cache, open(cp, 'w')); shutil.rmtree(tmp, ignore_errors=True)

    g = lambda sid, arm, b=m, c=None: (c or cache).get(f'{sid}|{arm}|{b}', {})
    g1 = [s[0] for s in S if g(s[0], 'off')['md5'] != old[f'{s[0]}|off|{OLD}']['md5']]
    nonneg = [s for s in S if s[2] >= 0]
    g2 = [s[0] for s in nonneg if g(s[0], 'on')['md5'] != g(s[0], 'off')['md5']]
    an = [s for s in S if s[2] < 0]
    g3 = [s for s in an if g(s[0], 'on')['md5'] != old[f'{s[0]}|on|{OLD}']['md5']]
    fail = [k for k, v in cache.items() if k.endswith(m) and v.get('rc') not in (0,)]
    print(f'runs with nonzero rc: {len(fail)} {fail[:5]}')
    print(f'G1 switch off, new == F1.20: {len(S) - len(g1)} of {len(S)} equal; differ: {g1[:10]}')
    print(f'G2 charge >= 0, on == off: {len(nonneg) - len(g2)} of {len(nonneg)} equal; differ: {g2[:10]}')
    ch20 = sum(1 for s in an if old[f'{s[0]}|on|{OLD}']['md5'] != old[f'{s[0]}|off|{OLD}']['md5'])
    ch22 = sum(1 for s in an if g(s[0], 'on')['md5'] != g(s[0], 'off')['md5'])
    print(f'anions: {len(an)}; changed by the switch F1.20 {ch20}, F1.22 {ch22}')
    print(f'G3 anions, new on == F1.20 on: {len(an) - len(g3)} of {len(an)} equal; differing ({len(g3)}):')
    for s in g3:
        n = g(s[0], 'on_v3'); o = old.get(f'{s[0]}|on_v3|{OLD}', {})
        dE = (g(s[0], 'on')['E'] - old[f'{s[0]}|on|{OLD}']['E']) * 627.5094740631
        e22 = (g(s[0], 'on')['E'] - g(s[0], 'off')['E']) * 627.5094740631
        e20 = (old[f'{s[0]}|on|{OLD}']['E'] - old[f'{s[0]}|off|{OLD}']['E']) * 627.5094740631
        print(f'  {s[0]:40s} q {s[2]:+d} nfrag {n.get("nfrag")} fired F1.20 {[h[0] for h in o.get("hyb", [])]} F1.22 {[h[0] for h in n.get("hyb", [])]} '
              f'skipped {n.get("skipped")}; on-off F1.20 {e20:+.3f} F1.22 {e22:+.3f}; F1.22 - F1.20 {dE:+.3f} kcal/mol')
    json.dump({'binary': new, 'md5_12': m, 'G1_differ': g1, 'G2_differ': g2, 'G3_differ': [s[0] for s in g3], 'n': len(S), 'n_anions': len(an)},
              open(f'{HERE}/f122_bitwise.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
