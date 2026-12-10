#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 15, 2026, RWP-Q F1.23; AI-generated, machine-run only, not reviewed).
"""F1.23 md5 gate of the V1 opt-ins (rev_anion_hyb_elements, rev_anion_hyb_co_fix) on the 975 structures of F1.20 (f120_run.structures()).

New binary, -method revgfnff, md5 of the -dump_gradient file (run_one of f120_run.py). Compared with the F1.22 cache f122_sp/energies.json
(binary 51f415b9...):
  G1 new off (switch false)        == F1.22 off      every structure
  G2 new on  (protonated alone)    == F1.22 on       every structure (the extension leaves rev_anion_hyb_protonated unchanged)
  G3 V1a, V1b, V1b_lit             == new off        every structure with charge >= 0 (cations, neutrals)
  G4 anions: per arm the structures that change against off, and that a V1 arm changes only where F1.22 'on' changes (subset rule:
     the V1 forms fire a subset of the F1.22 sites; V1b with co_fix changes the target hybridisation of a CO-rule site, not the set)
Arms: V1a = elements N,P; V1b = elements N,P,O,S + co_fix; V1b_lit = elements N,P,O,S without co_fix (the literal reading of the task,
see the F1.23 section: equal to F1.22 except at C sites).
Cache f123_sp/energies.json keyed by id|arm|binary md5 (f123_sp/ not for commit).
usage: systemd-run --user --scope -p MemoryMax=16G python3 f123_bitwise.py --new BIN [--jobs 6] > f123_bitwise.out
"""
import argparse, json, os, shutil, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f120_run as F  # noqa: E402

SP = f'{HERE}/f123_sp'
P = ['-method', 'revgfnff', F.FLAG, 'true']
ARMS = {'off': ['-method', 'revgfnff', F.FLAG, 'false'], 'on': P,
        'V1a': P + ['-gfnff.rev_anion_hyb_elements', 'N,P'],
        'V1b': P + ['-gfnff.rev_anion_hyb_elements', 'N,P,O,S', '-gfnff.rev_anion_hyb_co_fix', 'true'],
        'V1b_lit': P + ['-gfnff.rev_anion_hyb_elements', 'N,P,O,S']}
OLD = '51f415b987ad'


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--new', required=True); ap.add_argument('--jobs', type=int, default=6); a = ap.parse_args()
    new = os.path.abspath(a.new); m = F.md5(new)[:12]
    old = json.load(open(f'{HERE}/f122_sp/energies.json'))
    os.makedirs(SP, exist_ok=True); tmp = tempfile.mkdtemp(dir=SP, prefix='_tmp')
    cp = f'{SP}/energies.json'; cache = json.load(open(cp)) if os.path.exists(cp) else {}
    S = F.structures()
    todo = [(s, arm) for arm in ARMS for s in S if f'{s[0]}|{arm}|{m}' not in cache]
    print(f'{len(S)} structures, new binary {m}; {len(todo)} runs to do', flush=True)
    with ThreadPoolExecutor(a.jobs) as ex:
        for t, r in zip(todo, ex.map(lambda t: F.run_one(new, ARMS[t[1]], t[0][1], t[0][2], t[0][3], tmp), todo)):
            cache[f'{t[0][0]}|{t[1]}|{m}'] = r
    json.dump(cache, open(cp, 'w')); shutil.rmtree(tmp, ignore_errors=True)
    g = lambda sid, arm: cache[f'{sid}|{arm}|{m}']
    o = lambda sid, arm: old[f'{sid}|{arm}|{OLD}']
    fail = [k for k, v in cache.items() if k.endswith(m) and v.get('rc') != 0]
    print(f'runs with nonzero rc: {len(fail)} {fail[:5]}')
    g1 = [s[0] for s in S if g(s[0], 'off')['md5'] != o(s[0], 'off')['md5']]
    g2 = [s[0] for s in S if g(s[0], 'on')['md5'] != o(s[0], 'on')['md5']]
    print(f'G1 switch off, new == F1.22: {len(S) - len(g1)} of {len(S)} equal; differ: {g1[:10]}')
    print(f'G2 protonated alone, new == F1.22 on: {len(S) - len(g2)} of {len(S)} equal; differ: {g2[:10]}')
    nonneg = [s for s in S if s[2] >= 0]; an = [s for s in S if s[2] < 0]
    res = {'binary': new, 'md5_12': m, 'n': len(S), 'n_anions': len(an), 'G1_differ': g1, 'G2_differ': g2}
    on_changed = {s[0] for s in an if g(s[0], 'on')['md5'] != g(s[0], 'off')['md5']}
    print(f'anions: {len(an)}; changed by protonated alone (F1.22 rule): {len(on_changed)}')
    for arm in ('V1a', 'V1b', 'V1b_lit'):
        d3 = [s[0] for s in nonneg if g(s[0], arm)['md5'] != g(s[0], 'off')['md5']]
        ch = [s[0] for s in an if g(s[0], arm)['md5'] != g(s[0], 'off')['md5']]
        outside = [x for x in ch if x not in on_changed]
        eq_on = [s[0] for s in an if g(s[0], arm)['md5'] == g(s[0], 'on')['md5'] and s[0] in on_changed]
        print(f'{arm}: G3 charge >= 0 equal to off {len(nonneg) - len(d3)} of {len(nonneg)} (differ {d3[:5]}); anions changed {len(ch)} '
              f'(outside the F1.22 set: {outside}); of the {len(on_changed)} F1.22-changed anions equal to F1.22 on: {len(eq_on)}')
        print('   changed: ' + '; '.join(f"{x} {(g(x, arm)['E'] - g(x, 'off')['E']) * 627.5094740631:+.2f}" for x in ch))
        res[arm] = {'G3_differ': d3, 'changed': ch, 'outside_f122': outside, 'equal_to_on': eq_on}
    json.dump(res, open(f'{HERE}/f123_bitwise.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
