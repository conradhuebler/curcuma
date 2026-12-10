#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 14, 2026, RWP-Q F1.20; AI-generated, machine-run only, not reviewed).
"""F1.20 runner: -gfnff.rev_anion_hyb_protonated (anionic-site hybridisation as the protonated valence state).

One curcuma -sp per structure and arm, fresh temp directory, -threads 1, -verbosity 0, -gfnff.cache_topology false,
-dump_gradient g.txt (energy at full precision + gradient; md5 of g.txt is the bitwise key).
Structures: 109 PA species of f110_sp (64 pairs of f14_species_table.json), the 10 sentinel sets of F1.12 (688), and the
Q5 part-B subsets not already contained (PX13, WCPT18, G21EA, G21IP), i.e. the union of the 562 Q5 structures.
Arms:
  frozen  /tmp/curcuma_frozen_f113 (md5 a8c2bedf...), -method revgfnff (b2)       reproduction of the starting point
  off     new binary, -method revgfnff                                              switch absent
  offx    new binary, -method revgfnff -gfnff.rev_anion_hyb_protonated false        switch explicit false
  on      new binary, -method revgfnff -gfnff.rev_anion_hyb_protonated true
  gfnff   new binary, -method gfnff                                                 rule A of the reactivity WP (information)
For every structure with a negative charge a second 'on' run at -verbosity 3 lists the atoms the rule re-perceives
(log line 'rev_anion_hyb_protonated: atom i (Z=.., n neighbours) hyb h -> 3'); only those lines are kept.
Cache: f120_sp/energies.json keyed by id|arm|binary md5 (f120_sp/ is not for commit).
usage: systemd-run --user --scope -p MemoryMax=16G python3 f120_run.py --new BIN [--jobs 4]
"""
import argparse, hashlib, json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f112_runner as R  # noqa: E402  (structure lists; R.GR = scripts/gmtkn55_reactions.py)

FROZEN = '/tmp/curcuma_frozen_f113'; FROZEN_MD5 = 'a8c2bedfe346a9b9dcbf4724a3e1e03c'
SP = f'{HERE}/f120_sp'
FLAG = '-gfnff.rev_anion_hyb_protonated'
Q5_EXTRA = ['PX13', 'WCPT18', 'G21EA', 'G21IP']
ARMS = {'frozen': ('frozen', ['-method', 'revgfnff']), 'off': ('new', ['-method', 'revgfnff']),
        'offx': ('new', ['-method', 'revgfnff', FLAG, 'false']), 'on': ('new', ['-method', 'revgfnff', FLAG, 'true']),
        'gfnff': ('new', ['-method', 'gfnff'])}
HYBLINE = re.compile(r'rev_anion_hyb_protonated: atom (\d+) \(Z=(\d+), (\d+) neighbours\) hyb (-?\d+) -> 3')


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


def structures():
    out = list(R.pa_structures()) + list(R.sentinel_structures()) + list(R.sentinel_structures(Q5_EXTRA))
    seen, uniq = set(), []
    for s in out:
        if s[0] not in seen: seen.add(s[0]); uniq.append(s)
    return uniq


def run_one(binary, args, xyz, q, u, tmp, verbose=False):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        shutil.copy(xyz, f'{d}/s.xyz')
        cmd = [binary, '-sp', 's.xyz', *args, '-charge', str(q), '-spin', str(u), '-verbosity', '3' if verbose else '0', '-no_bmt',
               '-threads', '1', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=1800)
        if verbose:
            return {'hyb': [list(map(int, m)) for m in HYBLINE.findall(re.sub(r'\x1b\[[0-9;]*m', '', p.stdout))], 'rc': p.returncode}
        if not os.path.exists(f'{d}/g.txt'): return {'E': None, 'md5': None, 'rc': p.returncode}
        txt = open(f'{d}/g.txt').read()
        m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt)
        return {'E': float(m.group(1)) if m else None, 'md5': md5(f'{d}/g.txt'), 'rc': p.returncode}
    except subprocess.TimeoutExpired:
        return {'E': None, 'md5': None, 'rc': 'timeout'}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--new', required=True); ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--arms', default=','.join(ARMS)); a = ap.parse_args()
    assert md5(FROZEN) == FROZEN_MD5
    bins = {'frozen': FROZEN, 'new': os.path.abspath(a.new)}; bmd5 = {k: md5(v)[:12] for k, v in bins.items()}
    os.makedirs(SP, exist_ok=True); tmp = tempfile.mkdtemp(dir=SP, prefix='_tmp')
    cp = f'{SP}/energies.json'; cache = json.load(open(cp)) if os.path.exists(cp) else {}
    S = structures(); arms = a.arms.split(',')
    todo = [(s, arm) for arm in arms for s in S if f'{s[0]}|{arm}|{bmd5[ARMS[arm][0]]}' not in cache]
    todo += [(s, 'on_v3') for s in S if s[2] < 0 and 'on' in arms and f'{s[0]}|on_v3|{bmd5["new"]}' not in cache]
    print(f'{len(S)} structures, arms {arms}, binaries {bmd5}; {len(todo)} runs to do', flush=True)

    def work(t):
        (sid, xyz, q, u), arm = t
        if arm == 'on_v3': return run_one(bins['new'], ARMS['on'][1], xyz, q, u, tmp, verbose=True)
        b, args = ARMS[arm]; return run_one(bins[b], args, xyz, q, u, tmp)
    with ThreadPoolExecutor(a.jobs) as ex:
        for k, (t, r) in enumerate(zip(todo, ex.map(work, todo))):
            arm = t[1]; key = f'{t[0][0]}|{arm}|{bmd5["new" if arm == "on_v3" else ARMS[arm][0]]}'
            cache[key] = r
            if k % 300 == 299:
                json.dump(cache, open(cp + '.tmp', 'w')); os.replace(cp + '.tmp', cp); print(f'  {k + 1}/{len(todo)}', flush=True)
    json.dump(cache, open(cp + '.tmp', 'w')); os.replace(cp + '.tmp', cp)
    json.dump({'binaries': bins, 'md5_12': bmd5, 'structures': [list(s) for s in S]}, open(f'{SP}/manifest.json', 'w'), indent=1)
    shutil.rmtree(tmp, ignore_errors=True)
    bad = [k for k, v in cache.items() if v.get('rc') not in (0,)]
    print(f'done; runs with nonzero rc or no energy: {len(bad)} {bad[:10]}')


if __name__ == '__main__':
    main()
