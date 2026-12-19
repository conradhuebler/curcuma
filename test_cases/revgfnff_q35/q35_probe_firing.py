#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q35 pre-registration; AI-generated, not for commit). Feasibility probe only: over the
# 975 scorecard structures (f120_run.structures()) single points with the existing binary (md5 eeaba8bb) in three arms
# b2 / en (Q34 switch on) / off (onium rule off), -threads 1, 2 workers, fresh topology. Records energy and the GFN-FF fragment
# count. "fires" = b2 != off (the onium rule changes the energy); a firing structure with nfrag >= 2 is where a parity route
# can act. No variant is evaluated here.
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.abspath(os.path.dirname(__file__)); REPO = os.path.abspath(HERE + '/../..'); TC = REPO + '/test_cases'
for p in (TC + '/revgfnff_q2b_evb', REPO + '/scripts', TC + '/revgfnff_q6', TC + '/revgfnff_q7', TC + '/revgfnff_q8'):
    sys.path.insert(0, p)
import f120_run as F
BIN = HERE + '/curcuma_eeaba8bb'
ARMS = {'b2': [], 'en': ['-gfnff.rev_share_onium_counterion', 'true'], 'off': ['-gfnff.rev_share_onium_rule', 'false']}
NF = re.compile(r'nfrag=(\d+)')
os.makedirs(HERE + '/tmp', exist_ok=True)


def one(job):
    key, xyz, q, u, arm = job
    d = tempfile.mkdtemp(dir=HERE + '/tmp')
    try:
        shutil.copy(xyz, d + '/s.xyz')
        cmd = [BIN, '-sp', 's.xyz', '-method', 'revgfnff', *ARMS[arm], '-charge', str(q), '-spin', str(u), '-verbosity', '1',
               '-no_bmt', '-threads', '1', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        txt = open(d + '/g.txt').read() if os.path.exists(d + '/g.txt') else ''
        m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt)
        nf = NF.findall(p.stdout)
        return key, arm, (float(m.group(1)) if m else None), (int(nf[0]) if nf else None)
    finally:
        shutil.rmtree(d, ignore_errors=True)


st = F.structures()
jobs = [(s[0], s[1], s[2], s[3], a) for s in st for a in ARMS]
with ThreadPoolExecutor(2) as ex: res = list(ex.map(one, jobs))
out = {}
for key, arm, e, nf in res:
    out.setdefault(key, {})[arm] = e; out[key]['nfrag'] = nf if nf is not None else out[key].get('nfrag')
for s in st: out[s[0]]['charge'] = s[2]; out[s[0]]['uhf'] = s[3]
json.dump(out, open(HERE + '/q35_probe_firing.json', 'w'), indent=0)
K = 627.5095
print('structures', len(st), 'missing', sum(1 for k, v in out.items() if None in (v['b2'], v['en'], v['off'])))
for lab, sel in (('neutral', lambda v: v['charge'] == 0), ('charged', lambda v: v['charge'] != 0)):
    S = {k: v for k, v in out.items() if sel(v) and None not in (v['b2'], v['en'], v['off'])}
    fire = [k for k, v in S.items() if abs(v['b2'] - v['off']) > 1e-10]
    fire2 = [k for k in fire if (S[k]['nfrag'] or 1) >= 2]
    en_ch = [k for k, v in S.items() if abs(v['b2'] - v['en']) > 1e-10]
    print(f'{lab}: n {len(S)}, rule fires {len(fire)}, of these nfrag>=2 {len(fire2)}, en changes {len(en_ch)}')
    print('  fires & nfrag>=2:', ' '.join(sorted(fire2)))
    print('  en changes:', ' '.join(f'{k}({(S[k]["en"]-S[k]["b2"])*K:+.2f})' for k in en_ch))
