#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q35 pre-registration; AI-generated, not for commit). Feasibility probe: constructed
# onium-radical + partner pairs (partner 6 A away along -z, as M8/K1), neutral, -spin 0, single points b2 / en / off with the
# existing binary (md5 eeaba8bb), fresh topology. Shows which arms the parity route reaches; no variant evaluated.
import math, os, shutil, subprocess, tempfile, re
HERE = os.path.abspath(os.path.dirname(__file__)); REPO = os.path.abspath(HERE + '/../..'); BIN = HERE + '/curcuma_eeaba8bb'
K = 627.5095
h3o = ['O 0 0 0', 'H 0.9300 0 0.3200', 'H -0.4650 0.8054 0.3200', 'H -0.4650 -0.8054 0.3200']
s = 1.03 / math.sqrt(3); nh4 = ['N 0 0 0'] + [f'H {a*s:.5f} {b*s:.5f} {c*s:.5f}' for a, b, c in ((1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1))]
L = open(REPO + '/test_cases/GMTKN55-testset/WCPT18/ts6h2o/struc.xyz').read().splitlines()[2:14]
allyl = [L[i - 1] for i in (1, 2, 3, 4, 6, 10, 11, 12)]
ch3 = ['C 0 0 0', 'H 1.08 0 0', 'H -0.54 0.93531 0', 'H -0.54 -0.93531 0']
t = 1.24 / math.sqrt(3); bh4 = ['B 0 0 0'] + [f'H {a*t:.5f} {b*t:.5f} {c*t:.5f}' for a, b, c in ((1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1))]
oh = ['O 0 0 0', 'H 0.97 0 0']


def shift(frag, dz):
    out = []
    for l in frag:
        p = l.split(); out.append(f'{p[0]} {float(p[1]):.6f} {float(p[2]):.6f} {float(p[3]) + dz:.6f}')
    return out


CASES = {'P2 H3O+C3H5': h3o + shift(allyl, -6.0), 'P3 NH4+C3H5': nh4 + shift(allyl, -6.0), 'P4 NH4+CH3': nh4 + shift(ch3, -6.0),
         'P5 NH4+BH4': nh4 + shift(bh4, -6.0), 'P6 H3O+CH3': h3o + shift(ch3, -6.0), 'C1 NH4+OH (en partner)': nh4 + shift(oh, -6.0),
         'N1 NH4+H': nh4 + ['H 0 0 -6.0']}
ARMS = {'b2': [], 'en': ['-gfnff.rev_share_onium_counterion', 'true'], 'off': ['-gfnff.rev_share_onium_rule', 'false']}
os.makedirs(HERE + '/tmp', exist_ok=True)
print('case: E(b2)-E(off), E(en)-E(off) kcal/mol [kJ/mol]; parity route active in b2 if first != 0')
for name, g in CASES.items():
    E = {}
    for a, fl in ARMS.items():
        d = tempfile.mkdtemp(dir=HERE + '/tmp'); open(d + '/s.xyz', 'w').write(f'{len(g)}\n\n' + '\n'.join(g) + '\n')
        subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', *fl, '-charge', '0', '-spin', '0', '-verbosity', '0', '-no_bmt',
                        '-threads', '1', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt'], cwd=d, capture_output=True, text=True)
        txt = open(d + '/g.txt').read() if os.path.exists(d + '/g.txt') else ''
        m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt); E[a] = float(m.group(1)) if m else float('nan')
        shutil.rmtree(d, ignore_errors=True)
    x, y = (E['b2'] - E['off']) * K, (E['en'] - E['off']) * K
    print(f'  {name:24s} b2-off {x:+9.2f} [{x*4.184:+8.1f}]   en-off {y:+9.2f} [{y*4.184:+8.1f}]')
