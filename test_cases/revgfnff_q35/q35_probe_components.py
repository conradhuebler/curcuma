#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q35 pre-registration; AI-generated, not for commit). Feasibility probe: bond-list
# components of the rev corner (CURCUMA_SHAREDUMP=1, b2, fresh topology, existing binary md5 eeaba8bb) for named structures;
# prints per component the formula, electron count parity at Qf = 0 and whether it holds an N4/O3 centre. Qf itself is
# not printed by any dump; Qf = 0 is assumed for neutral systems (every GFN-FF fragment of a neutral system has charge 0).
import os, re, shutil, subprocess, sys, tempfile
HERE = os.path.abspath(os.path.dirname(__file__)); REPO = os.path.abspath(HERE + '/../..')
BIN = HERE + '/curcuma_eeaba8bb'; Z = {'H': 1, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'S': 16, 'Cl': 17}
A5 = REPO + '/test_cases/revgfnff_pw_md/5a/orca/frames'


def orca_xyz(d):
    L = open(d + '/o.inp').read().splitlines(); i = [k for k, l in enumerate(L) if l.strip().startswith('* xyz')][0]; g = []
    for l in L[i + 1:]:
        if l.strip().startswith('*'): break
        g.append(l.strip())
    return g, int(L[i].split()[2])


def comps(name, geom, chg):
    d = tempfile.mkdtemp(dir=HERE + '/tmp')
    open(d + '/s.xyz', 'w').write(f'{len(geom)}\n\n' + '\n'.join(geom) + '\n')
    p = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(chg), '-verbosity', '1', '-no_bmt', '-threads', '1',
                        '-gfnff.cache_topology', 'false'], cwd=d, capture_output=True, text=True, env=dict(os.environ, CURCUMA_SHAREDUMP='1'))
    shutil.rmtree(d, ignore_errors=True)
    out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout)
    first = out.split('share dump:')[1] if 'share dump:' in out else ''
    first = first.split('share dump:')[0]
    bonds = [(int(a) - 1, int(b) - 1) for a, b in re.findall(r'share +\d+ +(\d+)- *(\d+)', first)]
    el = [g.split()[0] for g in geom]; n = len(el); adj = [[] for _ in range(n)]
    for a, b in bonds: adj[a].append(b); adj[b].append(a)
    comp = [-1] * n; nc = 0
    for s in range(n):
        if comp[s] >= 0: continue
        st = [s]; comp[s] = nc
        while st:
            x = st.pop()
            for y in adj[x]:
                if comp[y] < 0: comp[y] = nc; st.append(y)
        nc += 1
    print(f'{name}: charge {chg}, {len(bonds)} bonds, {nc} components')
    for c in range(nc):
        at = [i for i in range(n) if comp[i] == c]
        f = {}
        for i in at: f[el[i]] = f.get(el[i], 0) + 1
        ze = sum(Z[el[i]] for i in at)
        cen = [f'{el[i]}{i+1}' for i in at if (el[i] == 'N' and len(adj[i]) == 4) or (el[i] == 'O' and len(adj[i]) == 3)]
        print(f'   comp {c}: {"".join(k + str(v) for k, v in sorted(f.items()))} electrons(Qf=0) {ze} {"odd" if ze % 2 else "even"}, centres {cen}')


for k in sys.argv[1:]:
    if k.startswith('frame:'):
        g, chg = orca_xyz(f'{A5}/{k[6:]}_rks'); comps(k, g, chg)
    else:
        d = REPO + '/test_cases/GMTKN55-testset/' + k
        L = open(d + '/struc.xyz').read().splitlines(); nat = int(L[0].split()[0])
        chg = int(open(d + '/.CHRG').read().strip()) if os.path.exists(d + '/.CHRG') else 0
        comps(k, L[2:2 + nat], chg)
