#!/usr/bin/env python3
# Claude Generated (Dec 2026, RWP-Q Q54; AI-generated, machine-run only, not reviewed). Model -sp runs (gfnff, revgfnff b2, gfn2) on AB, A, B of all Q54 geometries -> q54_models.json
import json, os, re, subprocess, hashlib
from concurrent.futures import ThreadPoolExecutor
from q54_common import *
BIN = f'{HERE}/bin/curcuma'; METHODS = ['gfnff', 'revgfnff', 'gfn2']
def one(a):
    tag, part, m, sym, X = a; d = f'{HERE}/runs_models/{tag}/{part}_{m}'; os.makedirs(d, exist_ok=True); Q.write_xyz(f'{d}/in.xyz', sym, X, tag)
    p = subprocess.run([BIN, '-sp', 'in.xyz', '-method', m, '-verbosity', '2', '-threads', '1'], cwd=d, capture_output=True, text=True)
    t = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr); open(f'{d}/out.txt', 'w').write(t)
    E = re.findall(r'Final Energy:\s+(-?\d+\.\d+)', t); hb = re.findall(r'\[RESULT\]\s+H-bonds\s+([+-]\d+\.\d+)', t)
    return (tag, part, m), {'E': float(E[-1]) if E else None, 'E_HB': float(hb[-1]) if hb else None}
def main():
    tasks = []
    for tag in ALL:
        if not os.path.exists(geom(tag)): continue
        sym, X = Q.read_xyz(geom(tag)); n = len(sym) - 3
        for m in METHODS: tasks += [(tag, 'ab', m, sym, X), (tag, 'a', m, sym[:n], X[:n]), (tag, 'b', m, sym[n:], X[n:])]
    out = {}
    with ThreadPoolExecutor(4) as ex:
        for (tag, part, m), v in ex.map(one, tasks): out.setdefault(tag, {}).setdefault(m, {})[part] = v
    json.dump({'binary_md5': hashlib.md5(open(BIN, 'rb').read()).hexdigest(), 'runs': out}, open(f'{HERE}/q54_models.json', 'w'), indent=1)
    print(len(out), 'geometries,', sum(v['E'] is None for g in out.values() for mm in g.values() for v in mm.values()), 'runs without energy')
if __name__ == '__main__': main()
