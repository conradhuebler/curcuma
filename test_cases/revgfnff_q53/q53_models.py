#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q53; derived from q49_models.py; AI-generated, machine-run only, not reviewed).
"""Model -sp runs (gfnff plain, revgfnff default preset b2, gfn2) on AB, A, B of all Q53 geometries (rigid); fresh directory per run.
Per run: E, E_HB, E_XB, and the H-bond triples (acceptor element) when printed. -> q53_models.json"""
import json, os, re, subprocess, hashlib
from concurrent.futures import ThreadPoolExecutor
from q53_orca import HERE, geom_list, read_xyz, write_xyz, SYS
BIN = f'{HERE}/bin/curcuma'
METHODS = ['gfnff', 'revgfnff', 'gfn2']


def one(args):
    tag, part, m, sym, X = args
    d = f'{HERE}/runs_models/{tag}/{part}_{m}'; os.makedirs(d, exist_ok=True); write_xyz(f'{d}/in.xyz', sym, X, tag)
    p = subprocess.run([BIN, '-sp', 'in.xyz', '-method', m, '-verbosity', '2', '-threads', '1', '-no_bmt'], cwd=d, capture_output=True, text=True)
    t = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr); open(f'{d}/out.txt', 'w').write(t)
    E = re.findall(r'Final Energy:\s+(-?\d+\.\d+)', t) or re.findall(r'Single Point Energy = (-?\d+\.\d+)', t)
    g = lambda lab: (re.findall(r'\[RESULT\]\s+' + lab + r'\s+([+-]\d+\.\d+)', t) or [None])[-1]
    return (tag, part, m), {'E': float(E[-1]) if E else None, 'E_HB': float(g('H-bonds')) if g('H-bonds') else None, 'E_XB': float(g('X-bonds')) if g('X-bonds') else None}


def main():
    tasks = []
    for tag, p in geom_list():
        if not os.path.exists(p): continue
        sym, X = read_xyz(p); na = SYS[tag.rsplit('_', 1)[0]]['na']
        for m in METHODS: tasks += [(tag, 'ab', m, sym, X), (tag, 'a', m, sym[:na], X[:na]), (tag, 'b', m, sym[na:], X[na:])]
    out = {}
    with ThreadPoolExecutor(4) as ex:
        for (tag, part, m), v in ex.map(one, tasks): out.setdefault(tag, {}).setdefault(m, {})[part] = v
    json.dump({'binary_md5': hashlib.md5(open(BIN, 'rb').read()).hexdigest(), 'runs': out}, open(f'{HERE}/q53_models.json', 'w'), indent=1)
    print(len(out), 'geometries,', sum(v['E'] is None for g in out.values() for mm in g.values() for v in mm.values()), 'runs without energy')


if __name__ == '__main__':
    main()
