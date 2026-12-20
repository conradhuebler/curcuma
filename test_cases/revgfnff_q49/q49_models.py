#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q49; AI-generated, machine-run only, not reviewed).
"""Model -sp runs of the Q49 geometries (gfnff, revgfnff b2, gfn2) on AB, A, B (rigid, complex geometry); fresh directory per run. -> q49_models.json
E and E_HB (Eh) per run; E_int = E(AB) - E(A) - E(B)."""
import json, os, re, subprocess, hashlib
from concurrent.futures import ThreadPoolExecutor
from q49_orca import HERE, geom_list, read_xyz, write_xyz
BIN = f'{HERE}/bin/curcuma'
METHODS = ['gfnff', 'revgfnff', 'gfn2']


def one(args):
    tag, part, m, sym, X = args
    d = f'{HERE}/runs_models/{tag}/{part}_{m}'; os.makedirs(d, exist_ok=True); write_xyz(f'{d}/in.xyz', sym, X, tag)
    p = subprocess.run([BIN, '-sp', 'in.xyz', '-method', m, '-verbosity', '2', '-threads', '1'], cwd=d, capture_output=True, text=True)
    t = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr); open(f'{d}/out.txt', 'w').write(t)
    E = re.findall(r'Final Energy:\s+(-?\d+\.\d+)', t); hb = re.findall(r'\[RESULT\]\s+H-bonds\s+([+-]\d+\.\d+)', t)
    return (tag, part, m), {'E': float(E[-1]) if E else None, 'E_HB': float(hb[-1]) if hb else None}


def main():
    tasks = []
    for tag, p in geom_list():
        if not os.path.exists(p): continue
        sym, X = read_xyz(p); n = len(sym) - 3
        for m in METHODS:
            tasks += [(tag, 'ab', m, sym, X), (tag, 'a', m, sym[:n], X[:n]), (tag, 'b', m, sym[n:], X[n:])]
    out = {}
    with ThreadPoolExecutor(4) as ex:
        for (tag, part, m), v in ex.map(one, tasks): out.setdefault(tag, {}).setdefault(m, {})[part] = v
    json.dump({'binary_md5': hashlib.md5(open(BIN, 'rb').read()).hexdigest(), 'runs': out}, open(f'{HERE}/q49_models.json', 'w'), indent=1)
    print(len(out), 'geometries,', sum(v['E'] is None for g in out.values() for mm in g.values() for v in mm.values()), 'runs without energy')


if __name__ == '__main__':
    main()
