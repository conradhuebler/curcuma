#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 7, 2026, RWP-Q Q5; AI-generated): switch-off bitwise gate of two binaries.
"""usage: q5_bitwise.py REF_BIN NEW_BIN OUTDIR [extra flags for NEW only ...]
-sp energy+gradient (md5 of the dump) on 3 structures x 3 modes, and a 0.25 ps react MD (md5 of the trajectory without the version tag)."""
import hashlib, os, re, shutil, subprocess, sys
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ref, new, out = sys.argv[1], sys.argv[2], sys.argv[3]; extra = sys.argv[4:]
S = f'{REPO}/test_cases/structures'
def lib(p): return f'{S}/{p}'
STR = [('clusters/hydronium-water2.xyz', 1), ('clusters/ahb21-fluoride-water.xyz', -1), ('clusters/formic-acid-water.proton-transfer-ts.xyz', 0)]
REACT = ['-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true']
MODES = {'b2': [], 'b2_react': REACT, 'gfnff': None}
def run(b, xyz, q, args, tag, md=False):
    d = f'{out}/{tag}'; shutil.rmtree(d, ignore_errors=True); os.makedirs(d); shutil.copy(xyz, f'{d}/s.xyz')
    if md:
        cmd = [b, '-md', 's.xyz', '-method', 'revgfnff', *REACT, '-charge', str(q), '-temperature', '600', '-maxtime', '250', '-md.time_step', '0.25',
               '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '4', '-seed', '42', '-threads', '1', '-no_bmt', '-md.rev_dt_cap', '0', *args]
    else:
        meth = ['-method', 'gfnff'] if args is None else ['-method', 'revgfnff', *args]
        cmd = [b, '-sp', 's.xyz', *meth, '-charge', str(q), '-threads', '1', '-no_bmt', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=1800)
    if md:
        f = [os.path.join(r, x) for r, _, fs in os.walk(d) for x in fs if x.endswith('.trj.xyz')]
        return hashlib.md5(re.sub(rb'\*\* Curcuma [^\n]*', b'', open(f[0], 'rb').read())).hexdigest()[:12] if f else f'FAIL rc={p.returncode}'
    return hashlib.md5(open(f'{d}/g.txt', 'rb').read()).hexdigest()[:12] if os.path.exists(f'{d}/g.txt') else f'FAIL rc={p.returncode}'
bad = 0
for x, q in STR:
    for m, a in MODES.items():
        h0 = run(ref, lib(x), q, a, f'ref_{os.path.basename(x)}_{m}'); h1 = run(new, lib(x), q, None if a is None else a + extra, f'new_{os.path.basename(x)}_{m}')
        ok = h0 == h1 and not h0.startswith('FAIL'); bad += not ok
        print(f'{"SAME" if ok else "DIFF"} sp {os.path.basename(x)} {m}: {h0} {h1}', flush=True)
for x, q in STR[:2]:
    h0 = run(ref, lib(x), q, [], f'ref_md_{os.path.basename(x)}', True); h1 = run(new, lib(x), q, extra, f'new_md_{os.path.basename(x)}', True)
    ok = h0 == h1 and not h0.startswith('FAIL'); bad += not ok
    print(f'{"SAME" if ok else "DIFF"} react-md {os.path.basename(x)}: {h0} {h1}', flush=True)
print('bitwise failures:', bad)
