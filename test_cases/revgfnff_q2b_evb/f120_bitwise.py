#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 14, 2026, RWP-Q F1.20; AI-generated): switch-off bitwise gate of rev_anion_hyb_protonated.
"""usage: f120_bitwise.py REF_BIN NEW_BIN OUTDIR > f120_bitwise.out
-sp energy+gradient (md5 of the -dump_gradient file) on 5 library structures x 3 modes (b2, b2 react, gfnff), reference binary
without the flag against the new binary (a) without the flag, (b) with the flag false; and a 20 fs react MD (md5 of the
trajectory without the version tag) on 2 structures, reference vs new (absent, false, and true: neither structure has an anionic
lone-pair site, so true must be bitwise too). Pattern of test_cases/revgfnff_q5/q5_bitwise.py."""
import hashlib, os, re, shutil, subprocess, sys
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ref, new, out = sys.argv[1], sys.argv[2], sys.argv[3]
S = f'{REPO}/test_cases/structures'
STR = [('clusters/hydronium-water2.xyz', 1), ('clusters/ahb21-fluoride-water.xyz', -1), ('clusters/formic-acid-water.proton-transfer-ts.xyz', 0),
       ('small/methoxide.r2scan3c.xyz', -1), ('small/methanol.xyz', 0)]
REACT = ['-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true']
MODES = {'b2': [], 'b2_react': REACT, 'gfnff': None}
F = '-gfnff.rev_anion_hyb_protonated'


def run(b, xyz, q, args, tag, md=False, extra=()):
    d = f'{out}/{tag}'; shutil.rmtree(d, ignore_errors=True); os.makedirs(d); shutil.copy(xyz, f'{d}/s.xyz')
    if md:
        cmd = [b, '-md', 's.xyz', '-method', 'revgfnff', *REACT, '-charge', str(q), '-temperature', '600', '-maxtime', '20', '-md.time_step', '0.25',
               '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '4', '-seed', '42', '-threads', '1', '-no_bmt', '-md.rev_dt_cap', '0', *extra]
    else:
        meth = ['-method', 'gfnff'] if args is None else ['-method', 'revgfnff', *args]
        cmd = [b, '-sp', 's.xyz', *meth, *extra, '-charge', str(q), '-threads', '1', '-no_bmt', '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=1800)
    if md:
        f = [os.path.join(r, x) for r, _, fs in os.walk(d) for x in fs if x.endswith('.trj.xyz')]
        return hashlib.md5(re.sub(rb'\*\* Curcuma [^\n]*', b'', open(f[0], 'rb').read())).hexdigest()[:12] if f else f'FAIL rc={p.returncode}'
    return hashlib.md5(open(f'{d}/g.txt', 'rb').read()).hexdigest()[:12] if os.path.exists(f'{d}/g.txt') else f'FAIL rc={p.returncode}'


bad = 0
for x, q in STR:
    for m, a in MODES.items():
        b = os.path.basename(x)
        h0 = run(ref, f'{S}/{x}', q, a, f'ref_{b}_{m}')
        h1 = run(new, f'{S}/{x}', q, a, f'new_{b}_{m}')
        h2 = run(new, f'{S}/{x}', q, a, f'newf_{b}_{m}', extra=(F, 'false'))
        ok = h0 == h1 == h2 and not h0.startswith('FAIL'); bad += not ok
        print(f'{"SAME" if ok else "DIFF"} sp {b} {m}: ref {h0} new {h1} new+false {h2}', flush=True)
for x, q in STR[:2]:
    b = os.path.basename(x)
    h = [run(ref, f'{S}/{x}', q, [], f'ref_md_{b}', True)] + [run(new, f'{S}/{x}', q, [], f'new_md_{b}_{v}', True, () if v == 'abs' else (F, v))
                                                         for v in ('abs', 'false', 'true')]
    ok = len(set(h)) == 1 and not h[0].startswith('FAIL'); bad += not ok
    print(f'{"SAME" if ok else "DIFF"} react-md 20 fs {b}: ref {h[0]} new {h[1]} false {h[2]} true {h[3]}', flush=True)
print('bitwise failures:', bad)
