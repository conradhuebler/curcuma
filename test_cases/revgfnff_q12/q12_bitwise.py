#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 18, 2026, RWP8 Q12; AI-generated, machine-tested only; copy of q12_bitwise.py with the Q12 switch).
"""Switch-off md5 gate of react_contact_window_pair (docs/REV_GFNFF_Q12_PAIR_CONTACT_WINDOW_2026-12-18.md).

G1  975 structures of F1.20/F1.22 (test_cases/revgfnff_q2b_evb/f120_run.structures(), run_one: -sp, md5 of the
    -dump_gradient file), -method revgfnff: reference binary == new binary (switch absent) == new binary with the switch
    true (static single points never enter the react code, so the switch must not change them either)
G2  5 structures x 3 modes (b2 -sp, b2 react -sp, gfnff -sp): reference == new (absent) == new (switch false explicit);
    the value true is printed as information (a react -sp may start a transition the scale changes)
G3  react MD (q5_bitwise protocol, 600 K csvr, dt 0.25 fs, seed 42) on 2 structures, 20 fs and 250 fs: reference == new
    (absent) == new (switch false explicit); trajectory md5 without the version tag
usage: systemd-run --user --scope -p MemoryMax=16G python3 q12_bitwise.py --ref REF --new NEW [--jobs 6] [--out DIR]
"""
import argparse, hashlib, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q2b_evb'))
import f120_run as F  # noqa: E402

S = f'{REPO}/test_cases/structures/clusters'
FLAG = '-gfnff.react_contact_window_pair'
REACT = ['-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true']
STR5 = [('hydronium-water2.xyz', 1), ('ahb21-fluoride-water.xyz', -1), ('formic-acid-water.proton-transfer-ts.xyz', 0),
        ('water27-ohm-h2o6.xyz', -1), ('nh3-hydroxide-water6.gfn2-scan0.xyz', -1)]
MODES = {'b2': ['-method', 'revgfnff'], 'b2_react': ['-method', 'revgfnff', *REACT], 'gfnff': ['-method', 'gfnff']}


def md_hash(b, xyz, q, maxtime, extra, tmp):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        shutil.copy(xyz, f'{d}/s.xyz')
        cmd = [b, '-md', 's.xyz', '-method', 'revgfnff', *REACT, '-charge', str(q), '-temperature', '600', '-maxtime', str(maxtime),
               '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-md.dump_frequency', '4', '-seed', '42',
               '-threads', '1', '-no_bmt', '-md.rev_dt_cap', '0', '-md.no_restart', *extra]
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=3600)
        f = [os.path.join(r, x) for r, _, fs in os.walk(d) for x in fs if x.endswith('.trj.xyz')]
        return hashlib.md5(re.sub(rb'\*\* Curcuma [^\n]*', b'', open(f[0], 'rb').read())).hexdigest() if f else f'FAIL rc={p.returncode}'
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ref', required=True); ap.add_argument('--new', required=True)
    ap.add_argument('--jobs', type=int, default=6); ap.add_argument('--out', default=f'{HERE}/bitwise')
    a = ap.parse_args()
    ref, new = os.path.abspath(a.ref), os.path.abspath(a.new)
    os.makedirs(a.out, exist_ok=True)
    tmp = tempfile.mkdtemp(dir=a.out, prefix='_tmp')
    ok = True
    # G1
    st = F.structures()
    arms = [('ref', ref, ['-method', 'revgfnff']), ('new', new, ['-method', 'revgfnff']), ('on', new, ['-method', 'revgfnff', FLAG, 'true'])]
    jobs = [(s, arm, b, args) for s in st for arm, b, args in arms]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: (j[0][0], j[1], F.run_one(j[2], j[3], j[0][1], j[0][2], j[0][3], tmp)['md5']), jobs))
    by = {}
    for sid, arm, h in res:
        by.setdefault(sid, {})[arm] = h
    n_eq = sum(1 for v in by.values() if v['ref'] is not None and v['ref'] == v['new'] == v['on'])
    bad = [k for k, v in by.items() if not (v['ref'] is not None and v['ref'] == v['new'] == v['on'])]
    print(f'G1: {len(by)} structures, ref == new == on: {n_eq}, different or failed: {len(bad)} {bad[:10]}')
    ok &= not bad
    # G2
    n2 = 0; b2 = []
    for x, q in STR5:
        for m, args in MODES.items():
            h = [F.run_one(b, ar, f'{S}/{x}', q, 1, tmp)['md5'] for b, ar in ((ref, args), (new, args), (new, args + [FLAG, 'false']))]
            h_on = F.run_one(new, args + [FLAG, 'true'], f'{S}/{x}', q, 1, tmp)['md5']
            print(f'G2 info: {x} {m}: true {"equal" if h_on == h[1] else "differs"}')
            n2 += 1
            if not (h[0] is not None and h[0] == h[1] == h[2]):
                b2.append((x, m, h))
    print(f'G2: {n2} single points (5 structures x 3 modes), all three equal: {n2 - len(b2)}, different: {b2}')
    ok &= not b2
    # G3
    b3 = []
    for x, q in STR5[:2]:
        for t in (20, 250):
            h = [md_hash(b, f'{S}/{x}', q, t, ex_, tmp) for b, ex_ in ((ref, []), (new, []), (new, [FLAG, 'false']))]
            print(f'G3: {x} {t} fs: {h[0][:12]} {h[1][:12]} {h[2][:12]}')
            if not (h[0] == h[1] == h[2] and not h[0].startswith('FAIL')):
                b3.append((x, t))
    ok &= not b3
    shutil.rmtree(tmp, ignore_errors=True)
    print('ALL EQUAL' if ok else 'DIFFERENCES FOUND')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
