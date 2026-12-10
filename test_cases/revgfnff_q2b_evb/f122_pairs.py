#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 14, 2026, RWP-Q F1.22; AI-generated, machine-run only, not reviewed).
"""F1.22 ion pairs, zwitterion and multi-site anions: rev_anion_hyb_protonated by fragment (EEQ group) charge.

-sp -method revgfnff (b2) with the switch on and off, energy + gradient md5 (-dump_gradient), verbosity-3 pass for the atoms the
rule re-perceives. Cases (library structures of f122_build.py; charge placement: default = the reference fragment charges,
groups = a -gfnff.charge_groups file with the formal ion charges, ionpairs = -gfnff.charge_groups ionpairs):
  methoxide alone (q -1); methoxide + Na 6/12 A (q 0: default, groups); methoxide + NH4 6 A (default, ionpairs, groups);
  acetate + NH4 6 A (default, ionpairs); glycine zwitterion (default; groups NH3CH2 +1 / COO -1); ethanediolate q -2 and q -1.
Output: dE = E(on) - E(off) per case, ddE = dE(pair) - dE(methoxide alone) (kcal/mol), fired atoms, on == off bitwise flag.
usage: f122_pairs.py BIN OUTDIR > f122_pairs.out   (writes OUTDIR/f122_pairs.json; OUTDIR not for commit)
"""
import hashlib, json, os, re, shutil, subprocess, sys, tempfile
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
LIB = f'{REPO}/test_cases/structures'
K = 627.5094740631
B, OUT = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
FLAG = '-gfnff.rev_anion_hyb_protonated'
HYB = re.compile(r'rev_anion_hyb_protonated: atom (\d+) \(Z=(\d+), \d+ neighbours\) hyb (-?\d+) -> 3')


def groups(spec):
    return {'groups': [{'atoms': a, 'charge': q} for a, q in spec]}


CASES = [  # name, library file, charge, extra args, group file content or None
    ('meo', 'small/methoxide.r2scan3c.xyz', -1, [], None),
    ('meo_na6', 'clusters/methoxide-na-6a.xyz', 0, [], None),
    ('meo_na12', 'clusters/methoxide-na-12a.xyz', 0, [], None),
    ('meo_na6_groups', 'clusters/methoxide-na-6a.xyz', 0, [], groups([([0, 1, 2, 3, 4], -1.0), ([5], 1.0)])),
    ('meo_na12_groups', 'clusters/methoxide-na-12a.xyz', 0, [], groups([([0, 1, 2, 3, 4], -1.0), ([5], 1.0)])),
    ('meo_nh4', 'clusters/methoxide-ammonium-6a.xyz', 0, [], None),
    ('meo_nh4_ionpairs', 'clusters/methoxide-ammonium-6a.xyz', 0, ['-gfnff.charge_groups', 'ionpairs'], None),
    ('meo_nh4_groups', 'clusters/methoxide-ammonium-6a.xyz', 0, [], groups([([0, 1, 2, 3, 4], -1.0), ([5, 6, 7, 8, 9], 1.0)])),
    ('ac_nh4', 'clusters/acetate-ammonium-6a.xyz', 0, [], None),
    ('ac_nh4_ionpairs', 'clusters/acetate-ammonium-6a.xyz', 0, ['-gfnff.charge_groups', 'ionpairs'], None),
    ('gly_zw', 'small/glycine-zwitterion.xyz', 0, [], None),
    ('gly_zw_groups', 'small/glycine-zwitterion.xyz', 0, [], groups([([0, 1, 5, 6, 7, 8, 9], 1.0), ([2, 3, 4], -1.0)])),
    ('ed_m2', 'small/ethanediolate.xyz', -2, [], None),
    ('ed_m1', 'small/ethanediolate.xyz', -1, [], None),
]


def sp(name, xyz, q, extra, grp, on, verbose=False):
    d = tempfile.mkdtemp(dir=OUT); shutil.copy(f'{LIB}/{xyz}', f'{d}/s.xyz')
    args = list(extra)
    if grp is not None:
        json.dump(grp, open(f'{d}/groups.json', 'w')); args += ['-gfnff.charge_groups', 'groups.json']
    cmd = [B, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(q), *args, FLAG, 'true' if on else 'false', '-threads', '1',
           '-no_bmt', '-gfnff.cache_topology', 'false', '-verbosity', '3' if verbose else '0', '-dump_gradient', 'g.txt']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
    r = {'rc': p.returncode}
    if verbose:
        r['fired'] = sorted(set(tuple(map(int, m)) for m in HYB.findall(re.sub(r'\x1b\[[0-9;]*m', '', p.stdout))))
    elif os.path.exists(f'{d}/g.txt'):
        txt = open(f'{d}/g.txt').read(); m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt)
        r.update(E=float(m.group(1)) if m else None, md5=hashlib.md5(txt.encode()).hexdigest()[:12])
    shutil.rmtree(d, ignore_errors=True)
    return r


os.makedirs(OUT, exist_ok=True)
res = {}
for name, xyz, q, extra, grp in CASES:
    off, on, v = sp(name, xyz, q, extra, grp, False), sp(name, xyz, q, extra, grp, True), sp(name, xyz, q, extra, grp, True, True)
    res[name] = {'off': off, 'on': on, 'fired': [list(t) for t in v['fired']], 'dE': (on['E'] - off['E']) * K if on.get('E') is not None and off.get('E') is not None else None,
                 'bitwise': on.get('md5') == off.get('md5')}
ref = res['meo']['dE']
print(f'binary {B} md5 {hashlib.md5(open(B, "rb").read()).hexdigest()[:8]}')
print(f'{"case":18s} {"E off (Eh)":>16s} {"dE on-off":>10s} {"ddE vs meo":>10s} bitwise fired (atom, Z, hyb before)')
for k, r in res.items():
    dd = '' if r['dE'] is None or k == 'meo' or not k.startswith('meo') else f'{r["dE"] - ref:+10.4f}'
    print(f'{k:18s} {r["off"].get("E") or float("nan"):16.8f} {r["dE"] if r["dE"] is not None else float("nan"):+10.4f} {dd:>10s} {str(r["bitwise"]):7s} {r["fired"]}')
json.dump(res, open(f'{OUT}/f122_pairs.json', 'w'), indent=1)
