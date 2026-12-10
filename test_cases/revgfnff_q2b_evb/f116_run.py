#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 10, 2026, RWP-Q F1.16; AI-generated, machine-run only, not reviewed).
"""F1.16 base pass: one curcuma -sp per structure (797 = 109 PA species of f110_sp + 688 sentinel structures of F1.12),
frozen binary /tmp/curcuma_frozen_f113 (md5 a8c2bedf...), -method revgfnff (preset b2), -threads 1, -verbosity 3,
-gfnff.cache_topology false, -gfnff.dump_charges true, fresh directory per structure (f116_sp/<id>/, not for commit).
Verbosity 3 is needed for the per-atom dxi table, the neighbour counts and the term decomposition; energies are checked
against the known b2 numbers in f116_jacobian.py (no numerical path may depend on the print level).
Per structure kept: s.xyz, charges_dump_N*.json (last solve), out.log.gz; parsed fields in f116_sp/extract.json.
usage: systemd-run --user --scope -p MemoryMax=16G python3 f116_run.py [--jobs 4]
"""
import argparse, gzip, hashlib, json, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import f112_runner as R  # noqa: E402  (structure lists only; its BIN/corrected() are NOT used)

BIN = '/tmp/curcuma_frozen_f113'
MD5 = 'a8c2bedfe346a9b9dcbf4724a3e1e03c'
SP = f'{HERE}/f116_sp'
TERMS = ['Bond', 'Angle', 'Dihedral', 'Inversion', 'sTors', 'Dispersion', 'Repulsion (bonded)', 'Repulsion (nonbond)',
         'Coulomb', 'H-bonds', 'X-bonds', 'ATM (3-body)', 'BATM', 'OverCoord']


def strip(s):
    return re.sub(r'\x1b\[[0-9;]*m', '', s)


def parse(d, n):
    s = strip(gzip.open(f'{d}/out.log.gz', 'rt').read())
    r = {}
    m = re.search(r'Single Point Energy\s*=\s*(-?\d+\.\d+)\s*Eh', s)
    r['E'] = float(m.group(1)) if m else None
    dec = s.split('Energy Decomposition')[-1]
    for t in TERMS:
        mm = re.search(r'\[RESULT\]\s+' + re.escape(t) + r'\s+([+-]\d+\.\d+)', dec)
        r[t] = float(mm.group(1)) if mm else 0.0
    rows = re.findall(r'^\s+(\d+) \|\s+(\d+) \|\s+[\d.]+ \| (\S+)\s+\| (\S)\s+\|\s+([+-]\d+\.\d+) \|', s, re.M)[-n:]
    r['dxi_ok'] = [int(a) for a, *_ in rows] == list(range(n))
    r['dxi'] = [float(x[4]) for x in rows]; r['hyb_label'] = [x[2] for x in rows]; r['pi'] = [x[3] == 'Y' for x in rows]
    nb = re.findall(r'^\s+Atom (\d+): (\d+) neighbors', s, re.M)[-n:]
    r['nnb'] = [int(b) for a, b in nb] if [int(a) for a, b in nb] == list(range(n)) else None
    r['n_dump_saves'] = s.count('Charge dump saved')
    r['nfrag_log'] = [int(x) for x in re.findall(r'Detected (\d+) molecular fragments', s)]
    return r


def run_one(sid, xyz, q, u):
    d = f"{SP}/{sid.replace('/', '__')}"
    if os.path.exists(f'{d}/done'):
        return sid, json.load(open(f'{d}/done'))
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    shutil.copy(xyz, f'{d}/s.xyz')
    with open(f'{d}/out.log', 'w') as fo:
        p = subprocess.run([BIN, '-sp', 's.xyz', '-method', 'revgfnff', '-charge', str(q), '-spin', str(u), '-verbosity', '3',
                            '-no_bmt', '-threads', '1', '-gfnff.cache_topology', 'false', '-gfnff.dump_charges', 'true'],
                           cwd=d, stdout=fo, stderr=subprocess.STDOUT, timeout=1800)
    with open(f'{d}/out.log', 'rb') as fi, gzip.open(f'{d}/out.log.gz', 'wb') as fo:
        shutil.copyfileobj(fi, fo)
    os.remove(f'{d}/out.log')
    for f in os.listdir(d):
        if f not in ('s.xyz', 'out.log.gz') and not f.startswith('charges_dump_N'):
            os.remove(f'{d}/{f}')
    n = int(open(xyz).readline())
    r = parse(d, n); r.update({'rc': p.returncode, 'charge': q, 'uhf': u, 'n': n, 'dir': os.path.basename(d)})
    dumps = [f for f in os.listdir(d) if f.startswith('charges_dump_N')]
    r['dump'] = dumps[0] if dumps else None
    json.dump(r, open(f'{d}/done', 'w'))
    return sid, r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--jobs', type=int, default=4); a = ap.parse_args()
    md5 = hashlib.md5(open(BIN, 'rb').read()).hexdigest()
    assert md5 == MD5, md5
    os.makedirs(SP, exist_ok=True)
    structs = R.pa_structures() + R.sentinel_structures()
    print(f'{len(structs)} structures, binary {BIN} md5 {md5}', flush=True)
    out = {}
    with ThreadPoolExecutor(a.jobs) as ex:
        for k, (sid, r) in enumerate(ex.map(lambda s: run_one(*s), structs)):
            out[sid] = r
            if k % 100 == 99: print(f'  {k + 1}/{len(structs)}', flush=True)
    json.dump({'meta': {'binary': BIN, 'md5': md5, 'n': len(out)}, 'structures': out}, open(f'{SP}/extract.json', 'w'))
    bad = [k for k, r in out.items() if r['rc'] != 0 or r['E'] is None or not r['dxi_ok'] or r['dump'] is None or r['nnb'] is None]
    print(f'done: {len(out)}, problems {len(bad)}: {bad[:20]}')


if __name__ == '__main__':
    main()
