#!/usr/bin/env python3
# Claude Generated (Dec 5, 2026, RWP-Q Q2b; AI-generated, offline analysis, no src change).
"""Charge-state diabats of the Q0 SN2 structures for the offline EVB test.

Per structure (A1 TS, IRC-end complexes, symmetric stretch frames) three curcuma single points on the r2SCAN-3c geometry:
  dA   revgfnff b2, SOFT off, -gfnff.charge_groups {Nu atoms: -1, rest: 0}   (charge on the nucleophile side)
  dB   revgfnff b2, SOFT off, -gfnff.charge_groups {X  atoms: -1, rest: 0}   (charge on the leaving-group side)
  b2   revgfnff b2 (default preset), for the baseline
all with rev_charge_state_ref true and the Q2a T3 table given explicitly (rev_charge_state_ref_values), so E and the CSR
offset O are both parsed; E without CSR = E - O. Separated species (A1_ion, A1_mol): b2 with the same CSR.
Output: rows.json (name -> run results), cached per (variant, structure, args).
"""
import json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(f'{HERE}/../..')
sys.path.insert(0, f'{REPO}/scripts')
import q0_holdout as Q  # noqa: E402

Q0 = os.path.normpath(f'{REPO}/../_q0_orca')
BIN = f'{REPO}/release_m/curcuma'
T3 = open(f'{REPO}/test_cases/revgfnff_q2a_closure/spec_T3.txt').read().strip()
CSR = ['-gfnff.rev_charge_state_ref', 'true', '-gfnff.rev_charge_state_ref_values', T3]
ARGS = {
    'b2': ['-method', 'revgfnff', *CSR],
    'dA': ['-method', 'revgfnff', '-gfnff.rev_frag_soft_charge', 'false', *CSR],
    'dB': ['-method', 'revgfnff', '-gfnff.rev_frag_soft_charge', 'false', *CSR],
}


def run(variant, sym, xyz, charge, groups=None):
    d = tempfile.mkdtemp(prefix='q2b_', dir=f'{HERE}/_tmp')
    try:
        with open(f'{d}/s.xyz', 'w') as f:
            f.write(f'{len(sym)}\n\n' + ''.join(f'{s} {x:.10f} {y:.10f} {z:.10f}\n' for s, (x, y, z) in zip(sym, xyz)))
        args = list(ARGS[variant])
        if groups is not None:
            json.dump({'groups': groups}, open(f'{d}/g.json', 'w'))
            args += ['-gfnff.charge_groups', 'g.json']
        cmd = [BIN, '-sp', 's.xyz', *args, '-charge', str(charge), '-no_bmt', '-threads', '1', '-verbosity', '2']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=600)
        out = re.sub(r'\x1b\[[0-9;]*m', '', p.stdout + p.stderr)
        m = re.search(r'Single Point Energy = (-?\d+\.\d+) Eh', out)
        o = re.findall(r'rev_charge_state_ref: offset ([-+]\d+\.\d+) Eh', out)
        ot = re.findall(r'charge_state_ref total: offset ([-+]\d+\.\d+) Eh', out)
        res = {'rc': p.returncode, 'E': float(m.group(1)) if m else None,
               'O': float(ot[-1]) if ot else (float(o[-1]) if o else 0.0),
               'groups_ok': ('charge_groups ignored' not in out) if groups is not None else None,
               'groups_msg': re.findall(r'GFNFF charge_groups[^\n]*', out)[:2],
               'ens': re.findall(r'frag_charge_model ensemble: (\d+) fragments[^\n]*', out)[:1]}
        if m is None:
            res['tail'] = out[-500:]
        return res
    finally:
        shutil.rmtree(d, ignore_errors=True)


def structures():
    S = Q.collect_structures(Q0)
    jobs = []   # (key, variant, name, groups)
    for n, (sym, xyz, ch) in S.items():
        if n.startswith('BH76_'):
            continue
        if n.startswith('A1_ion_') or n.startswith('A1_mol_'):
            jobs.append((f'b2|{n}', 'b2', n, None)); continue
        if n.startswith('A1_ts_') or n.startswith('A1_cplx_'):
            tag = n.split('_', 2)[2]
            a, b = tag.split('_')[:2]
        elif n.startswith('SYM_'):
            a = b = n.split('_')[1]
        else:
            continue
        try:
            me, ca, cb = Q.ts_groups(sym, xyz, a, b)
        except (TypeError, IndexError):
            continue
        rest_A = sorted(set(range(len(sym))) - set(ca)); rest_B = sorted(set(range(len(sym))) - set(cb))
        gA = [{'atoms': ca, 'charge': -1.0}, {'atoms': rest_A, 'charge': 0.0}]
        gB = [{'atoms': cb, 'charge': -1.0}, {'atoms': rest_B, 'charge': 0.0}]
        # fallback (charged side + CH3 as one group) for structures whose perception cuts the exact group out of a fragment
        rest_Am = sorted(set(range(len(sym))) - set(ca) - set(me)); rest_Bm = sorted(set(range(len(sym))) - set(cb) - set(me))
        fA = [{'atoms': sorted(ca + me), 'charge': -1.0}, {'atoms': rest_Am, 'charge': 0.0}]
        fB = [{'atoms': sorted(cb + me), 'charge': -1.0}, {'atoms': rest_Bm, 'charge': 0.0}]
        jobs += [(f'b2|{n}', 'b2', n, None), (f'dA|{n}', 'dA', n, gA), (f'dB|{n}', 'dB', n, gB),
                 (f'fA|{n}', 'dA', n, fA), (f'fB|{n}', 'dB', n, fB)]
    return S, jobs


def main():
    os.makedirs(f'{HERE}/_tmp', exist_ok=True)
    S, jobs = structures()
    cpath = f'{HERE}/rows.json'
    cache = json.load(open(cpath)) if os.path.exists(cpath) else {}
    only = sys.argv[1] if len(sys.argv) > 1 else None
    todo = [j for j in jobs if j[0] not in cache and (only is None or only in j[2])]
    print(f'{len(S)} structures, {len(jobs)} jobs, {len(todo)} to run', flush=True)

    def work(j):
        key, v, n, g = j; sym, xyz, ch = S[n]; return key, run(v, sym, xyz, ch, g)
    with ThreadPoolExecutor(12) as ex:
        for k, (key, r) in enumerate(ex.map(work, todo)):
            cache[key] = r
            if k % 100 == 99:
                json.dump(cache, open(cpath, 'w'))
    json.dump(cache, open(cpath, 'w'))
    bad = [k for k, r in cache.items() if r['E'] is None or r.get('groups_ok') is False]
    print('failed or groups rejected:', len(bad), bad[:20])


if __name__ == '__main__':
    main()
