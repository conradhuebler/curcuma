#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q48; AI-generated, machine-run only, not reviewed).
"""Q48 K1 / K1b / bitwise gate: revgfnff b2 dense vs thin EEQ (test_cases/revgfnff_q48/PREREG.md).

Modes:
  equiv  : per structure two runs of NEW, dense (-gfnff.solve_method cholesky) and thin (ppcg + eeq_matrix_free,
           eeq_ppcg_tol 1e-12), optional extra flags (--extra), compare E, gradient, Phase-2 charges of the last solve.
  bitwise: per structure NEW and REF with no solver flags, md5 of the -dump_gradient file.
Structures: 975 of test_cases/revgfnff_q2b_evb/f120_run.structures() (revgfnff main checkout, --root) and/or the 20
ion / fragment structures of the PREREG (--set ions|score|score10|all).
usage: q48_k1.py --new BIN [--ref BIN] --root MAIN --q48runs DIR --mode equiv|bitwise --set all [--extra "-gfnff.x y"]
"""
import argparse, json, os, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.abspath(os.path.join(HERE, '..', 'structures'))
IONS = [('ahb21-chloride-water', 'clusters', -1), ('ahb21-fluoride-water', 'clusters', -1), ('amide-water30', 'clusters', -1),
        ('chloride-ch3cl.sn2-ts', 'clusters', -1), ('chloride-water.pt-scan-r1.05', 'clusters', -1),
        ('chloride-water.pt-scan-r1.55', 'clusters', -1), ('fluoride-ch3cl.sn2-complex', 'clusters', -1),
        ('hydronium-water.hh0.60', 'clusters', 1), ('hydronium-water.hh1.00', 'clusters', 1), ('hydronium-water2', 'clusters', 1),
        ('hydroxide-water30', 'clusters', -1), ('methylamide-water25', 'clusters', -1),
        ('nh3-hydroxide-water6.gfn2-scan0', 'clusters', -1), ('water27-ohm-h2o6', 'clusters', -1),
        ('pdmaema-ab2-h2-water24-cl2.grad-defect', 'clusters', 0), ('pdmaema-ab2-h2.polymerbuild', 'large', 2),
        ('c2h2f4-h-bridged.parel', 'small', 1), ('ethanediolate', 'small', -2)]
DENSE = ['-gfnff.solve_method', 'cholesky']
THIN = ['-gfnff.solve_method', 'ppcg', '-gfnff.eeq_matrix_free', 'true', '-gfnff.eeq_ppcg_tol', '1e-12']


def ion_structures(q48runs):
    out = [(i, f'{LIB}/{d}/{i}.xyz', q, 0) for i, d, q in IONS]
    out += [('water167_h3o', f'{q48runs}/structs/water167_h3o.xyz', 1, 0), ('water167_cl', f'{q48runs}/structs/water167_cl.xyz', -1, 0),
            ('water167_sn2ts', f'{q48runs}/structs/water167_sn2ts.xyz', -1, 0)]
    return out


def run(binary, args, xyz, q, u, tmp, v3=False):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        shutil.copy(xyz, f'{d}/s.xyz')
        cmd = [binary, '-sp', 's.xyz', '-method', 'revgfnff', *args, '-charge', str(q), '-spin', str(u),
               '-verbosity', '3' if v3 else '0', '-no_bmt', '-threads', '1', '-gfnff.cache_topology', 'false',
               '-dump_gradient', 'g.txt', '-eeq_solver.dump_charges', 'true']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=3600)
        res = {'rc': p.returncode, 'txt': None, 'q': None}
        if v3:
            res['soft'] = len(re.findall(r'rev_frag_soft_charge: contact', p.stdout + p.stderr))
        if os.path.exists(f'{d}/g.txt'):
            res['txt'] = open(f'{d}/g.txt').read()
        dumps = [f for f in os.listdir(d) if f.startswith('charges_dump_N')]
        if dumps:
            res['q'] = [a['q_phase2'] for a in json.load(open(f'{d}/{dumps[0]}'))['atoms']]
        return res
    except subprocess.TimeoutExpired:
        return {'rc': 'timeout', 'txt': None, 'q': None}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def parse(txt):
    m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', txt)
    g = []
    for l in txt.splitlines():
        if l.startswith('#') or not l.strip():
            continue
        try:
            g += [float(x) for x in l.split()[-3:]]
        except ValueError:
            pass
    return (float(m.group(1)) if m else None), g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--new', required=True); ap.add_argument('--ref'); ap.add_argument('--root', required=True)
    ap.add_argument('--q48runs', required=True); ap.add_argument('--mode', default='equiv')
    ap.add_argument('--set', default='all'); ap.add_argument('--extra', default='')
    ap.add_argument('--jobs', type=int, default=6); ap.add_argument('--out', default='q48_k1.json')
    ap.add_argument('--soft', action='store_true', help='extra verbosity-3 dense run to count soft-charge contacts')
    a = ap.parse_args()
    sys.path.insert(0, os.path.join(a.root, 'test_cases', 'revgfnff_q2b_evb'))
    st = []
    if a.set in ('all', 'score', 'score10'):
        import f120_run as F  # noqa: E402
        sc = F.structures()
        st += sc[::10] if a.set == 'score10' else sc
    if a.set in ('all', 'ions', 'score10'):
        st += ion_structures(os.path.abspath(a.q48runs))
    extra = a.extra.split()
    tmp = tempfile.mkdtemp(prefix='q48k1_')
    if a.mode == 'bitwise':
        arms = {'ref': (os.path.abspath(a.ref), extra), 'new': (os.path.abspath(a.new), extra)}
    else:
        arms = {'dense': (os.path.abspath(a.new), DENSE + extra), 'thin': (os.path.abspath(a.new), THIN + extra)}
    jobs = [(s, arm) for s in st for arm in arms]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: run(arms[j[1]][0], arms[j[1]][1], j[0][1], j[0][2], j[0][3], tmp), jobs))
    soft = {}
    if a.soft:
        with ThreadPoolExecutor(a.jobs) as ex:
            sres = list(ex.map(lambda s: run(arms['dense'][0], arms['dense'][1], s[1], s[2], s[3], tmp, True), st))
        soft = {s[0]: r.get('soft', 0) for s, r in zip(st, sres)}
    by = {}
    for (s, arm), r in zip(jobs, res):
        by.setdefault(s[0], {})[arm] = r
    a1, a2 = list(arms)
    out = {'mode': a.mode, 'extra': a.extra, 'n': len(st), 'rows': [], 'failed': []}
    eq = 0
    for sid, v in by.items():
        r1, r2 = v[a1], v[a2]
        if r1['txt'] is None or r2['txt'] is None:
            out['failed'].append({'id': sid, 'rc1': r1['rc'], 'rc2': r2['rc']}); continue
        if a.mode == 'bitwise':
            if r1['txt'] == r2['txt']:
                eq += 1
            else:
                e1, g1 = parse(r1['txt']); e2, g2 = parse(r2['txt'])
                out['rows'].append({'id': sid, 'dE': e2 - e1, 'dg': max(abs(x - y) for x, y in zip(g1, g2))})
            continue
        e1, g1 = parse(r1['txt']); e2, g2 = parse(r2['txt'])
        dq = max((abs(x - y) for x, y in zip(r1['q'], r2['q'])), default=0.0) if r1['q'] and r2['q'] else None
        out['rows'].append({'id': sid, 'dE': e2 - e1, 'dg': max((abs(x - y) for x, y in zip(g1, g2)), default=0.0),
                            'dq': dq, 'soft': soft.get(sid)})
    if a.mode == 'bitwise':
        out['equal'] = eq
        print(f'bitwise: equal {eq}, differ {len(out["rows"])}, failed {len(out["failed"])}')
    else:
        rows = out['rows']
        mx = lambda k: max((abs(r[k]) for r in rows if r[k] is not None), default=0.0)
        out['max'] = {'dE': mx('dE'), 'dg': mx('dg'), 'dq': mx('dq')}
        bad = [r for r in rows if abs(r['dE']) > 1e-8 or r['dg'] > 1e-7 or (r['dq'] is not None and r['dq'] > 1e-6)]
        out['over_limit'] = bad
        out['no_charges'] = sum(1 for r in rows if r['dq'] is None)
        out['soft_active'] = sum(1 for k, n in soft.items() if n) if soft else None
        print(f"equiv {a.extra or 'b2'}: n={len(rows)} failed={len(out['failed'])} max|dE|={out['max']['dE']:.2e} "
              f"max|dg|={out['max']['dg']:.2e} max|dq|={out['max']['dq']:.2e} over_limit={len(bad)} "
              f"no_charges={out['no_charges']} soft_active={out['soft_active']}")
    json.dump(out, open(a.out, 'w'), indent=1)
    shutil.rmtree(tmp, ignore_errors=True)


if __name__ == '__main__':
    main()
