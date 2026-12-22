#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q59; AI-generated, machine-run only, not reviewed).
"""Q59: CPU vs CUDA parity of the revgfnff hybrid with the ABI-55 plugin.

Method of docs/REV_GFNFF_GPU.md section 10: per structure one `-sp -batch true -batch_reuse_topology true -gradient true`
run with two frames (frame 0 = input, frame 1 = every coordinate displaced by a seeded uniform +-0.02 A), because a plain
single point on the GPU reuses the host set-up charges and never runs the device EEQ; frame 1 does.
Per structure and arm three runs: CPU, `-gpu cuda -gpu_strict false`, `-gpu cuda -gpu_strict true`; 1 thread each
(another agent runs CPU MD; budget <= 2 threads), -verbosity 1 (hybrid announcement and fallback summary are visible).
Output: q59_parity.json (per structure/arm: max |dE|, max |dg| CPU-GPU over both frames, acts vs B0 on the CPU,
fallback lines, hybrid announced, strict exit code) and a table on stdout.
usage: python3 q59_parity.py BIN [--jobs 2]
"""
import argparse, json, os, random, re, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + '/../..')
sys.path.insert(0, ROOT + '/test_cases/revgfnff_q2b_evb')
import f120_run as F  # noqa: E402  (975 structures of the scorecard)

METALS = set('Li Be Na Mg Al K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Cs Ba La Hf Ta W '
             'Re Os Ir Pt Au Hg Tl Pb Bi'.split())
REACT = [('react/ch3nh_m', ROOT + '/test_cases/revgfnff_q15/frames/ch3nh_m.xyz', -1, 0),
         ('react/h3o_w30', ROOT + '/test_cases/revgfnff_q7/structs/h3o_w30.xyz', 1, 0),
         ('react/cl_w30', ROOT + '/test_cases/revgfnff_q7/structs/cl_w30.xyz', -1, 0),
         ('react/clch3cl_sn2ts', ROOT + '/test_cases/structures/clusters/chloride-ch3cl.sn2-ts.xyz', -1, 0)]
G = '-gfnff.'
RV = ['-method', 'revgfnff']
RCT = [G + 'topology_mode', 'react', G + 'rev_gpu_react', 'true', G + 'eeq_phase2_reg', 'false']
THIN = [G + 'solve_method', 'ppcg', G + 'eeq_matrix_free', 'true']
ARMS = {
    'PLAIN': ['-method', 'gfnff'],
    'B0': RV,
    'skiph_off': RV + [G + 'rev_well_tail_match_skip_h', 'false'],
    'anion_hyb': RV + [G + 'rev_anion_hyb_protonated', 'true'],
    'react': RV + RCT,
    'thin_b0': RV + THIN,
    'thin_plain': ['-method', 'gfnff'] + THIN,
    'thin_soft': RV + THIN + [G + 'rev_frag_soft_charge', 'true', G + 'rev_frag_soft_scope', 'all'],
    'thin_c14': RV + THIN + [G + 'coulomb_14_oo_scale', '0.9'],
    'counterion': RV + [G + 'frag_charge_model', 'ensemble', G + 'frag_charge_counterion', 'true'],
    'hb_basicity': RV + [G + 'hb_basicity_scale', 'N:0.5'],
    'pair_rep': RV + [G + 'pair_repulsion', 'O-H:56350:4.3'],
    'xbond_off': RV + [G + 'xbond', 'false'],
    'hb_scale_cross': RV + [G + 'pair_repulsion_region', '1-5', G + 'hb_scale_cross', '0.8'],
    'PLAIN_ref': ['-method', 'gfnff', G + 'frag_charge_model', 'reference'],  # post hoc
    'B0_ref': RV + [G + 'frag_charge_model', 'reference'],  # post hoc
    'dev_d4_compact': RV + [G + 'dev_d4_compact', '1'],
}
THREADS = 1
ANSI = re.compile(r'\x1b\[[0-9;]*m')


def read_frame0(path):
    L = open(path).read().splitlines(); n = int(L[0].split()[0])
    return [(l.split()[0], *map(float, l.split()[1:4])) for l in L[2:2 + n]]


def pick16():
    S = [s for s in F.structures()]
    rnd = random.Random(45); cand = {0: [], -1: [], 1: []}
    for s in S:
        at = read_frame0(s[1])
        if len(at) < 5 or any(a[0] in METALS for a in at) or s[3] != 0: continue
        cand[(s[2] > 0) - (s[2] < 0)].append(s)
    out = []
    for q, k in ((0, 6), (-1, 5), (1, 5)):
        c = sorted(cand[q], key=lambda s: s[0]); rnd.shuffle(c)
        sets = set(); pick = []
        for s in c:  # one structure per subset first, for spread
            if s[0].split('/')[0] in sets: continue
            sets.add(s[0].split('/')[0]); pick.append(s)
            if len(pick) == k: break
        for s in c:  # fill up when fewer subsets than k
            if len(pick) == k: break
            if s not in pick: pick.append(s)
        out += pick
    return out


def write2(at, path, seed):
    rnd = random.Random(seed); n = len(at)
    with open(path, 'w') as f:
        for fr in (0, 1):
            f.write(f'{n}\nframe {fr}\n')
            for e, x, y, z in at:
                d = [rnd.uniform(-0.02, 0.02) for _ in range(3)] if fr else [0, 0, 0]
                f.write(f'{e} {x + d[0]:.10f} {y + d[1]:.10f} {z + d[2]:.10f}\n')


def run(binary, xyz, q, u, args, mode, tmp):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        shutil.copy(xyz, d + '/p.xyz')
        cmd = [binary, '-sp', 'p.xyz', *args, '-charge', str(q), '-spin', str(u), '-batch', 'true', '-batch_out', 'p.jsonl',
               '-batch_reuse_topology', 'true', '-gradient', 'true', '-no_bmt', '-threads', str(THREADS), '-verbosity', '1',
               G + 'cache_topology', 'false']
        if mode != 'cpu': cmd += ['-gpu', 'cuda', '-gpu_strict', 'true' if mode == 'strict' else 'false']
        p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=3600)
        out = ANSI.sub('', p.stdout + p.stderr)
        fr = [json.loads(l) for l in open(d + '/p.jsonl')] if os.path.exists(d + '/p.jsonl') else []
        fb = [l.strip() for l in out.splitlines() if re.search(r'^\S*\s+\d+ x \S+', l) or 'gpu_strict: GPU fallback' in l
              or 'GPU fallbacks during' in l]
        hyb = sum(1 for l in out.splitlines() if 'hybrid' in l.lower())
        return {'rc': p.returncode, 'frames': fr, 'fb': fb, 'hyb': hyb, 'gputot': sum(1 for f in fr if 'GPU_Total' in json.dumps(f))}
    except subprocess.TimeoutExpired:
        return {'rc': 'timeout', 'frames': [], 'fb': [], 'hyb': 0, 'gputot': 0}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def diff(a, b):
    if len(a) != 2 or len(b) != 2 or any('energy_eh' not in f or 'gradient_eh_ang' not in f for f in a + b): return None, None
    de = max(abs(x['energy_eh'] - y['energy_eh']) for x, y in zip(a, b))
    dg = max(abs(gx - gy) for x, y in zip(a, b) for rx, ry in zip(x['gradient_eh_ang'], y['gradient_eh_ang'])
             for gx, gy in zip(rx, ry))
    return de, dg


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('binary'); ap.add_argument('--jobs', type=int, default=2)
    ap.add_argument('--arms', default=','.join(ARMS)); ap.add_argument('--threads', type=int, default=1); ap.add_argument('--set', default='small'); ap.add_argument('--out', default='q59_parity.json'); a = ap.parse_args()
    binary = os.path.abspath(a.binary); arms = a.arms.split(',')
    global THREADS
    THREADS = a.threads
    if a.set == 'large':
        B = ROOT + '/test_cases/structures/bulk/'
        # Q59: two neutral plus two artificially charged variants (charge only enters the EEQ constraint; no physical ion)
        S = [('bulk/water216-box.sc-s1', B + 'water216-box.sc-s1.xyz', 0, 0),
             ('bulk/peo201-water500', B + 'peo201-water500.xyz', 0, 0),
             ('bulk/water216-box.sc-s1_q-2', B + 'water216-box.sc-s1.xyz', -2, 0),
             ('bulk/peo201-water500_q+2', B + 'peo201-water500.xyz', 2, 0)]
    elif a.set == 'large2':  # post hoc: more charged large variants after the water216 q=-2 ensemble fallback
        B = ROOT + '/test_cases/structures/bulk/'
        S = [('bulk/water216-box.sc-s1_q+1', B + 'water216-box.sc-s1.xyz', 1, 0),
             ('bulk/water216-box.sc-s1_q-1', B + 'water216-box.sc-s1.xyz', -1, 0),
             ('bulk/peo201-water500_q-1', B + 'peo201-water500.xyz', -1, 0)]
    else:
        S = pick16() + REACT
    runs = HERE + '/runs'; os.makedirs(runs, exist_ok=True); tmp = tempfile.mkdtemp(dir=runs)
    inp = {}
    for i, s in enumerate(S):
        p = f'{tmp}/in_{i}.xyz'; write2(read_frame0(s[1]), p, 1000 + i); inp[s[0]] = p
    jobs = [(s, arm, mode) for s in S for arm in arms for mode in ('cpu', 'gpu', 'strict')]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: (j[0][0], j[1], j[2], run(binary, inp[j[0][0]], j[0][2], j[0][3], ARMS[j[1]], j[2], tmp)), jobs))
    R = {}
    for sid, arm, mode, r in res: R.setdefault(sid, {}).setdefault(arm, {})[mode] = r
    table = {}
    for s in S:
        sid = s[0]; table[sid] = {'q': s[2], 'natoms': len(read_frame0(s[1]))}
        for arm in arms:
            r = R[sid][arm]; de, dg = diff(r['cpu']['frames'], r['gpu']['frames'])
            acts = None
            if arm != 'B0' and 'B0' in R[sid]:
                ae, ag = diff(r['cpu']['frames'], R[sid]['B0']['cpu']['frames'])
                acts = None if ae is None else (ae > 1e-10 or ag > 1e-9)
            table[sid][arm] = {'dE': de, 'dg': dg, 'acts': acts, 'rc_cpu': r['cpu']['rc'], 'rc_gpu': r['gpu']['rc'],
                               'rc_strict': r['strict']['rc'], 'fb_gpu': r['gpu']['fb'], 'fb_strict': r['strict']['fb'],
                               'hyb_gpu': r['gpu']['hyb'], 'gputot_gpu': r['gpu']['gputot'],
                               'E_cpu': [f.get('energy_eh') for f in r['cpu']['frames']]}
    json.dump({'binary': binary, 'structures': [s[:3] for s in S], 'table': table}, open(HERE + '/' + a.out, 'w'), indent=1)
    shutil.rmtree(tmp, ignore_errors=True)
    print(f'{"arm":20s} {"n":>3s} {"acts":>5s} {"maxdE":>9s} {"maxdg":>9s} {"fb(gpu)":>8s} {"strict3":>8s} {"hyb":>4s} fail')
    for arm in arms:
        rows = [table[s[0]][arm] for s in S]
        ok = [r for r in rows if r['dE'] is not None]
        fbn = sum(1 for r in rows if r['fb_gpu']); st3 = sum(1 for r in rows if r['rc_strict'] == 3)
        hy = sum(1 for r in rows if r['hyb_gpu'])
        fail = [s[0] for s, r in zip(S, rows) if r['dE'] is None]
        acts = sum(1 for r in rows if r['acts'])
        mde = max((r['dE'] for r in ok), default=float('nan')); mdg = max((r['dg'] for r in ok), default=float('nan'))
        print(f'{arm:20s} {len(ok):3d} {acts:5d} {mde:9.2e} {mdg:9.2e} {fbn:8d} {st3:8d} {hy:4d} {fail}')


if __name__ == '__main__':
    main()
