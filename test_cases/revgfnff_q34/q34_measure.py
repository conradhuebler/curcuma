#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q34; AI-generated, not for commit). K1 (radical pairs), K2 (26 ORCA MD frames of M6),
# K4 (38 onium structures), K5 (FD gate) of PREREG.md. Single points: -sp -batch true, fresh directory, -threads 1,
# -gfnff.cache_topology false, topology perceived per frame (as M6/M8 of the Fable review).
import hashlib, json, math, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.abspath(os.path.dirname(__file__)); ROOT = os.path.abspath(HERE + '/../..')
NEW = ROOT + '/release_m/curcuma'; REF = HERE + '/curcuma_ref_431ed077'
K = 627.5095; KJ = 4.184
A5 = ROOT + '/test_cases/revgfnff_pw_md/5a'
ON = ['-gfnff.rev_share_onium_counterion', 'true']; OFF = ['-gfnff.rev_share_onium_rule', 'false']
ARMS = {'b2_ref': (REF, []), 'b2': (NEW, []), 'on': (NEW, ON), 'off': (NEW, OFF)}
os.environ['TMPDIR'] = HERE + '/tmp'; os.makedirs(HERE + '/tmp', exist_ok=True)


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


def run(binary, d, frames, extra, chg=0, uhf=0, grad=False):
    shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
    open(f'{d}/f.xyz', 'w').write('\n'.join('\n'.join(f) for f in frames) + '\n')
    cmd = [binary, '-sp', 'f.xyz', '-method', 'revgfnff', '-verbosity', '0', '-threads', '1', '-no_bmt', '-charge', str(chg),
           '-spin', str(uhf), '-gfnff.cache_topology', 'false'] + extra
    cmd += ['-dump_gradient', 'g.txt'] if grad else ['-batch', 'true', '-batch_out', 'r.jsonl']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True)
    open(f'{d}/log.txt', 'w').write(' '.join(cmd) + '\n' + p.stdout[-2000:] + '\n' + p.stderr[-2000:])
    if grad:
        t = open(f'{d}/g.txt').read() if os.path.exists(f'{d}/g.txt') else ''
        if not t: return None
        G = [float(x) for x in '\n'.join(l for l in t.splitlines() if not l.startswith('#')).split()]
        return float(re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', t).group(1)), G
    recs = [json.loads(l) for l in open(f'{d}/r.jsonl')] if os.path.exists(f'{d}/r.jsonl') else []
    return [(r.get('energy_eh'), (r.get('terms') or {})) for r in recs]


def pmap(f, jobs, workers=8):
    with ThreadPoolExecutor(workers) as ex: return list(ex.map(f, jobs))


def k1():
    h3o = ['O 0 0 0', 'H 0.9300 0 0.3200', 'H -0.4650 0.8054 0.3200', 'H -0.4650 -0.8054 0.3200']
    s = 1.03 / math.sqrt(3); nh4 = ['N 0 0 0'] + [f'H {a*s:.5f} {b*s:.5f} {c*s:.5f}' for a, b, c in ((1, 1, 1), (-1, -1, 1), (-1, 1, -1), (1, -1, -1))]
    out = {}
    for name, full in (('H3O', h3o), ('NH4', nh4)):
        A = full + ['H 0 0 -6.0']; Bg = full[:-1] + ['H 0 0 -6.0', 'H 6.0 6.0 0']
        for arm, (b, ex) in ARMS.items():
            rA = run(b, f'{HERE}/runs_k1/{name}/{arm}_A', [[str(len(A)), ''] + A], ex)[0]
            rB = run(b, f'{HERE}/runs_k1/{name}/{arm}_B', [[str(len(Bg)), ''] + Bg], ex)[0]
            out[(name, arm)] = ((rB[0] - rA[0]) * K, rA[1].get('OverCoord', 0) * K, (rB[1].get('Bond', 0) - rA[1].get('Bond', 0)) * K)
    print('K1 radical pairs: dE(XH_n+1 + H -> XH_n + 2H) kcal/mol [kJ/mol]; OverCoord(A); dBond')
    for (name, arm), (de, oc, db) in out.items():
        print(f'  {name} {arm:7s} dE {de:+8.2f} [{de*KJ:+8.1f}]  OC(A) {oc:6.2f}  dBond {db:+8.2f}')
    for name in ('H3O', 'NH4'):
        d = abs(out[(name, 'on')][0] - out[(name, 'off')][0]); ok = d < 0.01 and out[(name, 'on')][0] < 0
        print(f'  K1 {name}: |on - off| = {d:.2e} kcal/mol, on dE < 0: {out[(name, "on")][0] < 0} -> {"met" if ok else "NOT met"}')
    return {f'{a}|{b}': v for (a, b), v in out.items()}


def orca_inp(d):
    L = open(d + '/o.inp').read().splitlines(); i = [k for k, l in enumerate(L) if l.strip().startswith('* xyz')][0]; g = []
    for l in L[i + 1:]:
        if l.strip().startswith('*'): break
        g.append(l.strip())
    return [str(len(g)), ''] + g, int(L[i].split()[2]), int(L[i].split()[3])


def k2():
    F = json.load(open(A5 + '/orca_frames.json')); keys = list(F)
    jobs = []
    for k in keys:
        g, chg, mult = orca_inp(f'{A5}/orca/frames/{k}_rks')
        for arm, (b, ex) in ARMS.items(): jobs.append((k, arm, b, ex, g, chg))
    res = pmap(lambda j: (j[0], j[1], run(j[2], f'{HERE}/runs_k2/{j[0]}/{j[1]}', [j[4]], j[3], chg=j[5])[0][0]), jobs)
    E = {(k, a): e for k, a, e in res}
    ref = {k: F[k]['best'][0] for k in keys}
    print(f'K2 frames (n = {len(keys)}), relative to frame 0 of each run, kcal/mol [kJ/mol]: key ref | ' + ' '.join(ARMS))
    err = {a: [] for a in ARMS}; rows = {}
    for k in keys:
        k0 = k.rsplit('_', 1)[0] + '_fr0'
        r = (ref[k] - ref[k0]) * K; line = f'  {k:18s} {r:+8.1f} [{r*KJ:+7.0f}] |'
        rows[k] = {'ref': r}
        for a in ARMS:
            v = (E[(k, a)] - E[(k0, a)]) * K; rows[k][a] = v; line += f' {v:+8.1f}'
            if k != k0: err[a].append(v - r)
        print(line)
    mad = {a: sum(abs(x) for x in v) / len(v) for a, v in err.items()}
    print('  MAD over %d non-trivial frames: ' % len(err['b2']) + ', '.join(f'{a} {m:.2f} [{m*KJ:.1f}]' for a, m in mad.items()))
    e1848 = {a: rows['meoh2_r2_fr1848'][a] - rows['meoh2_r2_fr1848']['ref'] for a in ARMS}
    print('  frame 1848 error: ' + ', '.join(f'{a} {v:+.1f} [{v*KJ:+.0f}]' for a, v in e1848.items()))
    ok = mad['on'] <= mad['b2'] and abs(e1848['on']) <= abs(e1848['b2'])
    print(f'  K2: MAD(on) {mad["on"]:.2f} <= MAD(b2) {mad["b2"]:.2f} and |err1848(on)| {abs(e1848["on"]):.1f} <= |err1848(b2)| {abs(e1848["b2"]):.1f} -> {"met" if ok else "NOT met"}')
    return {'rows': rows, 'mad': mad, 'e1848': e1848}


ONIUM38 = ['IL16/' + x for x in ('144 144A 147 147A 187 187A 202 202A 212 212A 213 213A 214 214A 227 227A 228 228A 229 229A 230 230A 231 231A'.split())] \
    + ['PA26/cysp', 'PA26/ethanolp', 'PArel/sugar0', 'PArel/sugar2', 'PArel/sugar3', 'PArel/sugar4', 'RSE43/E22', 'WATER27/H3OpH2O6OHm'] \
    + ['s30lci/24/AB', 's30lci/24/B', 's30lci/27/AB', 's30lci/27/B', 's30lci/28/AB', 's30lci/28/B']


def struct(key):
    if key.startswith('s30lci/'):
        _, k, part = key.split('/'); d = f'{ROOT}/test_cases/s30lci_test_set/{k}/{part}'
        xyz = f'{ROOT}/test_cases/revgfnff_bench/s30lci_xyz/{k}_{part}.xyz'
    else:
        d = f'{ROOT}/test_cases/GMTKN55-testset/{key}'; xyz = d + '/struc.xyz'
    c = int(open(d + '/.CHRG').read().strip()) if os.path.exists(d + '/.CHRG') else 0
    u = 0
    if os.path.exists(d + '/.UHF'):
        t = open(d + '/.UHF').read().strip(); u = int(t) if t else 0
    return open(xyz).read().splitlines(), c, u


def k4():
    assert len(ONIUM38) == 38
    jobs = [(key, arm) for key in ONIUM38 for arm in ('b2', 'on')]
    def one(j):
        g, c, u = struct(j[0]); b, ex = ARMS[j[1]]; n = int(g[0].split()[0])
        r = run(b, f'{HERE}/runs_k4/{j[0].replace("/", "_")}/{j[1]}', [g[:n + 2]], ex, chg=c, uhf=u)
        return j, (r[0][0], r[0][1].get('OverCoord', 0) * K) if r else (None, None)
    res = dict(pmap(one, jobs))
    print('K4 38 onium structures: OverCoord kcal/mol b2 / on, dE(on - b2) kcal/mol')
    cnt = {'b2': 0, 'on': 0}; nchg = 0; cls = {}
    for key in ONIUM38:
        eb, ob = res[(key, 'b2')]; eo, oo = res[(key, 'on')]
        d = (eo - eb) * K; nchg += abs(eo - eb) > 1e-8
        cnt['b2'] += ob < 1; cnt['on'] += oo < 1
        c = key.split('/')[0]; cls.setdefault(c, [0, 0, 0]); cls[c][0] += 1; cls[c][1] += ob < 1; cls[c][2] += oo < 1
        print(f'  {key:22s} {ob:7.2f} / {oo:7.2f}  dE {d:+.2e}')
    print('  per class (n, <1 b2, <1 on): ' + ', '.join(f'{c} {v}' for c, v in cls.items()))
    ok = cnt['on'] >= cnt['b2'] and cnt['on'] >= 31
    print(f'  K4: OverCoord < 1 kcal/mol: b2 {cnt["b2"]} of 38, on {cnt["on"]} of 38; total energy changed (> 1e-8 Eh) in {nchg} of 38 -> {"met" if ok else "NOT met"}')
    return {'cnt': cnt, 'changed': nchg, 'cls': cls}


def k5():
    import math as m
    def load(path):
        L = open(path).read().splitlines(); n = int(L[0].split()[0]); return [l.split()[0] for l in L[2:2 + n]], [[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]]
    S1, Y1 = load(ROOT + '/test_cases/structures/small/ammonium.ideal-td.xyz'); S1 += ['H']; Y1 += [[0.0, 0.0, -6.0]]
    S3, Y3 = load(ROOT + '/test_cases/structures/clusters/acetate-ammonium-6a.xyz')
    g, _, _ = orca_inp(f'{A5}/orca/frames/meoh2_r2_fr1848_rks'); S2 = [l.split()[0] for l in g[2:]]; Y2 = [[float(v) for v in l.split()[1:4]] for l in g[2:]]
    def xyzf(S, Y): return [str(len(S)), ''] + [f'{s} {a:.12f} {b:.12f} {c:.12f}' for s, (a, b, c) in zip(S, Y)]
    out = {}
    for name, S, Y in (('NH4+H', S1, Y1), ('meoh2_fr1848', S2, Y2), ('acetate-ammonium-6a', S3, Y3)):
        for arm in ('b2', 'on'):
            b, ex = ARMS[arm]; h = 1e-4
            E0, G = run(b, f'{HERE}/runs_k5/{name}/{arm}_g', [xyzf(S, Y)], ex, grad=True)
            fr = []
            for k in range(3 * len(S)):
                for sg in (1, -1):
                    Z = [list(x) for x in Y]; Z[k // 3][k % 3] += sg * h; fr.append(xyzf(S, Z))
            Eb = [e for e, _ in run(b, f'{HERE}/runs_k5/{name}/{arm}_fd', fr, ex)]
            dev = max(abs(G[k] - (Eb[2 * k] - Eb[2 * k + 1]) / (2 * h)) for k in range(3 * len(S)))
            out[(name, arm)] = dev
        lim = max(1e-6, 1.5 * out[(name, 'b2')])
        print(f'K5 {name}: max|ana - FD| b2 {out[(name, "b2")]:.2e}, on {out[(name, "on")]:.2e} Eh/A, limit {lim:.2e} -> {"met" if out[(name, "on")] <= lim else "NOT met"}')
    return {f'{a}|{b}': v for (a, b), v in out.items()}


if __name__ == '__main__':
    print(f'NEW {NEW} md5 {md5(NEW)}; REF {REF} md5 {md5(REF)}')
    what = sys.argv[1:] or ['k1', 'k2', 'k4', 'k5']
    R = {}
    for w in what: R[w] = globals()[w]()
    json.dump(R, open(f'{HERE}/q34_{"_".join(what)}.json', 'w'), indent=1, default=str)
