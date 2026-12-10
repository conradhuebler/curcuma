#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 14, 2026, RWP-Q F1.21; AI-generated, machine-run only, not reviewed).
"""revgfnff scorecard: one variant (binary + flags) against a base (binary + flags) on every axis at once.

Operator request (Dec 13-14, 2026): every opt-in switch or model change is judged on all axes together, not one after
the other. The verdicts are a DISPLAY ONLY; nothing here decides a default (that is the operator's call).

Axes (all energies kcal/mol, kJ/mol = x 4.184):
 a  PA       64 species of f14_species_table.json (35 anions, 29 cations; 109 single points of f110_sp): LOO-MAD with one
             constant per element and role (within-element leave-one-out, loo_global of f115_substituent), pooled
             within-element sd ratio sd(PA_model)/sd(PA_DLPNO) over C, N, O, P, S, substituent series N (NH2- ->
             (CH3)2N-) and O (OH- -> CH3O-) as |dPA_model - dPA_DLPNO|.
    holdout  hold-out 1 (F1.15, 14 anions) and 2 (F1.17, 20 anions), r2SCAN-3c geometries of the _q0_orca jobs (choice of
             H11b/H12b as f120_holdout.chosen), DLPNO PA and exclusions of f115_holdout_eval.json / f117_holdout2_eval.json;
             prediction per arm = c_Z of that arm (hold-out 1: 35 training anions; hold-out 2: 35 + 14 hold-out-1 anions),
             MAD of err - c_Z, ratio variant/base with bootstrap 95 % (2000 draws, seed 20261214), sd ratio (elements >= 2).
 b  sentinel the ten sentinel sets of F1.12 (AHB21 CHB6 IL16 PA26 PArel BH76 W4-11 S66 PCONF21 SCONF; structure lists of
             test_cases/revgfnff_q2b_evb/f112_runner.py, reactions of scripts/gmtkn55_reactions.py) plus PX13, WCPT18, G21EA,
             G21IP as information rows; MAD per set; rule A (MAD <= gfnff + 0.05, gfnff = -method gfnff with the variant
             binary) and rule B (MAD <= base + 0.05) of docs/REV_GFNFF_REACTIVITY_WP_2026-12-05.md as information.
 c  pt       the 7 proton-transfer scans of F0.2 (a2_proton_transfer.load_ref, r2SCAN-3c frames of _q0_orca A2_relsp_*), react
             flags of F0.2 on top of the arm's flags, topology CARRIED frame to frame (-batch true -batch_reuse_topology true
             -gfnff.react_check_every 1, paths fwd and bwd as Q6 g1_carried_scan); per system the largest neighbour step and
             the rms of the difference curve E - E_ref after removing its mean.
 d  md       (only with --with-md; slow: 6 runs x about 9 min on 6 cores) react NVE of Q8/Q9: cl_w30 and h3o_w30, seeds 42-44,
             start states of Q7 eq, 5 ps, Q8 BASE flags with the arm's flags merged (q8_md.base_with); median drift
             (kcal/mol/ps, linear fit of Etot) and median number of 'REACT bond broken' lines (= undo events, Q9 A3 metric).
 e  sugar    345 sugar conformers with DLPNO reference (scripts/sugar_confs_eval.py, train n = 174 / test n = 171):
             Spearman train/test (standing sugar rule: train must not get worse); PCONF21 and SCONF are in (b).
 f  bitwise  md5 of the -dump_gradient file (energy + gradient) variant vs base on the Q5 structures (562 = PX13, WCPT18,
             PA26, PArel, AHB21, W4-11, BH76, G21EA, G21IP), counted for neutral ones (control axis), cations and anions apart.
 g  time     wall time per single point (median per arm, same structures), information only.

Display rules (from the project; '=' identical, G green, Y yellow, R red):
 PA anions/cations  G: LOO-MAD <= 0.85 x base; Y: <= base; R: > base (cation rule by analogy, no pre-registered cation criterion)
 hold-outs          G: ratio <= 0.85 and sd ratio <= 1.4; Y: ratio <= 1; R otherwise
 sentinel per set   G: change <= +1.0 kcal/mol (4.2 kJ/mol); R otherwise; axis = worst set
 pt                 G: largest step of no system larger than base (+0.01 tolerance); R otherwise (per path fwd/bwd)
 md                 G: median drift >= base; Y: worse by <= 1.0 kcal/mol/ps; R otherwise (thresholds set by this script, Dec 14,
                    not pre-registered; n = 6 runs per arm: the scatter between seeds is large)
 sugar              G: train Spearman >= base; R otherwise
 bitwise            G: all neutral Q5 structures bitwise equal; R otherwise (a deliberate model change is expected to be R)

Single points: one curcuma -sp per structure, fresh temp directory, -threads 1, -verbosity 0, -no_bmt,
-gfnff.cache_topology false, -dump_gradient g.txt (energy at full precision; md5 of g.txt is the bitwise key).
Cache: test_cases/revgfnff_scorecard/_cache/ (not for commit), one file per arm = md5(binary md5 + flags), key per structure
= kind + id + md5 of the input geometry + charge + spin; MD runs in _cache/md/<arm hash>/.

usage: systemd-run --user --scope -p MemoryMax=16G python3 scripts/revgfnff_scorecard.py --binary B --flags '-method revgfnff ...'
           --label L [--base-binary /tmp/curcuma_frozen_f113 --base-flags '-method revgfnff' --base-label b2] [--jobs 6]
           [--with-md] [--axes pa,holdout,sentinel,pt,sugar,bitwise,time] > log
Writes test_cases/revgfnff_scorecard/<label>.json and <label>.md.
"""
import argparse, hashlib, json, os, re, shutil, statistics, subprocess, sys, tempfile, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TC = f'{REPO}/test_cases'
Q2B = f'{TC}/revgfnff_q2b_evb'
Q0 = os.path.normpath(f'{REPO}/../_q0_orca')
OUTDIR = f'{TC}/revgfnff_scorecard'
for p in (Q2B, f'{REPO}/scripts', f'{TC}/revgfnff_q6', f'{TC}/revgfnff_q7', f'{TC}/revgfnff_q8'):
    sys.path.insert(0, p)
import f112_runner as R  # noqa: E402  sentinel structure lists, R.GR = gmtkn55_reactions
import f112_c1_jacobian as C  # noqa: E402  species(), pa_errors(), rx_values()
import f120_run as F120  # noqa: E402  structures() = 109 PA + 688 sentinel + Q5 extras (975)
import f120_holdout as HO  # noqa: E402  jobres(), chosen()
from f115_substituent import loo_global, sd_ratio  # noqa: E402

KCAL = R.AU2KCAL; KJ = 4.184; SEED = 20261214
MAIN = ('C', 'N', 'O', 'P', 'S')
Q5_EXTRA = ['PX13', 'WCPT18', 'G21EA', 'G21IP']
Q5_SETS = ['PX13', 'WCPT18', 'PA26', 'PArel', 'AHB21', 'W4-11', 'BH76', 'G21EA', 'G21IP']
REACT = ['-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true']
ALL_AXES = ['pa', 'holdout', 'sentinel', 'pt', 'sugar', 'bitwise', 'time']
GLYPH = {'=': 'gleich', 'G': 'grün', 'Y': 'gelb', 'R': 'rot', '-': 'n/a'}


def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()
def md5s(s): return hashlib.md5(s.encode()).hexdigest()
def worst(vs): return max(vs, key=lambda v: {'=': 0, 'G': 1, 'Y': 2, 'R': 3, '-': -1}[v]) if vs else '-'


_CACHES = {}


class Arm:
    """binary + flags; cache file per arm in _cache/sp_<hash>.json."""
    def __init__(self, name, binary, flags, cache_dir):
        self.name = name; self.binary = os.path.abspath(binary); self.flags = flags.split(); self.md5 = md5f(self.binary)
        self.hash = md5s(self.md5 + '|' + ' '.join(self.flags))[:16]
        self.cpath = f'{cache_dir}/sp_{self.hash}.json'
        if self.hash not in _CACHES:   # arms with the same binary and flags share one cache dict (base vs base)
            _CACHES[self.hash] = json.load(open(self.cpath)) if os.path.exists(self.cpath) else {}
        self.cache = _CACHES[self.hash]
        if not self.cache.get('_meta'):
            self.cache['_meta'] = {'binary': self.binary, 'md5': self.md5, 'flags': ' '.join(self.flags)}

    def save(self):
        json.dump(self.cache, open(self.cpath + '.tmp', 'w')); os.replace(self.cpath + '.tmp', self.cpath)


def sp_key(kind, sid, xyz_text, q, u): return f'{kind}|{sid}|{md5s(xyz_text)[:12]}|{q}|{u}'


def run_sp(arm, xyz_text, q, u, tmp):
    d = tempfile.mkdtemp(dir=tmp)
    try:
        open(f'{d}/s.xyz', 'w').write(xyz_text)
        cmd = [arm.binary, '-sp', 's.xyz', *arm.flags, '-charge', str(q), '-spin', str(u), '-verbosity', '0', '-no_bmt', '-threads', '1',
               '-gfnff.cache_topology', 'false', '-dump_gradient', 'g.txt']
        t0 = time.time(); p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=1800); dt = time.time() - t0
        if not os.path.exists(f'{d}/g.txt'): return {'E': None, 'md5': None, 'rc': p.returncode, 't': dt}
        m = re.search(r'# energy (-?\d+\.\d+(?:[eE][-+]?\d+)?) Eh', open(f'{d}/g.txt').read())
        return {'E': float(m.group(1)) if m else None, 'md5': md5f(f'{d}/g.txt'), 'rc': p.returncode, 't': dt}
    except subprocess.TimeoutExpired:
        return {'E': None, 'md5': None, 'rc': 'timeout', 't': None}
    finally:
        shutil.rmtree(d, ignore_errors=True)


def run_batch(tasks, jobs, tmp):
    """tasks: list of (arm, key, xyz_text, q, u); runs the missing ones, fills arm.cache."""
    seen, todo = set(), []
    for t in tasks:
        if t[1] in t[0].cache or (t[0].hash, t[1]) in seen: continue
        seen.add((t[0].hash, t[1])); todo.append(t)
    print(f'  single points: {len(tasks)} requested, {len(todo)} to run', flush=True)
    with ThreadPoolExecutor(jobs) as ex:
        for k, (t, r) in enumerate(zip(todo, ex.map(lambda t: run_sp(t[0], t[2], t[3], t[4], tmp), todo))):
            t[0].cache[t[1]] = r
            if k % 300 == 299:
                for a in {id(x[0]): x[0] for x in todo}.values(): a.save()
                print(f'    {k + 1}/{len(todo)}', flush=True)
    for a in {id(x[0]): x[0] for x in tasks}.values(): a.save()


# ------------------------------------------------------------------ structure sets
def main_structures():
    """975 structures of F1.20 (PA + sentinels + Q5 extras): (id, xyz_text, q, u)."""
    return [(sid, open(x).read(), q, u) for sid, x, q, u in F120.structures()]


def holdout_structures():
    out, recs = [], {}
    for h, fn, pre in (('h1', 'f115_holdout_eval.json', 'H11'), ('h2', 'f117_holdout2_eval.json', 'H12')):
        recs[h] = []
        for r in json.load(open(f'{Q2B}/{fn}'))['species']:
            if r['excluded']: continue
            for s in ('A', 'HA'):
                jid = HO.chosen(pre, r['key'], s); geo = HO.jobres(jid)['geometry']
                if jid != r[f'job_{s}']: print(f'  NOTE {h} {r["label"]} {s}: chosen job {jid} != registered {r["job_" + s]}')
                tag = f'{h}_{r["key"]}_{s}'
                txt = f'{len(geo)}\n{tag} r2SCAN-3c\n' + ''.join(f'{g[0]} {g[1]:.10f} {g[2]:.10f} {g[3]:.10f}\n' for g in geo)
                out.append((tag, txt, -1 if s == 'A' else 0, 0))
            recs[h].append(r)
    return out, recs


def sugar_structures():
    import sugar_confs_eval as SE
    ref = json.load(open(SE.REF)); entries = ref['entries']; out = []
    frames = {f: SE.read_frames(os.path.join(SE.LIB, f)) for f in sorted({e['ensemble_file'] for e in entries})}
    for e in entries:
        com, at = frames[e['ensemble_file']][e['frame_index']]
        assert com.split()[0] == e['id'], e['id']
        out.append((f'sugar/{e["id"]}', f'{len(at)}\n{e["id"]}\n' + '\n'.join(at) + '\n', 0, 0))
    return out, entries, SE


# ------------------------------------------------------------------ axis (a): PA
def pa_axis(E, P):
    sp = C.species(); res = {}
    for role in ('anion', 'cation'):
        ix = [i for i, s in enumerate(sp) if s['role'] == role]
        labs = [sp[i]['label'] for i in ix]; el = [sp[i]['element'] for i in ix]
        els = sorted(set(el)); g = np.array([els.index(e) for e in el]); main_ix = [els.index(e) for e in MAIN if e in els]
        pad = np.array([sp[i]['pa_dlpno'] for i in ix]); res[role] = {}
        for arm in ('base', 'var'):
            err = C.pa_errors(E[arm]); y = np.array([err[i] for i in ix])
            r0 = loo_global(g, y[None], np.zeros((1, len(y), 0)))[0]
            pa = pad + y
            d = {'loo': float(np.nanmean(np.abs(r0))), 'n': len(y), 'n_loo': int(np.sum(~np.isnan(r0))),
                 'sd': sd_ratio(g, pa, pad, main_ix), 'err': {l: float(v) for l, v in zip(labs, y)},
                 'c_Z': {e: float(np.mean(y[np.array(el) == e])) for e in els}}
            if role == 'anion':
                for nm, a, b in (('N', 'NH2-', '(CH3)2N-'), ('O', 'OH-', 'CH3O-')):
                    i, j = labs.index(a), labs.index(b); dm, dd = pa[j] - pa[i], pad[j] - pad[i]
                    d[f'series_{nm}'] = {'model': float(dm), 'dlpno': float(dd), 'gap': float(abs(dm - dd))}
            res[role][arm] = d
        b, v = res[role]['base'], res[role]['var']
        ratio = v['loo'] / b['loo']
        same = all(abs(v['err'][l] - b['err'][l]) < 1e-9 for l in labs)
        res[role]['ratio'] = ratio
        res[role]['verdict'] = '=' if same else ('G' if ratio <= 0.85 else 'Y' if ratio <= 1.0 else 'R')
        res[role]['n_changed'] = sum(abs(v['err'][l] - b['err'][l]) > 1e-6 for l in labs)
    # reproduction of f14 (meaningful when the base is the frozen b2)
    err_b = C.pa_errors({k: (round(x, 8) if x is not None else None) for k, x in E['base'].items()})
    res['repro_f14_err_b2_maxdev'] = float(np.nanmax(np.abs(err_b - np.array([s['err_b2'] for s in sp]))))
    return res


def holdout_axis(E, recs, pa, P):
    out = {}; tr = pa['anion']
    sp = {s['label']: s['element'] for s in C.species()}
    for h in ('h1', 'h2'):
        ev = []
        for r in recs[h]:
            k = r['key']; row = {'label': r['label'], 'element': r['element'], 'pa_dlpno': r['pa_dlpno'], 'err_registered': r['err']}
            for arm in ('base', 'var'):
                eA, eHA = E[arm].get(f'{h}_{k}_A'), E[arm].get(f'{h}_{k}_HA')
                row[arm] = None if eA is None or eHA is None else (eHA - eA) * KCAL - r['pa_dlpno']
                if arm == 'base' and eA is not None and eHA is not None:
                    row['base_rounded8'] = (round(eHA, 8) - round(eA, 8)) * KCAL - r['pa_dlpno']
            ev.append(row)
        if any(r['base'] is None or r['var'] is None for r in ev):
            out[h] = {'error': 'missing energies'}; continue
        cz = {}
        for arm in ('base', 'var'):
            ys = {}
            for lab, v in tr[arm]['err'].items(): ys.setdefault(sp[lab], []).append(v)
            if h == 'h2':
                for r in out['h1']['species']: ys.setdefault(r['element'], []).append(r[arm])
            cz[arm] = {e: float(np.mean(v)) for e, v in ys.items()}
        el = np.array([r['element'] for r in ev]); pad = np.array([r['pa_dlpno'] for r in ev])
        resid = {a: np.array([r[a] - cz[a][r['element']] for r in ev]) for a in ('base', 'var')}
        mad = {a: float(np.mean(np.abs(resid[a]))) for a in resid}
        sd = {a: HO.sd_ratio(el, pad + np.array([r[a] for r in ev]), pad) for a in resid}
        ratio = mad['var'] / mad['base']
        rng = np.random.default_rng(SEED); bt = []
        for _ in range(2000):
            ix = rng.integers(0, len(ev), len(ev)); bt.append(np.mean(np.abs(resid['var'][ix])) / np.mean(np.abs(resid['base'][ix])))
        same = all(abs(r['var'] - r['base']) < 1e-9 for r in ev)
        out[h] = {'n': len(ev), 'mad': mad, 'ratio': ratio, 'ci95': [float(np.percentile(bt, 2.5)), float(np.percentile(bt, 97.5))],
                  'sd': sd, 'c_Z': cz, 'species': ev, 'n_changed': sum(abs(r['var'] - r['base']) > 1e-6 for r in ev),
                  'repro_registered_err_maxdev_rounded8': float(max(abs(r['base_rounded8'] - r['err_registered']) for r in ev)),
                  'verdict': '=' if same else ('G' if ratio <= 0.85 and sd['var'] <= 1.4 else 'Y' if ratio <= 1.0 else 'R')}
    return out


# ------------------------------------------------------------------ axis (b): sentinels
def sentinel_axis(E):
    rx, _ = R.GR.load_reactions(R.SENTINELS + Q5_EXTRA, strict=False)
    sub = np.array([r.subset for r in rx]); ref = np.array([r.ref for r in rx])
    vals = {arm: C.rx_values(rx, E[arm]) for arm in ('base', 'var', 'gfnff')}
    out = {}
    for s in R.SENTINELS + Q5_EXTRA:
        m = {arm: float(np.nanmean(np.abs(vals[arm][sub == s] - ref[sub == s]))) for arm in vals}
        nmiss = {arm: int(np.isnan(vals[arm][sub == s]).sum()) for arm in vals}
        d = m['var'] - m['base']; nch = int(np.sum(np.abs(vals['var'][sub == s] - vals['base'][sub == s]) > 1e-6))
        v = '=' if nch == 0 else ('G' if d <= 1.0 else 'R')
        out[s] = {'n': int((sub == s).sum()), 'missing': nmiss, **{f'mad_{k}': x for k, x in m.items()}, 'd': d, 'n_changed': nch,
                  'ruleA': m['var'] <= m['gfnff'] + 0.05, 'ruleB': m['var'] <= m['base'] + 0.05,
                  'verdict': v if s in R.SENTINELS else '-', 'counted': s in R.SENTINELS}
    return out


# ------------------------------------------------------------------ axis (c): proton-transfer scans, carried topology
def pt_axis(arms, jobs, cache_dir, P):
    import a2_proton_transfer as A
    from g1_carried_scan import build_path, write_path
    ref = A.load_ref(Q0); tmp = tempfile.mkdtemp(prefix='_pt', dir=cache_dir)
    def job(t):
        arm, n, mode = t; r = ref[n]; frames, idx = build_path(r['xyz'], mode)
        key = f'pt|{n}|{mode}|{md5s(repr([x.tolist() for x in r["xyz"]]))[:12]}'
        if key in arm.cache: return t, arm.cache[key], idx
        d = tempfile.mkdtemp(dir=tmp); write_path(f'{d}/p.xyz', r['sym'], frames)
        cmd = [arm.binary, '-sp', 'p.xyz', *arm.flags, *REACT, '-charge', str(r['chg']), '-batch', 'true', '-batch_out', 'p.jsonl', '-no_bmt',
               '-threads', '1', '-verbosity', '0', '-batch_reuse_topology', 'true', '-gfnff.react_check_every', '1']
        t0 = time.time(); p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=3600)
        Ef = [None] * len(frames)
        if os.path.exists(f'{d}/p.jsonl'):
            for line in open(f'{d}/p.jsonl'):
                x = json.loads(line); Ef[x['frame']] = x.get('energy_eh')
        shutil.rmtree(d, ignore_errors=True)
        return t, {'E': Ef, 'rc': p.returncode, 't': time.time() - t0, '_new': True}, idx
    tasks = [(arm, n, m) for arm in arms for n in ref for m in ('fwd', 'bwd')]
    with ThreadPoolExecutor(jobs) as ex: res = list(ex.map(job, tasks))
    out = {'systems': {}}
    for (arm, n, m), rec, idx in res:
        key = f'pt|{n}|{m}|{md5s(repr([x.tolist() for x in ref[n]["xyz"]]))[:12]}'
        rec.pop('_new', None); arm.cache[key] = rec
        o = {'rc': rec['rc']}
        if any(e is None for e in rec['E']): o['failed'] = True
        else:
            Ef = np.array(rec['E']) * A.K; Eo = Ef[idx]; Eo = Eo - Eo.min(); diff = Eo - ref[n]['E']; diff -= diff.mean()
            ds = np.abs(np.diff(diff)); o.update(max_step=float(ds.max()), at=int(ds.argmax()), rms=float(np.sqrt((diff ** 2).mean())),
                                                 E_abs=list(map(float, Ef[idx])))
        out['systems'].setdefault(n, {}).setdefault(m, {})[arm.name] = o
    for arm in arms: arm.save()
    shutil.rmtree(tmp, ignore_errors=True)
    for m in ('fwd', 'bwd'):
        rows = []
        for n in ref:
            b, v = out['systems'][n][m].get('base', {}), out['systems'][n][m].get('var', {})
            if 'max_step' not in b or 'max_step' not in v: rows.append('R'); continue
            same = b['E_abs'] == v['E_abs']
            rows.append('=' if same else ('G' if v['max_step'] <= b['max_step'] + 0.01 else 'R'))
        ms = {a: max(out['systems'][n][m].get(a, {}).get('max_step', np.nan) for n in ref) for a in ('base', 'var')}
        rm = {a: float(np.median([out['systems'][n][m].get(a, {}).get('rms', np.nan) for n in ref])) for a in ('base', 'var')}
        out[m] = {'max_step': ms, 'median_rms': rm, 'verdict': worst(rows), 'per_system': dict(zip(ref, rows))}
    return out


# ------------------------------------------------------------------ axis (d): react NVE (Q8/Q9 protocol)
def md_axis(arms, jobs, cache_dir, P):
    from q7_md import SYSTEMS, SEEDS, read_xyz, wall_radius, write_xyz
    from q8_md import base_with
    from q8_analyze import run_metrics
    Q7 = f'{TC}/revgfnff_q7'

    def job(t):
        arm, sysn, seed = t
        wd = f'{cache_dir}/md/{arm.hash}/{sysn}_s{seed}'; os.makedirs(wd, exist_ok=True)
        if not os.path.exists(f'{wd}/result.json'):
            st = json.load(open(f'{Q7}/runs/eq/{sysn}_s{seed}/input.snapshots/input.final.json'))
            st['MD']['thermostat'] = 'none'; st['MD']['MaxTime'] = 5000.0; st['MD']['currentStep'] = 0.0
            json.dump(st, open(f'{wd}/start.json', 'w'))
            atoms = read_xyz(f'{Q7}/structs/{sysn}.xyz'); write_xyz(f'{wd}/input.xyz', atoms, sysn)
            argv = ['-md', 'input.xyz', *base_with(arm.flags), '-gfnff.topology_mode', 'react', '-md.restart_file', 'start.json',
                    '-maxtime', '5000.0', '-md.time_step', '0.125', '-md.thermostat', 'none', '-md.dump_frequency', '8',
                    '-md.print_frequency', '0.25', '-md.wall_radius', str(wall_radius(atoms)), '-charge', str(SYSTEMS[sysn])]
            open(f'{wd}/cmd.txt', 'w').write(' '.join(argv) + '\n'); t0 = time.time()
            with open(f'{wd}/md.log', 'w') as lf:
                rc = subprocess.run([arm.binary, *argv], cwd=wd, stdout=lf, stderr=subprocess.STDOUT).returncode
            json.dump({'rc': rc, 'wall_s': round(time.time() - t0, 1), 'binary_md5': arm.md5}, open(f'{wd}/result.json', 'w'))
        m = run_metrics(wd); m['rc'] = json.load(open(f'{wd}/result.json'))['rc']; return t, m
    if len(arms[0].flags) % 2 or len(arms[1].flags) % 2: raise SystemExit('md axis needs flags as key value pairs')
    tasks = [(arm, s, sd) for arm in arms for s in SYSTEMS for sd in SEEDS]
    with ThreadPoolExecutor(jobs) as ex: res = list(ex.map(job, tasks))
    out = {'runs': {}}
    for (arm, s, sd), m in res: out['runs'].setdefault(arm.name, {})[f'{s}_s{sd}'] = {k: m[k] for k in ('drift', 'dEtot', 'n_broken', 'n_formed', 'n_ClO', 'rc', 't_end_fs')}
    for a in ('base', 'var'):
        r = out['runs'][a].values()
        out[a] = {'median_drift': statistics.median(x['drift'] for x in r), 'median_undo': statistics.median(x['n_broken'] for x in r),
                  'sum_undo': sum(x['n_broken'] for x in r), 'n': len(r)}
    d = out['var']['median_drift'] - out['base']['median_drift']
    same = all(out['runs']['var'][k]['drift'] == out['runs']['base'][k]['drift'] for k in out['runs']['base'])
    out['verdict'] = '=' if same else ('G' if d >= 0 else 'Y' if d >= -1.0 else 'R')
    out['undo_ratio'] = out['var']['median_undo'] / out['base']['median_undo'] if out['base']['median_undo'] else None
    return out


# ------------------------------------------------------------------ report
def fmt(x, nd=2): return 'n/a' if x is None or (isinstance(x, float) and np.isnan(x)) else f'{x:.{nd}f}'
def fe(x, nd=2): return 'n/a' if x is None else f'{x:.{nd}f} ({x * KJ:.{max(nd - 1, 0)}f})'
def fd(x, nd=2): return 'n/a' if x is None else f'{x:+.{nd}f} ({x * KJ:+.{max(nd - 1, 0)}f})'


def markdown(o):
    L = [f"# revgfnff scorecard: {o['label']} vs {o['base_label']}", '',
         f"Variant: `{o['arms']['var']['binary']}` (md5 {o['arms']['var']['md5'][:8]}) flags `{o['arms']['var']['flags']}`  ",
         f"Base: `{o['arms']['base']['binary']}` (md5 {o['arms']['base']['md5'][:8]}) flags `{o['arms']['base']['flags']}`  ",
         f"Generated {o['date']} by scripts/revgfnff_scorecard.py. Verdicts are a display only, no decision. "
         'kcal/mol, kJ/mol in brackets. = identical, G green, Y yellow, R red.', '',
         '| axis | quantity | base | variant | change | verdict |', '|---|---|---|---|---|---|']
    A = o['axes']
    if 'pa' in A:
        for role in ('anion', 'cation'):
            x = A['pa'][role]; b, v = x['base'], x['var']
            L.append(f"| a PA {role}s (n = {b['n']}, LOO {b['n_loo']}) | LOO-MAD, element constant | {fe(b['loo'])} | {fe(v['loo'])} | "
                     f"ratio {x['ratio']:.3f}; {x['n_changed']} species changed | {x['verdict']} |")
            L.append(f"| | sd ratio (C,N,O,P,S) | {b['sd']:.2f} | {v['sd']:.2f} | {v['sd'] - b['sd']:+.2f} | info |")
            if role == 'cation': continue
            for nm in ('N', 'O'):
                bs, vs = b[f'series_{nm}'], v[f'series_{nm}']; dg = vs['gap'] - bs['gap']
                L.append(f"| | {nm} series model / DLPNO, gap | {bs['model']:+.1f} / {bs['dlpno']:+.1f}, {bs['gap']:.1f} | {vs['model']:+.1f} / {vs['dlpno']:+.1f}, "
                         f"{vs['gap']:.1f} | {dg:+.1f} | {'shrinks' if dg < -1e-9 else 'same' if abs(dg) < 1e-9 else 'grows'} |")
    if 'holdout' in A:
        for h, nm in (('h1', 'hold-out 1 (F1.15)'), ('h2', 'hold-out 2 (F1.17)')):
            x = A['holdout'][h]
            if 'error' in x: L.append(f'| a {nm} | | | | {x["error"]} | R |'); continue
            L.append(f"| a {nm}, n = {x['n']} | MAD of err - c_Z | {fe(x['mad']['base'])} | {fe(x['mad']['var'])} | ratio {x['ratio']:.3f} "
                     f"[{x['ci95'][0]:.2f}, {x['ci95'][1]:.2f}]; {x['n_changed']} changed | {x['verdict']} |")
            L.append(f"| | sd ratio | {x['sd']['base']:.2f} | {x['sd']['var']:.2f} | {x['sd']['var'] - x['sd']['base']:+.2f} | info |")
    if 'sentinel' in A:
        for s, x in A['sentinel'].items():
            L.append(f"| {'b' if x['counted'] else 'b info'} {s} (n = {x['n']}) | MAD; rule A/B | {fmt(x['mad_base'], 3)} | {fmt(x['mad_var'], 3)} | "
                     f"{fd(x['d'], 3)}; {x['n_changed']} changed; A {'ok' if x['ruleA'] else 'viol.'} (gfnff {fmt(x['mad_gfnff'])}), B {'ok' if x['ruleB'] else 'viol.'} | {x['verdict']} |")
    if 'pt' in A:
        for m in ('fwd', 'bwd'):
            x = A['pt'][m]
            L.append(f"| c PT scans carried {m} (7 systems) | largest step / median rms | {fmt(x['max_step']['base'])} / {fmt(x['median_rms']['base'])} | "
                     f"{fmt(x['max_step']['var'])} / {fmt(x['median_rms']['var'])} | {fd(x['max_step']['var'] - x['max_step']['base'])} | {x['verdict']} |")
    if 'md' in A:
        x = A['md']
        if 'skipped' in x: L.append('| d react NVE | | | | skipped (no --with-md) | - |')
        else:
            L.append(f"| d react NVE (n = {x['base']['n']}) | median drift kcal/mol/ps | {x['base']['median_drift']:+.2f} | {x['var']['median_drift']:+.2f} | "
                     f"{x['var']['median_drift'] - x['base']['median_drift']:+.2f} | {x['verdict']} |")
            L.append(f"| | median undo events (sum) | {x['base']['median_undo']} ({x['base']['sum_undo']}) | {x['var']['median_undo']} ({x['var']['sum_undo']}) | "
                     f"ratio {fmt(x['undo_ratio'])} | info |")
    if 'sugar' in A:
        x = A['sugar']
        L.append(f"| e sugar (train {x['base']['train']['n']} / test {x['base']['test']['n']}) | Spearman train / test | {x['base']['train']['spearman']:.3f} / "
                 f"{x['base']['test']['spearman']:.3f} | {x['var']['train']['spearman']:.3f} / {x['var']['test']['spearman']:.3f} | "
                 f"{x['var']['train']['spearman'] - x['base']['train']['spearman']:+.3f} | {x['verdict']} |")
        L.append(f"| | MAD train / test | {x['base']['train']['MAD']:.3f} / {x['base']['test']['MAD']:.3f} | {x['var']['train']['MAD']:.3f} / {x['var']['test']['MAD']:.3f} | | info |")
    if 'bitwise' in A:
        x = A['bitwise']
        L.append(f"| f bitwise Q5 (n = {x['n_q5']}) | md5 energy+gradient equal | neutral {x['n_neutral']} | equal {x['n_neutral'] - len(x['neutral_diff'])} | "
                 f"cations {x['n_cation'] - len(x['cation_diff'])}/{x['n_cation']}, anions {x['n_anion'] - len(x['anion_diff'])}/{x['n_anion']} equal | {x['verdict']} |")
    if 'time' in A:
        x = A['time']
        L.append(f"| g time per -sp (n = {x['n']}) | median s / sum s | {x['base']['median']:.3f} / {x['base']['sum']:.0f} | {x['var']['median']:.3f} / {x['var']['sum']:.0f} | "
                 f"ratio of sums {x['ratio_sum']:.3f} | info |")
    L += ['', 'Overall (display): ' + ', '.join(f'{k} {v}' for k, v in o['summary'].items())]
    if o.get('notes'): L += ['', 'Notes:'] + [f'- {n}' for n in o['notes']]
    return '\n'.join(L) + '\n'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--binary', required=True); ap.add_argument('--flags', default='-method revgfnff'); ap.add_argument('--label', required=True)
    ap.add_argument('--base-binary', default='/tmp/curcuma_frozen_f113'); ap.add_argument('--base-flags', default='-method revgfnff')
    ap.add_argument('--base-label', default='b2'); ap.add_argument('--jobs', type=int, default=6)
    ap.add_argument('--axes', default=','.join(ALL_AXES)); ap.add_argument('--with-md', action='store_true')
    ap.add_argument('--out', default=OUTDIR)
    a = ap.parse_args()
    cache_dir = f'{a.out}/_cache'; os.makedirs(cache_dir, exist_ok=True)
    axes = a.axes.split(','); P = lambda s: print(s, flush=True)
    base = Arm('base', a.base_binary, a.base_flags, cache_dir); var = Arm('var', a.binary, a.flags, cache_dir)
    gff = Arm('gfnff', a.binary, '-method gfnff', cache_dir)
    P(f'base {base.binary} md5 {base.md5} flags {" ".join(base.flags)} (arm {base.hash})')
    P(f'var  {var.binary} md5 {var.md5} flags {" ".join(var.flags)} (arm {var.hash})')
    tmp = tempfile.mkdtemp(prefix='_tmp', dir=cache_dir); o = {'label': a.label, 'base_label': a.base_label, 'date': time.strftime('%Y-%m-%d %H:%M'),
                                                               'arms': {x.name: x.cache['_meta'] for x in (base, var, gff)}, 'axes': {}, 'notes': []}
    t_start = time.time()
    # ---- single points
    need_main = any(x in axes for x in ('pa', 'holdout', 'sentinel', 'bitwise', 'time'))
    S = main_structures() if need_main else []
    HS, recs = holdout_structures() if 'holdout' in axes else ([], {})
    SS, sentries, SE = sugar_structures() if 'sugar' in axes else ([], [], None)
    sent_ids = {s[0] for s in S if not s[0].startswith('PA/')}
    tasks = [(arm, sp_key('m', sid, txt, q, u), txt, q, u) for arm in (base, var) for sid, txt, q, u in S]
    tasks += [(gff, sp_key('m', sid, txt, q, u), txt, q, u) for sid, txt, q, u in S if sid in sent_ids] if 'sentinel' in axes else []
    tasks += [(arm, sp_key('h', sid, txt, q, u), txt, q, u) for arm in (base, var) for sid, txt, q, u in HS]
    tasks += [(arm, sp_key('s', sid, txt, q, u), txt, q, u) for arm in (base, var) for sid, txt, q, u in SS]
    run_batch(tasks, a.jobs, tmp)
    rec = {x.name: {} for x in (base, var, gff)}
    for kind, lst in (('m', S), ('h', HS), ('s', SS)):
        for sid, txt, q, u in lst:
            for arm in (base, var, gff):
                k = sp_key(kind, sid, txt, q, u)
                if k in arm.cache: rec[arm.name][sid] = arm.cache[k]
    E = {n: {k: v.get('E') for k, v in r.items()} for n, r in rec.items()}
    bad = [(n, k) for n, r in rec.items() for k, v in r.items() if v.get('E') is None]
    if bad: o['notes'].append(f'{len(bad)} single points without energy: {bad[:10]}')
    P(f'single points done after {time.time() - t_start:.0f} s; without energy: {len(bad)}')
    # ---- axes
    if 'pa' in axes or 'holdout' in axes:
        o['axes']['pa'] = pa_axis(E, P)
        o['notes'].append(f"base PA err vs f14 err_b2 (energies rounded to 8 decimals): max |dev| {o['axes']['pa']['repro_f14_err_b2_maxdev']:.1e} kcal/mol "
                          '(0 expected only when the base is the frozen b2)')
    if 'holdout' in axes:
        o['axes']['holdout'] = holdout_axis(E, recs, o['axes']['pa'], P)
        for h in ('h1', 'h2'):
            if 'repro_registered_err_maxdev_rounded8' in o['axes']['holdout'][h]:
                o['notes'].append(f"{h}: base err vs registered evaluation (rounded 8 decimals) max |dev| "
                                  f"{o['axes']['holdout'][h]['repro_registered_err_maxdev_rounded8']:.1e} kcal/mol")
        if 'pa' not in axes: o['axes'].pop('pa')
    if 'sentinel' in axes: o['axes']['sentinel'] = sentinel_axis(E)
    if 'sugar' in axes:
        o['axes']['sugar'] = {}
        for arm in ('base', 'var'):
            em = {e['id']: E[arm].get(f'sugar/{e["id"]}') for e in sentries}
            o['axes']['sugar'][arm] = {h: SE.evaluate([e for e in sentries if e['split'] == h], em, h) for h in ('train', 'test')}
        b, v = o['axes']['sugar']['base']['train']['spearman'], o['axes']['sugar']['var']['train']['spearman']
        same = all(E['base'].get(f'sugar/{e["id"]}') == E['var'].get(f'sugar/{e["id"]}') for e in sentries)
        o['axes']['sugar']['verdict'] = '=' if same else ('G' if v >= b else 'R')
    if 'bitwise' in axes:
        q5dirs = {R.GR.structure_dir(s) for s in Q5_SETS}; q5 = [s for s in S if s[0].split('/')[0] in q5dirs]
        diff = lambda L: [s[0] for s in L if rec['base'][s[0]].get('md5') is None or rec['base'][s[0]].get('md5') != rec['var'][s[0]].get('md5')]
        neu, cat, ani = [s for s in q5 if s[2] == 0], [s for s in q5 if s[2] > 0], [s for s in q5 if s[2] < 0]
        allneu = [s for s in S if s[2] == 0]
        x = {'n_q5': len(q5), 'n_neutral': len(neu), 'n_cation': len(cat), 'n_anion': len(ani), 'neutral_diff': diff(neu), 'cation_diff': diff(cat),
             'anion_diff': diff(ani), 'all975_neutral_n': len(allneu), 'all975_neutral_diff': diff(allneu)}
        if 'sugar' in axes: x['sugar_neutral_diff'] = diff(SS)
        x['verdict'] = 'G' if not x['neutral_diff'] else 'R'
        if not (x['neutral_diff'] or x['cation_diff'] or x['anion_diff']): x['verdict'] = '='
        o['axes']['bitwise'] = x
    if 'time' in axes:
        ids = [s[0] for s in S + HS + SS]
        tb = [rec['base'][i]['t'] for i in ids if rec['base'].get(i, {}).get('t')]; tv = [rec['var'][i]['t'] for i in ids if rec['var'].get(i, {}).get('t')]
        o['axes']['time'] = {'n': len(ids), 'base': {'median': statistics.median(tb), 'sum': sum(tb)}, 'var': {'median': statistics.median(tv), 'sum': sum(tv)},
                             'ratio_sum': sum(tv) / sum(tb)}
        o['notes'].append('time: cached single points keep the wall time of the run that produced them (other load at that time included)')
    if 'pt' in axes:
        P('proton-transfer scans (carried topology)'); o['axes']['pt'] = pt_axis([base, var], a.jobs, cache_dir, P)
    if a.with_md:
        P('react NVE (6 runs per arm, about 9 min each on one core)'); o['axes']['md'] = md_axis([base, var], a.jobs, cache_dir, P)
    else:
        o['axes']['md'] = {'skipped': True}
    shutil.rmtree(tmp, ignore_errors=True)
    # ---- summary
    A = o['axes']; s = {}
    if 'pa' in A: s['PA anions'] = A['pa']['anion']['verdict']; s['PA cations'] = A['pa']['cation']['verdict']
    if 'holdout' in A: s['hold-out 1'] = A['holdout']['h1'].get('verdict', 'R'); s['hold-out 2'] = A['holdout']['h2'].get('verdict', 'R')
    if 'sentinel' in A: s['sentinels'] = worst([x['verdict'] for x in A['sentinel'].values() if x['counted']])
    if 'pt' in A: s['PT fwd'] = A['pt']['fwd']['verdict']; s['PT bwd'] = A['pt']['bwd']['verdict']
    if 'skipped' not in A['md']: s['react NVE'] = A['md']['verdict']
    if 'sugar' in A: s['sugar'] = A['sugar']['verdict']
    if 'bitwise' in A: s['bitwise neutral'] = A['bitwise']['verdict']
    o['summary'] = s; o['wall_s'] = round(time.time() - t_start, 1)
    os.makedirs(a.out, exist_ok=True)
    json.dump(o, open(f'{a.out}/{a.label}.json', 'w'), indent=1, default=lambda x: x.tolist() if hasattr(x, 'tolist') else bool(x))
    md = markdown(o); open(f'{a.out}/{a.label}.md', 'w').write(md); print(md)
    P(f'wrote {a.out}/{a.label}.json and .md; wall {o["wall_s"]} s')


if __name__ == '__main__':
    main()
