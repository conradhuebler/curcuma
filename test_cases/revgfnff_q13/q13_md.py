#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q13; AI-generated, machine-run only, not reviewed).
"""Q13 react MD of the N anions: B0 (Q12b combination) against B0 + V1a and B0 + V1a + the Q13 fix.

Protocol = F1.25 (test_cases/revgfnff_q2b_evb/f125_md.py) unchanged: 20 fs csvr 800 K (coupling 10 fs, dt 0.25 fs, Maxwell
start), then 1 ps NVE from its restart (thermostat none, currentStep 0, dt 0.25 fs, csv row every 0.25 fs, trajectory every
2 fs, verbosity 2), Q7 BASE flags (revgfnff preset b2, react, react_frag_charge_ensemble, react_frag_proton_assign,
disp_c6_fused false, cache_topology false, rev_dt_cap 0, 1 thread, harmonic spheric wall). Additionally
CURCUMA_REACT_EVENTLOG=1 (REACT_EV lines with instance tag; log only) and, for the diagnosis, CURCUMA_ANIONHYB_LOG=1.
--nvt T: instead the C4 protocol: NVT csvr (coupling 10 fs) at T K for 2 ps from the structure (Maxwell start), verbosity 1.
Arms:  B0   = react_contact_window_pair true, _skip F-H, react_corner_consistent true, react_undo_energy_consistent true
       V1a  = B0 + rev_anion_hyb_protonated true, rev_anion_hyb_elements N,P
       BL   = V1a + react_frag_variant_jump_current true (the fix built instead of the planned rev_anion_hyb_blend, see the
              Q13 document: the measured mechanism was not a hard hybridisation switch; the arm name is kept)
       F0, F1a = F1.25 arms (no B0 flags): off and V1a
Per NVE run: drift (linear fit of Etot, kcal/mol/ps), FRAGENS plan changes (master), variant react rebuilds with their
unweighted / weighted dE_jump, master REACT rebuild dE_jump, collapse (rc != 0, NaN, t_end < 1000 fs, distance < 0.5 A).
usage: python3 q13_md.py BIN --arms B0,V1a,BL --systems amide_w30,mamide_w25 --seeds 42,43,44 [--nvt 800] [--out DIR]
       python3 q13_md.py BIN --analyze ...   (one job per memory scope: q13_run_each.sh)
"""
import argparse, glob, json, os, re, subprocess, sys, statistics
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q7')
from q7_md import BASE, read_xyz, wall_radius  # noqa: E402

K = 627.5094740631
LIB = f'{REPO}/test_cases/structures/clusters'
SYS = {'amide_w30': f'{LIB}/amide-water30.xyz', 'mamide_w25': f'{LIB}/methylamide-water25.xyz',
       'nh3oh_w6': f'{LIB}/nh3-hydroxide-water6.gfn2-scan0.xyz'}
B0 = ['-gfnff.react_contact_window_pair', 'true', '-gfnff.react_contact_window_pair_skip', 'F-H',
      '-gfnff.react_corner_consistent', 'true', '-gfnff.react_undo_energy_consistent', 'true']
V1A = ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P']
ARMS = {'B0': B0, 'V1a': B0 + V1A, 'BL': B0 + V1A + ['-gfnff.react_frag_variant_jump_current', 'true'],
        'F0': [], 'F1a': V1A}   # F0/F1a = the F1.25 arms off/V1a (Q7 react flags without B0), for the reproduction
STRIP = re.compile(r'\x1b\[[0-9;]*m')


def base(v):
    b = list(BASE); b[b.index('-verbosity') + 1] = v; return b


def runlog(binary, wd, argv, name, env):
    open(f'{wd}/{name}.cmd', 'w').write(' '.join(argv) + '\n')
    with open(f'{wd}/{name}.log', 'w') as lf:
        return subprocess.run([binary, *argv], cwd=wd, stdout=lf, stderr=subprocess.STDOUT, env={**os.environ, **env}).returncode


def job(binary, out, sysn, arm, seed, nvt, diag):
    tag = f'{sysn}_{arm}_s{seed}' + (f'_nvt{nvt}' if nvt else '')
    wd = f'{out}/{tag}'; os.makedirs(wd, exist_ok=True)
    if os.path.exists(f'{wd}/done.json'): return json.load(open(f'{wd}/done.json'))
    atoms = read_xyz(SYS[sysn]); open(f'{wd}/input.xyz', 'w').write(open(SYS[sysn]).read())
    common = [*ARMS[arm], '-gfnff.topology_mode', 'react', '-charge', '-1', '-md.wall_radius', str(wall_radius(atoms))]
    env = {'CURCUMA_REACT_EVENTLOG': '1'}
    if diag: env['CURCUMA_ANIONHYB_LOG'] = '1'
    if nvt:
        a = ['-md', 'input.xyz', *base('1'), *common, '-maxtime', '2000', '-md.time_step', '0.25', '-md.thermostat', 'csvr',
             '-md.coupling', '10', '-temperature', str(nvt), '-seed', str(seed), '-md.dump_frequency', '40', '-md.print_frequency', '1']
        rc = runlog(binary, wd, a, 'nvt', env)
        r = {'sys': sysn, 'arm': arm, 'seed': seed, 'nvt': nvt, 'rc': rc, 'dir': wd}
        json.dump(r, open(f'{wd}/done.json', 'w')); return r
    a1 = ['-md', 'input.xyz', *base('1'), *common, '-maxtime', '20', '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10',
          '-temperature', '800', '-seed', str(seed), '-md.dump_frequency', '8', '-md.print_frequency', '1']
    rc1 = runlog(binary, wd, a1, 'nvt', env)
    st = json.load(open(f'{wd}/input.snapshots/input.final.json')); dt_restart = st['MD'].get('dT')
    st['MD']['thermostat'] = 'none'; st['MD']['MaxTime'] = 1000.0; st['MD']['currentStep'] = 0.0
    os.makedirs(f'{wd}/nve', exist_ok=True); json.dump(st, open(f'{wd}/nve/start.json', 'w'))
    open(f'{wd}/nve/input.xyz', 'w').write(open(SYS[sysn]).read())
    a2 = ['-md', 'input.xyz', *base('2'), *common, '-md.restart_file', 'start.json', '-maxtime', '1000', '-md.time_step', '0.25',
          '-md.thermostat', 'none', '-md.dump_frequency', '8', '-md.print_frequency', '0.25']
    rc2 = runlog(binary, f'{wd}/nve', a2, 'nve', env)
    r = {'sys': sysn, 'arm': arm, 'seed': seed, 'nvt': 0, 'rc_nvt': rc1, 'rc': rc2, 'dt_restart': dt_restart, 'dir': wd}
    json.dump(r, open(f'{wd}/done.json', 'w')); return r


def dmin_traj(pattern):
    tr = glob.glob(pattern, recursive=True); dmin = 9.9
    if not tr: return dmin
    L = open(tr[0]).read().splitlines(); i = 0
    while i < len(L) and L[i].strip():
        n = int(L[i]); X = np.array([[float(v) for v in l.split()[1:4]] for l in L[i + 2:i + 2 + n]]); i += n + 2
        D = np.linalg.norm(X[:, None] - X[None], axis=2) + 10 * np.eye(n); dmin = min(dmin, float(D.min()))
    return dmin


def analyse(r):
    sub = 'nve' if not r['nvt'] else ''
    wd = os.path.join(r['dir'], sub); name = 'nve' if not r['nvt'] else 'nvt'
    log = STRIP.sub('', open(f'{wd}/{name}.log', errors='replace').read())
    r['time_step_log'] = sorted(set(re.findall(r'time_step\s+([0-9.]+)\s*fs', log)))
    pc = re.findall(r'FRAGENS plan change #\d+: (\d+) -> (\d+) variant\(s\), dE_jump = (-?[0-9.eE+-]+|n/a) Eh', log)
    dj = [float(x[2]) * K for x in pc if x[2] != 'n/a']
    vr = []   # (weight, unweighted dE_jump kcal/mol) per variant react rebuild
    for m in re.finditer(r'FRAGENS variant react rebuild: \S+ \(\+\d+ -\d+ bonds\), weight ([0-9.]+), dE_jump = (\S+) Eh', log):
        if m.group(2) != 'nan': vr.append((float(m.group(1)), float(m.group(2)) * K))
    mj = [float(x) * K for x in re.findall(r'REACT rebuild #\d+: \d+ bonds, dE_jump = (-?[0-9.eE+-]+) Eh', log)]
    r.update(plan_changes=len(pc), plan_dEjump_abs=sum(abs(x) for x in dj),
             variant_rebuilds=len(vr), vr_max_unw=max([abs(d) for w, d in vr], default=0.0), vr_max_w=max([abs(w * d) for w, d in vr], default=0.0),
             vr_n_gt8=sum(abs(d) > 8.0 for w, d in vr), master_rebuilds=len(mj), master_max=max([abs(x) for x in mj], default=0.0),
             nan_energy=bool(re.search(r'Final Energy: *-?nan', log, re.I)))
    f = glob.glob(f'{wd}/**/*.md.csv', recursive=True)
    if f:
        rows = [x for x in (l.split(';') for l in open(f[0], encoding='utf-8-sig').read().splitlines()[1:]) if len(x) >= 16]
        t = np.array([float(x[1]) for x in rows]) * 1000.0; e = np.array([float(x[6]) for x in rows])
        r.update(rows=len(rows), t_end_fs=float(t[-1]) if len(t) else 0.0, nan_csv=bool(np.isnan(e).any()))
        if len(t) > 2 and np.isfinite(e).all() and not r['nvt']:
            r['drift'] = float(np.polyfit(t / 1000.0, e * K, 1)[0]); r['max_row_jump'] = float(np.max(np.abs(np.diff(e))) * K)
    r['dmin'] = dmin_traj(f'{wd}/**/*.trj.xyz')
    tmax = 1999.0 if r['nvt'] else 999.0
    r['collapse'] = bool(r['rc'] != 0 or r['nan_energy'] or r.get('nan_csv') or r.get('t_end_fs', 0) < tmax or r['dmin'] < 0.5)
    return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma')
    ap.add_argument('--arms', default='B0,V1a,BL'); ap.add_argument('--systems', default='amide_w30,mamide_w25')
    ap.add_argument('--seeds', default='42,43,44'); ap.add_argument('--nvt', type=int, default=0)
    ap.add_argument('--out', default=f'{HERE}/runs'); ap.add_argument('--diag', action='store_true')
    ap.add_argument('--analyze', action='store_true'); a = ap.parse_args(); b = os.path.abspath(a.curcuma)
    os.makedirs(a.out, exist_ok=True)
    jobs = [(s, arm, int(sd)) for arm in a.arms.split(',') for s in a.systems.split(',') for sd in a.seeds.split(',')]
    res = []
    for s, arm, sd in jobs:
        tag = f'{s}_{arm}_s{sd}' + (f'_nvt{a.nvt}' if a.nvt else '')
        if a.analyze:
            p = f'{a.out}/{tag}/done.json'
            if os.path.exists(p): res.append(analyse(json.load(open(p))))
        else:
            res.append(job(b, a.out, s, arm, sd, a.nvt, a.diag))
    if not a.analyze: return
    json.dump(res, open(f'{a.out}/q13_md{"_nvt%d" % a.nvt if a.nvt else ""}.json', 'w'), indent=1)
    print(f'binary {b}  out {a.out}')
    print(f'{"system":10s} {"arm":4s} {"seed":>4s} {"rc":>2s} {"dt":>6s} {"t_end":>6s} {"drift":>7s} {"rowjmp":>6s} {"plan":>5s} {"|dEj|":>7s} '
          f'{"vrb":>5s} {"vmaxU":>6s} {"vmaxW":>6s} {">8":>3s} {"mrb":>5s} {"mmax":>6s} {"dmin":>5s} coll')
    for r in res:
        print(f'{r["sys"]:10s} {r["arm"]:4s} {r["seed"]:4d} {r["rc"]:2d} {",".join(r["time_step_log"]) or "?":>6s} {r.get("t_end_fs", 0):6.1f} '
              f'{r.get("drift", float("nan")):+7.2f} {r.get("max_row_jump", float("nan")):6.2f} {r["plan_changes"]:5d} {r["plan_dEjump_abs"]:7.2f} '
              f'{r["variant_rebuilds"]:5d} {r["vr_max_unw"]:6.2f} {r["vr_max_w"]:6.2f} {r["vr_n_gt8"]:3d} {r["master_rebuilds"]:5d} {r["master_max"]:6.2f} '
              f'{r["dmin"]:5.2f} {str(r["collapse"])[0]}')
    print('medians per system and arm (n = seeds): drift kcal/mol/ps, master plan changes (sum), largest variant jump (kcal/mol, unweighted), collapses')
    for s in a.systems.split(','):
        for arm in a.arms.split(','):
            R = [r for r in res if r['sys'] == s and r['arm'] == arm]
            if not R: continue
            d = [r['drift'] for r in R if 'drift' in r]
            print(f'  {s:10s} {arm:4s} n = {len(R)} drift {statistics.median(d) if d else float("nan"):+6.2f}  plan {statistics.median(r["plan_changes"] for r in R):6.0f} '
                  f'(sum {sum(r["plan_changes"] for r in R)})  vmaxU {max(r["vr_max_unw"] for r in R):6.2f}  vmaxW {max(r["vr_max_w"] for r in R):5.2f}  '
                  f'collapse {sum(r["collapse"] for r in R)}/{len(R)}')


if __name__ == '__main__':
    main()
