#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP-Q F1.25 part B (b, c); AI-generated, machine-run only, not reviewed).
"""F1.25 react MD of N anions with the anionic-site rule: does V1a (N,P only) keep react NVE stable?

Systems (f125_build.py, constructed, not equilibrated, q -1): amide-water30 (NH2- + 30 H2O), methylamide-water25 (CH3NH- + 25 H2O),
nh3oh-w6 (frame 0 of the relaxed GFN2 path of f125_scan.py: NH3 + OH- + 6 H2O).
Arms (each + Q7 BASE flags: revgfnff preset b2, react, react_frag_charge_ensemble, react_frag_proton_assign, disp_c6_fused false,
cache_topology false, rev_dt_cap 0, 1 thread, harmonic spheric wall centroid radius + 2 A):
  off | V1a (rev_anion_hyb_protonated true, rev_anion_hyb_elements N,P) | all (F1.22 rule, every element; only for scale)
Protocol per run (seeds 42-44): (1) 20 fs NVT csvr 800 K (coupling 10 fs, dt 0.25 fs, Maxwell start at 800 K);
(2) 1 ps NVE from its restart (thermostat none, currentStep 0), dt 0.25 fs (= the dt the Q8/Q9 NVE runs really used: the restart
dT overrides -md.time_step, Q8 correction), csv row every 0.25 fs, trajectory every 2 fs, verbosity 2 (FRAGENS lines).
The time step of the NVE run is read back from its log ('time_step ... fs') and from the restart dT.
Per NVE run: rc, NaN, t_end, E0, drift (linear fit of Etot, kcal/mol/ps), dEtot, FRAGENS plan changes and the sum / sum|.| of their
dE_jump, variant react rebuilds, REACT bond formed/broken events (lines with '(t ='), smallest atom-atom distance over the trajectory.
Collapse = rc != 0, NaN, t_end < 1000 fs or a distance < 0.5 A in a dumped frame (fixed before the runs).
(c) firing: for the V1a and all runs every 10th trajectory frame (20 fs) as a fresh -sp with the arm's flags and off: fired =
energy differs (fire_scan doc), sites from the verbosity-3 lines of the master, first time fired, median dE of the fired frames.
usage: systemd-run --user --scope -p MemoryMax=16G python3 f125_md.py BIN [--jobs 6] [--analyze] > f125_md.out  (runs in f125_sp/md)
"""
import argparse, glob, json, os, re, subprocess, sys, statistics
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q7'); sys.path.insert(0, HERE)
from q7_md import BASE, read_xyz, wall_radius  # noqa: E402

OUT = f'{HERE}/f125_sp/md'
K = 627.5094740631
LIB = f'{REPO}/test_cases/structures/clusters'
# library copies (structlib add after the runs; coordinates identical to the f125_sp/structs files the runs used, comment line rewritten)
SYS = {'amide_w30': f'{LIB}/amide-water30.xyz', 'mamide_w25': f'{LIB}/methylamide-water25.xyz',
       'nh3oh_w6': f'{LIB}/nh3-hydroxide-water6.gfn2-scan0.xyz'}
ARMS = {'off': [], 'V1a': ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P'],
        'all': ['-gfnff.rev_anion_hyb_protonated', 'true']}
SEEDS = [42, 43, 44]
STRIP = re.compile(r'\x1b\[[0-9;]*m')


def base(v):
    b = list(BASE); b[b.index('-verbosity') + 1] = v; return b


def prepare():
    p = f'{HERE}/f125_sp/structs/nh3oh-w6-frame0.xyz'
    if not os.path.exists(SYS['nh3oh_w6']) and not os.path.exists(p):
        from f125_scan import read_frames
        from g1_carried_scan import write_path
        sym, X = read_frames(f'{HERE}/f125_sp/scan/xtb/xtbscan.log')[0]; write_path(p, sym, [X])


def runlog(binary, wd, argv, name):
    open(f'{wd}/{name}.cmd', 'w').write(' '.join(argv) + '\n')
    with open(f'{wd}/{name}.log', 'w') as lf:
        return subprocess.run([binary, *argv], cwd=wd, stdout=lf, stderr=subprocess.STDOUT).returncode


def job(binary, sysn, arm, seed):
    wd = f'{OUT}/{sysn}_{arm}_s{seed}'; os.makedirs(wd, exist_ok=True)
    if os.path.exists(f'{wd}/done.json'): return json.load(open(f'{wd}/done.json'))
    atoms = read_xyz(SYS[sysn]); open(f'{wd}/input.xyz', 'w').write(open(SYS[sysn]).read())
    common = [*ARMS[arm], '-gfnff.topology_mode', 'react', '-charge', '-1', '-md.wall_radius', str(wall_radius(atoms))]
    a1 = ['-md', 'input.xyz', *base('1'), *common, '-maxtime', '20', '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10',
          '-temperature', '800', '-seed', str(seed), '-md.dump_frequency', '8', '-md.print_frequency', '1']
    rc1 = runlog(binary, wd, a1, 'nvt')
    fin = f'{wd}/input.snapshots/input.final.json'
    st = json.load(open(fin)); dt_restart = st['MD'].get('dT')
    st['MD']['thermostat'] = 'none'; st['MD']['MaxTime'] = 1000.0; st['MD']['currentStep'] = 0.0
    os.makedirs(f'{wd}/nve', exist_ok=True); json.dump(st, open(f'{wd}/nve/start.json', 'w'))
    open(f'{wd}/nve/input.xyz', 'w').write(open(SYS[sysn]).read())
    a2 = ['-md', 'input.xyz', *base('2'), *common, '-md.restart_file', 'start.json', '-maxtime', '1000', '-md.time_step', '0.25',
          '-md.thermostat', 'none', '-md.dump_frequency', '8', '-md.print_frequency', '0.25']
    rc2 = runlog(binary, f'{wd}/nve', a2, 'nve')
    r = {'sys': sysn, 'arm': arm, 'seed': seed, 'rc_nvt': rc1, 'rc': rc2, 'dt_restart': dt_restart}
    json.dump(r, open(f'{wd}/done.json', 'w')); return r


def analyse(r):
    wd = f'{OUT}/{r["sys"]}_{r["arm"]}_s{r["seed"]}/nve'
    log = STRIP.sub('', open(f'{wd}/nve.log', errors='replace').read())
    m = re.findall(r'time_step\s+([0-9.]+)\s*fs', log); r['time_step_log'] = sorted(set(m))
    pc = re.findall(r'FRAGENS plan change #\d+: (\d+) -> (\d+) variant\(s\), dE_jump = (-?[0-9.eE+-]+|nan) Eh', log)
    dj = [float(x[2]) * K for x in pc if x[2] != 'nan']
    r.update(plan_changes=len(pc), plan_dEjump_sum=sum(dj), plan_dEjump_abs=sum(abs(x) for x in dj), plan_dEjump_nan=sum(x[2] == 'nan' for x in pc),
             variant_rebuilds=log.count('FRAGENS variant react rebuild'),
             bond_formed=len(re.findall(r'REACT bond formed: \S+ \(t =', log)), bond_broken=len(re.findall(r'REACT bond broken: \S+ \(t =', log)),
             nan_energy=bool(re.search(r'Final Energy: *-?nan', log, re.I)))
    f = glob.glob(f'{wd}/**/*.md.csv', recursive=True)
    if f:
        rows = [x for x in (l.split(';') for l in open(f[0], encoding='utf-8-sig').read().splitlines()[1:]) if len(x) >= 16]
        t = np.array([float(x[1]) for x in rows]) * 1000.0; e = np.array([float(x[6]) for x in rows])
        r.update(rows=len(rows), t_end_fs=float(t[-1]) if len(t) else 0.0, E0=float(e[0]) if len(e) else None, nan_csv=bool(np.isnan(e).any()))
        if len(t) > 2 and np.isfinite(e).all():
            r['drift'] = float(np.polyfit(t / 1000.0, e * K, 1)[0]); r['dEtot'] = float((e[-1] - e[0]) * K)
            r['max_row_jump'] = float(np.max(np.abs(np.diff(e))) * K)
    tr = glob.glob(f'{wd}/**/*.trj.xyz', recursive=True); dmin = 9.9
    if tr:
        L = open(tr[0]).read().splitlines(); i = 0
        while i < len(L) and L[i].strip():
            n = int(L[i]); X = np.array([[float(v) for v in l.split()[1:4]] for l in L[i + 2:i + 2 + n]]); i += n + 2
            D = np.linalg.norm(X[:, None] - X[None], axis=2) + 10 * np.eye(n); dmin = min(dmin, float(D.min()))
    r['dmin'] = dmin
    r['collapse'] = bool(r['rc'] != 0 or r['nan_energy'] or r.get('nan_csv') or r.get('t_end_fs', 0) < 999.0 or dmin < 0.5)
    return r


def sp(binary, d, fn, extra, verb):
    cmd = [binary, '-sp', fn, '-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true',
           '-gfnff.react_frag_proton_assign', 'true', '-gfnff.disp_c6_fused', 'false', '-gfnff.cache_topology', 'false', *extra,
           '-charge', '-1', '-no_bmt', '-threads', '1', '-verbosity', verb]
    out = STRIP.sub('', subprocess.run(cmd, cwd=d, capture_output=True, text=True, errors='replace').stdout)
    m = re.findall(r'Final Energy: *(-?[0-9.]+) Eh', out)
    return (float(m[-1]) if m else None), out


def fire_scan(binary, r):
    """(c): every 10th dumped NVE frame (20 fs) as a fresh -sp with the arm's flags and with off; fired = |E_arm - E_off| > 1e-7 Eh
    (the rule acts in some charge variant of the ensemble); sites = atoms in 'hyb a -> b' lines at verbosity 3. The lines come only
    from the master instance (the ensemble variants run silent), so a site fired only inside a variant shows as fired without site
    (first version counted the lines alone, incl. 'not changed' lines; replaced Dec 16 after nh3oh 'all' showed 0 lines but dE != 0)."""
    wd = f'{OUT}/{r["sys"]}_{r["arm"]}_s{r["seed"]}'; fo = f'{wd}/fire3.json'
    if os.path.exists(fo): return json.load(open(fo))
    tr = glob.glob(f'{wd}/nve/**/*.trj.xyz', recursive=True); res = []
    if not tr: return res
    L = open(tr[0]).read().splitlines(); frames, i = [], 0
    while i < len(L) and L[i].strip():
        n = int(L[i]); frames.append(L[i:i + 2 + n]); i += n + 2
    os.makedirs(f'{wd}/fire', exist_ok=True)
    for k in range(0, len(frames), 10):
        fn = f'f{k}.xyz'; open(f'{wd}/fire/{fn}', 'w').write('\n'.join([frames[k][0], ''] + frames[k][2:]) + '\n')
        ea, out = sp(binary, f'{wd}/fire', fn, ARMS[r['arm']], '3'); eo, _ = sp(binary, f'{wd}/fire', fn, [], '1')
        sites = sorted({int(x) for x in re.findall(r'rev_anion_hyb_protonated: atom (\d+) \(Z=\d+, \d+ neighbours\) hyb', out)})
        dE = (ea - eo) * K if ea is not None and eo is not None else None
        res.append({'frame': k, 't_fs': 2.0 * k, 'sites': sites, 'dE': dE, 'fired': dE is not None and abs(dE) > 1e-7 * K})
        os.remove(f'{wd}/fire/{fn}')
    json.dump(res, open(fo, 'w')); return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--jobs', type=int, default=6)
    ap.add_argument('--analyze', action='store_true'); a = ap.parse_args(); b = os.path.abspath(a.curcuma)
    os.makedirs(OUT, exist_ok=True); prepare()
    jobs = [(s, arm, sd) for s in SYS for arm in ARMS for sd in SEEDS]
    if a.analyze: res = [json.load(open(f'{OUT}/{s}_{arm}_s{sd}/done.json')) for s, arm, sd in jobs]
    else:
        with ThreadPoolExecutor(a.jobs) as ex: res = list(ex.map(lambda j: job(b, *j), jobs))
    res = [analyse(r) for r in res]
    with ThreadPoolExecutor(a.jobs) as ex:
        fires = list(ex.map(lambda r: fire_scan(b, r) if r['arm'] != 'off' else [], res))
    for r, f in zip(res, fires):
        r['fire_frames'] = sum(1 for x in f if x['fired']); r['fire_n'] = len(f)
        r['fire_sites'] = sorted({s for x in f for s in x['sites']}); r['fire_first_fs'] = next((x['t_fs'] for x in f if x['fired']), None)
        dd = [x['dE'] for x in f if x['fired']]; r['fire_dE_median'] = float(np.median(dd)) if dd else None
    json.dump(res, open(f'{HERE}/f125_md.json', 'w'), indent=1)
    print(f'binary {b}')
    print(f'{"system":10s} {"arm":4s} {"seed":>4s} {"rc":>2s} {"dt":>5s} {"t_end":>6s} {"drift":>7s} {"dEtot":>7s} {"rowjmp":>6s} {"plan":>4s} {"sum dEj":>8s} '
          f'{"|dEj|":>6s} {"vrb":>4s} {"form":>4s} {"brk":>4s} {"dmin":>5s} {"coll":>4s} {"fire":>7s} {"t1st":>5s} sites')
    for r in res:
        print(f'{r["sys"]:10s} {r["arm"]:4s} {r["seed"]:4d} {r["rc"]:2d} {",".join(r["time_step_log"]) or "?":>5s} {r.get("t_end_fs", 0):6.1f} {r.get("drift", float("nan")):+7.2f} '
              f'{r.get("dEtot", float("nan")):+7.2f} {r.get("max_row_jump", float("nan")):6.2f} {r["plan_changes"]:4d} {r["plan_dEjump_sum"]:+8.2f} {r["plan_dEjump_abs"]:6.2f} '
              f'{r["variant_rebuilds"]:4d} {r["bond_formed"]:4d} {r["bond_broken"]:4d} {r["dmin"]:5.2f} {str(r["collapse"])[0]:>4s} '
              f'{(str(r["fire_frames"]) + "/" + str(r["fire_n"])) if r["arm"] != "off" else "-":>7s} {r["fire_first_fs"] if r["fire_first_fs"] is not None else "-":>5} {r["fire_sites"]} {"" if r.get("fire_dE_median") is None else f"dE med {r['fire_dE_median']:+.1f}"}')
    print('medians per system and arm (n = 3 seeds): drift kcal/mol/ps, plan changes, bond events (formed + broken), collapses')
    for s in SYS:
        for arm in ARMS:
            R = [r for r in res if r['sys'] == s and r['arm'] == arm]; d = [r['drift'] for r in R if 'drift' in r]
            print(f'  {s:10s} {arm:4s} drift {statistics.median(d) if d else float("nan"):+6.2f} (n = {len(d)})  plan {statistics.median(r["plan_changes"] for r in R):6.0f} '
                  f'(sum {sum(r["plan_changes"] for r in R)})  bonds {statistics.median(r["bond_formed"] + r["bond_broken"] for r in R):5.0f}  collapse {sum(r["collapse"] for r in R)}/{len(R)}')


if __name__ == '__main__':
    main()
