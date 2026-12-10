#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 14, 2026, RWP-Q F1.22; AI-generated, machine-run only, not reviewed).
"""F1.22 react MD with rev_anion_hyb_protonated (switch on vs off), Q7 BASE flags (react, frag ensemble, proton assign).

Systems: cl_w30 (test_cases/revgfnff_q7/structs, q -1: Cl- has no lone-pair site, so the rule can fire only after a proton
transfer makes OH-) and hydroxide-water30 (library, q -1: OH- in the cl_w30 water shell, unequilibrated; the rule fires on the
OH- of every variant whose OH- group carries the -1).
  short  20 fs, csvr 300 K, 0.25 fs, verbosity 3 (lines of the rule counted per call), seed 42
  nve    1 ps NVE from 300 K Maxwell velocities, 0.125 fs, spheric wall as Q8, seeds 42-44
Per run: rc, NaN in the energy lines and in the csv Etot, E0, drift (linear fit of Etot of the semicolon md.csv as\nq8_analyze.csv_rows, kcal/mol/ps), number of 'FRAGENS plan change'
and 'FRAGENS variant react rebuild' lines (fragment-charge events), 'REACT bond' lines.
usage: systemd-run --user --scope -p MemoryMax=16G python3 f122_md.py BIN OUTDIR [--jobs 6] > f122_md.out  (OUTDIR not for commit)
"""
import argparse, csv, glob, json, math, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q7')
from q7_md import BASE, read_xyz, wall_radius  # noqa: E402

SYS = {'cl_w30': (f'{REPO}/test_cases/revgfnff_q7/structs/cl_w30.xyz', -1),
       'oh_w30': (f'{REPO}/test_cases/structures/clusters/hydroxide-water30.xyz', -1)}
FLAG = '-gfnff.rev_anion_hyb_protonated'
K = 627.5094740631


def base(v):
    b = [x for x in BASE]
    i = b.index('-verbosity'); b[i + 1] = v
    return b


def analyse(wd):
    """Etot (column 6, Eh) over time (column 1, ps) of the semicolon csv as q8_analyze.csv_rows; drift = slope in kcal/mol/ps."""
    f = glob.glob(f'{wd}/**/*.md.csv', recursive=True)
    if not f: return {}
    rows = [r for r in (l.split(';') for l in open(f[0], encoding='utf-8-sig').read().splitlines()[1:]) if len(r) >= 16]
    t = np.array([float(x[1]) for x in rows]) * 1000.0; e = np.array([float(x[6]) for x in rows])
    out = {'rows': len(rows), 't_end_fs': float(t[-1]) if len(t) else None, 'E0': float(e[0]) if len(e) else None,
           'nan_csv': bool(np.isnan(e).any())}
    if len(t) > 2 and np.isfinite(e).all():
        out['drift_kcal_ps'] = float(np.polyfit(t / 1000.0, e * K, 1)[0]); out['dEtot_kcal'] = float((e[-1] - e[0]) * K)
    return out


def job(a, sysn, kind, seed, on):
    xyz, q = SYS[sysn]
    wd = f'{a.out}/{kind}/{sysn}_s{seed}_{"on" if on else "off"}'
    os.makedirs(wd, exist_ok=True)
    atoms = read_xyz(xyz)
    with open(xyz) as f, open(f'{wd}/input.xyz', 'w') as g: g.write(f.read())
    if kind == 'short':
        argv = ['-md', 'input.xyz', *base('3'), '-gfnff.topology_mode', 'react', '-maxtime', '20', '-md.time_step', '0.25',
                '-md.thermostat', 'csvr', '-md.coupling', '10', '-temperature', '300', '-seed', str(seed), '-md.dump_frequency', '4']
    else:
        argv = ['-md', 'input.xyz', *base('1'), '-gfnff.topology_mode', 'react', '-maxtime', '1000', '-md.time_step', '0.125',
                '-md.thermostat', 'none', '-temperature', '300', '-seed', str(seed), '-md.dump_frequency', '8', '-md.print_frequency', '0.25',
                '-md.wall_radius', str(wall_radius(atoms))]
    argv += ['-charge', str(q), FLAG, 'true' if on else 'false']
    open(f'{wd}/cmd.txt', 'w').write(' '.join(argv) + '\n')
    with open(f'{wd}/md.log', 'w') as lf:
        rc = subprocess.run([a.curcuma, *argv], cwd=wd, stdout=lf, stderr=subprocess.STDOUT).returncode
    log = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{wd}/md.log', errors='replace').read())
    r = {'sys': sysn, 'kind': kind, 'seed': seed, 'on': on, 'rc': rc, 'nan_energy': bool(re.search(r'Final Energy: *-?nan', log, re.I)),
         'plan_changes': log.count('FRAGENS plan change'), 'variant_rebuilds': log.count('FRAGENS variant react rebuild'),
         'react_bond': len(re.findall(r'REACT bond (?:formed|broken)', log)),
         'rule_lines': log.count('rev_anion_hyb_protonated: atom') - log.count('not changed'),
         'rule_skipped': log.count('not changed: group')}  # note: SimpleMD runs the method below verbosity 3, so these stay 0
    r.update(analyse(wd))
    json.dump(r, open(f'{wd}/result.json', 'w'))
    return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('out'); ap.add_argument('--jobs', type=int, default=6)
    ap.add_argument('--analyze', action='store_true', help='re-read finished run directories, no new runs')
    a = ap.parse_args(); a.curcuma = os.path.abspath(a.curcuma); a.out = os.path.abspath(a.out)
    if a.analyze:
        res = []
        for f in sorted(glob.glob(f'{a.out}/*/*/result.json')):
            r = json.load(open(f)); r.pop('nan', None); r.pop('steps', None); r.pop('csv_cols', None); wd = os.path.dirname(f)
            log = re.sub(r'\x1b\[[0-9;]*m', '', open(f'{wd}/md.log', errors='replace').read())
            r['nan_energy'] = bool(re.search(r'Final Energy: *-?nan', log, re.I)); r.update(analyse(wd)); res.append(r)
        summary(res, a.out); return
    jobs = [(s, 'short', 42, on) for s in SYS for on in (False, True)]
    jobs += [(s, 'nve', sd, on) for s in SYS for sd in (42, 43, 44) for on in (False, True)]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(lambda j: job(a, *j), jobs))
    summary(res, a.out)


def summary(res, out):
    json.dump(res, open(f'{out}/f122_md.json', 'w'), indent=1)
    print(f'{"system":7s} {"kind":5s} {"seed":>4s} {"arm":3s} {"rc":>2s} {"NaN":>3s} {"t_end":>6s} {"E0 (Eh)":>13s} {"drift":>8s} {"plan":>4s} {"var":>4s} {"bonds":>5s}')
    for r in sorted(res, key=lambda r: (r['sys'], r['kind'], r['seed'], r['on'])):
        nan = r.get('nan_energy') or r.get('nan_csv')
        print(f'{r["sys"]:7s} {r["kind"]:5s} {r["seed"]:4d} {"on" if r["on"] else "off":3s} {r["rc"]:2d} {str(bool(nan))[0]:>3s} {r.get("t_end_fs") or 0:6.1f} '
              f'{r.get("E0") or float("nan"):13.6f} {r.get("drift_kcal_ps", float("nan")):+8.2f} {r["plan_changes"]:4d} {r["variant_rebuilds"]:4d} {r["react_bond"]:5d}')
    for s in sorted({r['sys'] for r in res}):
        for on in (False, True):
            d = [r['drift_kcal_ps'] for r in res if r['sys'] == s and r['kind'] == 'nve' and r['on'] == on and 'drift_kcal_ps' in r]
            if d: print(f'median NVE drift {s} {"on" if on else "off"}: {float(np.median(d)):+.2f} kcal/mol/ps (n = {len(d)})')


if __name__ == '__main__':
    main()
