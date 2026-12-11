#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 16, 2026, RWP-Q F1.25 part B (a); AI-generated, machine-run only, not reviewed).
"""F1.25 (a): smoothness of the anionic-site rule along a proton-transfer path NH3 + OH- <-> NH2- + H2O in a 6-water cluster.

Path: relaxed GFN2 scan (xtb 6.7.1, --opt, charge -1) of the start nh3-hydroxide-water6 (f125_build.py), concerted scan of
r(N-H*) 1.00 -> 1.90 A and r(O-H*) 1.90 -> 1.00 A in 37 points (H* = the NH3 hydrogen closest to the OH- oxygen), harmonic
constraints (force constant 1.0). A first try with r(N-H*) alone (1.00 -> 2.00, 41 points) let the proton jump to O between two
frames (r(O-H*) 1.26 -> 1.06) and was replaced (post hoc, after seeing that jump). The frames are geometries only, NO reference
energies (task: smoothness, not a DFT comparison).
curcuma (release_m) per arm, react flags of F0.2 + disp_c6_fused false, -charge -1:
  fresh      every frame a new calculator (batch without reuse)
  fwd / bwd  topology CARRIED frame to frame (-batch_reuse_topology true, react_check_every 1), as Q6 g1_carried_scan
  fine10_fwd / fine10_bwd  9 interpolated geometries between neighbour frames (carried)
Arms: off (b2) | V1a (rev_anion_hyb_protonated true, elements N,P) | all (F1.22 rule, every candidate element; only for scale).
Metrics: largest neighbour step of E per arm on the path (kcal/mol); largest neighbour step of dE = E_arm - E_off; frames where
dE != 0 (the rule fired in at least one charge variant of the ensemble).
usage: python3 f125_scan.py [--jobs 3] > f125_scan.out   (work dir f125_sp/scan, not for commit)
"""
import argparse, json, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, f'{REPO}/test_cases/revgfnff_q6')
from g1_carried_scan import build_path, write_path  # noqa: E402

K = 627.5094740631
BIN = f'{REPO}/release_m/curcuma'
WD = f'{HERE}/f125_sp/scan'
REACT = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true',
         '-gfnff.react_frag_proton_assign', 'true', '-gfnff.disp_c6_fused', 'false', '-gfnff.cache_topology', 'false']
ARMS = {'off': [], 'V1a': ['-gfnff.rev_anion_hyb_protonated', 'true', '-gfnff.rev_anion_hyb_elements', 'N,P'],
        'all': ['-gfnff.rev_anion_hyb_protonated', 'true']}
MODES = ['fresh', 'fwd', 'bwd', 'fine10_fwd', 'fine10_bwd']


def read_frames(p):
    L = open(p).read().splitlines(); out, i = [], 0
    while i < len(L) and L[i].strip():
        n = int(L[i]); rows = [l.split() for l in L[i + 2:i + 2 + n]]
        out.append(([r[0].capitalize() for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows]))); i += n + 2
    return out


def xtb_scan():
    d = f'{WD}/xtb'; os.makedirs(d, exist_ok=True)
    if os.path.exists(f'{d}/xtbscan.log'): return read_frames(f'{d}/xtbscan.log')
    sym, X = read_frames(f'{HERE}/f125_sp/structs/nh3-hydroxide-water6.xyz')[0]
    o = sym.index('O'); hs = [k for k in range(1, 4)]; hstar = min(hs, key=lambda k: np.linalg.norm(X[k] - X[o]))
    open(f'{d}/scan.inp', 'w').write(f'$constrain\n force constant=1.0\n distance: 1, {hstar + 1}, 1.00\n distance: {o + 1}, {hstar + 1}, 1.90\n'
                                  f'$scan\n mode=concerted\n 1: 1.00, 1.90, 37\n 2: 1.90, 1.00, 37\n$end\n')
    write_path(f'{d}/start.xyz', sym, [X])
    with open(f'{d}/xtb.out', 'w') as f:
        subprocess.run(['xtb', 'start.xyz', '--gfn', '2', '--chrg', '-1', '--opt', '--input', 'scan.inp'], cwd=d, stdout=f,
                       stderr=subprocess.STDOUT, env={**os.environ, 'OMP_NUM_THREADS': '1'}, check=True)
    json.dump({'hstar_index0': hstar, 'O_index0': o}, open(f'{d}/meta.json', 'w'))
    return read_frames(f'{d}/xtbscan.log')


def run(arm, sym, frames, mode):
    fr, idx = build_path(frames, mode)
    d = tempfile.mkdtemp(prefix=f'{arm}_{mode}_', dir=WD); write_path(f'{d}/p.xyz', sym, fr)
    cmd = [BIN, '-sp', 'p.xyz', *REACT, *ARMS[arm], '-charge', '-1', '-batch', 'true', '-batch_out', 'p.jsonl', '-no_bmt',
           '-threads', '1', '-verbosity', '0']
    if mode != 'fresh': cmd += ['-batch_reuse_topology', 'true', '-gfnff.react_check_every', '1']
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, timeout=7200)
    open(f'{d}/run.log', 'w').write(' '.join(cmd) + '\n' + p.stdout + p.stderr)
    E = [None] * len(fr)
    if os.path.exists(f'{d}/p.jsonl'):
        for line in open(f'{d}/p.jsonl'):
            r = json.loads(line); E[r['frame']] = r.get('energy_eh')
    return {'rc': p.returncode, 'E': E, 'idx': idx, 'dir': d}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--jobs', type=int, default=3); a = ap.parse_args()
    os.makedirs(WD, exist_ok=True)
    fr = xtb_scan(); sym = fr[0][0]; X = [x for _, x in fr]
    meta = json.load(open(f'{WD}/xtb/meta.json')); hs, o = meta['hstar_index0'], meta['O_index0']
    rNH = [float(np.linalg.norm(x[0] - x[hs])) for x in X]; rOH = [float(np.linalg.norm(x[o] - x[hs])) for x in X]
    Ex = [float(re.search(r'energy:\s*(-?\d+\.\d+)', l).group(1)) for l in open(f'{WD}/xtb/xtbscan.log') if 'energy:' in l]
    print(f'path: {len(X)} frames, r(N-H*) {rNH[0]:.3f} -> {rNH[-1]:.3f} A, r(O-H*) {rOH[0]:.3f} -> {rOH[-1]:.3f} A; '
          f'GFN2 E range {(max(Ex) - min(Ex)) * K:.2f} kcal/mol, largest GFN2 step {np.max(np.abs(np.diff(Ex))) * K:.2f}')
    tasks = [(arm, m) for arm in ARMS for m in MODES]
    with ThreadPoolExecutor(a.jobs) as ex: res = dict(zip(tasks, ex.map(lambda t: run(t[0], sym, X, t[1]), tasks)))
    R = {'rNH': rNH, 'rOH': rOH, 'E_gfn2': Ex, 'arms': {}}
    print('largest neighbour step (kcal/mol) at original frames [fine grid]; dE = E_arm - E_off')
    print(f'{"arm":4s} {"mode":11s} {"rc":>2s} {"maxstep E":>10s} {"at rNH":>7s} {"fine":>8s} {"maxstep dE":>10s} {"at rNH":>7s} {"dE min..max":>16s} {"fired":>6s}')
    for (arm, m), r in res.items():
        o = {'rc': r['rc']}
        if any(e is None for e in r['E']): o['failed'] = True; print(arm, m, 'FAILED', r['dir']); R['arms'].setdefault(arm, {})[m] = o; continue
        Ef = np.array(r['E']) * K; E = Ef[r['idx']]; st = np.abs(np.diff(E)); o.update(E_kcal=E.tolist(), max_step=float(st.max()), at=int(st.argmax()),
                                                                                   max_fine=float(np.abs(np.diff(Ef)).max()))
        if arm != 'off' and not res[('off', m)]['E'].count(None):
            Eo = np.array(res[('off', m)]['E']) * K; dE = Ef - Eo; dEo = dE[r['idx']]; sd = np.abs(np.diff(dEo))
            o.update(dE=dEo.tolist(), max_dstep=float(sd.max()), at_d=int(sd.argmax()), fired=int((np.abs(dEo) > 1e-6).sum()),
                     max_dstep_fine=float(np.abs(np.diff(dE)).max()))
        R['arms'].setdefault(arm, {})[m] = o
        ds = f'{o["max_dstep"]:10.2f} {rNH[o["at_d"]]:7.3f} {min(o["dE"]):7.2f}..{max(o["dE"]):7.2f} {o["fired"]:6d}' if 'dE' in o else ''
        print(f'{arm:4s} {m:11s} {r["rc"]:2d} {o["max_step"]:10.2f} {rNH[o["at"]]:7.3f} {o["max_fine"]:8.2f} {ds}')
    print('per frame (fwd, carried): rNH rOH  E_off  dE_V1a  dE_all (kcal/mol, E_off relative to its first frame)')
    if all('E_kcal' in R['arms'][a].get('fwd', {}) for a in ARMS):
        e0 = R['arms']['off']['fwd']['E_kcal'][0]
        for k in range(len(X)):
            print(f'  {rNH[k]:.3f} {rOH[k]:.3f} {R["arms"]["off"]["fwd"]["E_kcal"][k] - e0:8.2f} {R["arms"]["V1a"]["fwd"]["dE"][k]:8.2f} {R["arms"]["all"]["fwd"]["dE"][k]:8.2f}')
    json.dump(R, open(f'{HERE}/f125_scan.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
