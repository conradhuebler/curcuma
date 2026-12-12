#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q19; AI-generated, machine-run only, not reviewed).
"""Q19 MD of rev_well_tail_match_skip_h (Q17) where a heavy-atom bond is stretched. One job per call.
Arms (pre-registered, docs/REV_GFNFF_Q19_SKIP_H_MD_2026-12-25.md):
  B0     = react_contact_window_pair true, _skip F-H, react_corner_consistent true, react_undo_energy_consistent true
  B0Xh   = B0 + rev_well_tail_match_skip_h true
  V1a    = B0 + rev_anion_hyb_protonated true, rev_anion_hyb_elements N,P
  V1aXh  = V1a + rev_well_tail_match_skip_h true
  V1aXhS = V1aXh + react_frag_heavy_split_blend true
  GFN2   = -method gfn2 (only part b gas phase), same MD driver, wall, dt, thermostat and seed
Parts:
  a  mamide_w25 (CH3NH- + 25 H2O), Q13 NVT protocol (q13_md.job, nvt) at verbosity 2 (as Q14 K1), 800 / 1000 K, 2 ps
  c  amide_w30, mamide_w25, Q13 NVE protocol unchanged (q13_md.job, nvt 0)
  b  runs_inputs/<sys>.xyz (q19_systems.py), q 0, NVT csvr 10 fs, 2 ps, dt 0.25 fs, Maxwell start, verbosity 2 (rev arms),
     Q7 BASE flags (react, ensemble, proton assignment, 1 thread, harmonic spheric wall at wall_radius), traj every 10 fs
usage: python3 q19_md.py BIN --part a|b|c --arm ARM --sys SYS --seed N [--temp T] --out DIR"""
import argparse, json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'revgfnff_q13'))
import q13_md as Q  # noqa: E402
from q7_md import BASE, read_xyz, wall_radius  # noqa: E402

XH = ['-gfnff.rev_well_tail_match_skip_h', 'true']
SPLIT = ['-gfnff.react_frag_heavy_split_blend', 'true']
ARMS = {'B0': Q.B0, 'B0Xh': Q.B0 + XH, 'V1a': Q.B0 + Q.V1A, 'V1aXh': Q.B0 + Q.V1A + XH, 'V1aXhS': Q.B0 + Q.V1A + XH + SPLIT}
Q.ARMS.update(ARMS)
INPUTS = f'{HERE}/runs_inputs'


def job_b(binary, out, sysn, arm, seed, temp):
    tag = f'{sysn}_{arm}_s{seed}_T{temp}'
    wd = f'{out}/{tag}'; os.makedirs(wd, exist_ok=True)
    if os.path.exists(f'{wd}/done.json'): return json.load(open(f'{wd}/done.json'))
    src = f'{INPUTS}/{sysn}.xyz'; atoms = read_xyz(src); open(f'{wd}/input.xyz', 'w').write(open(src).read())
    md = ['-maxtime', '2000', '-md.time_step', '0.25', '-md.thermostat', 'csvr', '-md.coupling', '10', '-temperature', str(temp),
          '-seed', str(seed), '-md.dump_frequency', '40', '-md.print_frequency', '1', '-md.wall_radius', str(wall_radius(atoms)), '-charge', '0']
    if arm == 'GFN2':
        a = ['-md', 'input.xyz', '-method', 'gfn2', '-threads', '1', '-no_bmt', '-verbosity', '1', '-md.rattle_12', 'false',
             '-md.write_restart_frequency', '100000000', '-md.wall_type', 'spheric', '-md.wall_potential', 'harmonic', '-md.wall_temp', '3000', *md]
        env = {}
    else:
        b = list(BASE); b[b.index('-verbosity') + 1] = '2'
        a = ['-md', 'input.xyz', *b, *ARMS[arm], '-gfnff.topology_mode', 'react', *md]
        env = {'CURCUMA_REACT_EVENTLOG': '1'}
    rc = Q.runlog(binary, wd, a, 'nvt', env)
    r = {'sys': sysn, 'arm': arm, 'seed': seed, 'nvt': temp, 'rc': rc, 'dir': wd}
    json.dump(r, open(f'{wd}/done.json', 'w')); return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('curcuma'); ap.add_argument('--part', required=True)
    ap.add_argument('--arm', required=True); ap.add_argument('--sys', required=True); ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--temp', type=int, default=0); ap.add_argument('--out', required=True)
    a = ap.parse_args(); b = os.path.abspath(a.curcuma); os.makedirs(a.out, exist_ok=True)
    if a.part == 'a':
        _b = Q.base; Q.base = lambda v: _b('2')
        Q.job(b, a.out, a.sys, a.arm, a.seed, a.temp, False)
    elif a.part == 'c':
        Q.job(b, a.out, a.sys, a.arm, a.seed, 0, False)
    elif a.part == 'b':
        job_b(b, a.out, a.sys, a.arm, a.seed, a.temp)
    else:
        sys.exit('unknown part')


if __name__ == '__main__':
    main()
