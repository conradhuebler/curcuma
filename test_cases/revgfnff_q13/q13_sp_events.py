#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q13 task 1; AI-generated, machine-run only, not reviewed).
"""Single points at three variant-rebuild events of the NVE logs (q13_events.py): is the jump the rule switching?

For each event the dumped trajectory frames just before and after it (every 2 fs) are computed as a fresh -sp with the
run's own flags, once with and once without V1a (rev_anion_hyb_protonated true, elements N,P): same geometry, same
(fresh) topology, so E_V1a - E_off is the rule's offset at that frame. If the event jump were the rule switching its
hyb step, the offset would change between the two frames by about the jump. Limitation (named): a fresh -sp perceives
the topology from the geometry; it is not the carried react topology of the variant instance in the MD.
usage: python3 q13_sp_events.py BIN > q13_sp_events.out   (work dir runs_sp/, not for commit)
"""
import os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from q13_md import ARMS, V1A  # noqa: E402
K = 627.5094740631
REACT = ['-method', 'revgfnff', '-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true',
         '-gfnff.react_frag_proton_assign', 'true', '-gfnff.disp_c6_fused', 'false', '-gfnff.cache_topology', 'false']
# (run dir, event time fs, jump kcal/mol, base flags of that run without V1a)
EVENTS = [('runs_diag/amide_w30_F1a_s44', 968.5, -7.15, []), ('runs_diag/mamide_w25_F1a_s42', 455.25, -19.40, []),
          ('runs_diag/amide_w30_V1a_s42', 517.0, +8.51, ARMS['B0'])]


def frames(run):
    p = [os.path.join(dp, f) for dp, _, fs in os.walk(f'{HERE}/{run}/nve') for f in fs if f.endswith('.trj.xyz')][0]
    L = open(p).read().splitlines(); out, i = [], 0
    while i < len(L) and L[i].strip():
        n = int(L[i]); out.append(L[i + 2:i + 2 + n]); i += n + 2
    return out


def sp(binary, d, name, atoms, flags):
    open(f'{d}/{name}.xyz', 'w').write(f'{len(atoms)}\n\n' + '\n'.join(atoms) + '\n')
    o = subprocess.run([binary, '-sp', f'{name}.xyz', *REACT, *flags, '-charge', '-1', '-no_bmt', '-threads', '1', '-verbosity', '1'],
                       cwd=d, capture_output=True, text=True).stdout
    m = re.findall(r'Final Energy: *(-?[0-9.]+) Eh', re.sub(r'\x1b\[[0-9;]*m', '', o))
    return float(m[-1]) if m else float('nan')


def main():
    b = os.path.abspath(sys.argv[1]); d = f'{HERE}/runs_sp'; os.makedirs(d, exist_ok=True)
    print(f'binary {b}; offset = E(+V1a) - E(without), fresh -sp, kcal/mol')
    for run, t, jump, flags in EVENTS:
        F = frames(run); k = int(t // 2.0)
        row = []
        for kk in (k, k + 1):
            e0 = sp(b, d, f'e{kk}a', F[kk], flags); e1 = sp(b, d, f'e{kk}b', F[kk], flags + V1A)
            row.append(((e1 - e0) * K, kk * 2.0))
        print(f'{run:32s} event t {t:7.2f} fs jump {jump:+7.2f}: offset at {row[0][1]:.0f} fs {row[0][0]:+7.2f}, at {row[1][1]:.0f} fs '
              f'{row[1][0]:+7.2f}, change {row[1][0] - row[0][0]:+6.2f}')


if __name__ == '__main__':
    main()
