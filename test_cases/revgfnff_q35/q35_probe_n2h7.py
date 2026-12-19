#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q35 pre-registration; AI-generated, not for commit). Feasibility probe only:
# runs the carried n2h7 proton-transfer path (scorecard axis c) with the existing binary (md5 eeaba8bb) under b2 and
# "en" (Q34 switch on) with CURCUMA_SHAREDUMP=1 and stores the per-frame share caps of the N atoms. No evaluation.
import os, re, subprocess, sys
HERE = os.path.abspath(os.path.dirname(__file__)); REPO = os.path.abspath(HERE + '/../..'); TC = REPO + '/test_cases'
for p in (TC + '/revgfnff_q2b_evb', REPO + '/scripts', TC + '/revgfnff_q6', TC + '/revgfnff_q7', TC + '/revgfnff_q8'):
    sys.path.insert(0, p)
import a2_proton_transfer as A
from g1_carried_scan import build_path, write_path
BIN = HERE + '/curcuma_eeaba8bb'
REACT = ['-gfnff.topology_mode', 'react', '-gfnff.react_frag_charge_ensemble', 'true', '-gfnff.react_frag_proton_assign', 'true']
ref = A.load_ref(os.path.normpath(REPO + '/../_q0_orca'))
name = sys.argv[1] if len(sys.argv) > 1 else 'n2h7'
mode = sys.argv[2] if len(sys.argv) > 2 else 'fwd'
r = ref[name]; frames, idx = build_path(r['xyz'], mode)
print('systems', list(ref), 'chosen', name, mode, 'frames', len(frames), 'charge', r['chg'], 'sym', r['sym'])
for arm, fl in (('b2', []), ('en', ['-gfnff.rev_share_onium_counterion', 'true'])):
    d = f'{HERE}/runs/{name}_{mode}_{arm}'; os.makedirs(d, exist_ok=True)
    write_path(f'{d}/p.xyz', r['sym'], frames)
    cmd = [BIN, '-sp', 'p.xyz', '-method', 'revgfnff', *fl, *REACT, '-charge', str(r['chg']), '-batch', 'true', '-batch_out', 'p.jsonl',
           '-no_bmt', '-threads', '1', '-verbosity', '1', '-batch_reuse_topology', 'true', '-gfnff.react_check_every', '1']
    env = dict(os.environ, CURCUMA_SHAREDUMP='1')
    p = subprocess.run(cmd, cwd=d, capture_output=True, text=True, env=env)
    open(f'{d}/out.txt', 'w').write(p.stdout); open(f'{d}/err.txt', 'w').write(p.stderr)
    print(arm, 'rc', p.returncode, 'lines', p.stdout.count('\n'))
