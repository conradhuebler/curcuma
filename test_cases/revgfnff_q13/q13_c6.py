#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 19, 2026, RWP-Q Q13 criterion C6; AI-generated, machine-run only, not reviewed).
"""C6: hold-out 3 of F1.24 recomputed unchanged (test_cases/revgfnff_q2b_evb/f124_holdout3_eval.py, imported, nothing retyped),
with the V1a arm = Q13 binary + V1a flags + react_frag_variant_jump_current true. Pass = the per-species PA errors equal the
stored F1.24 values (f124_holdout3_eval.json) bit for bit after the json round trip, and the MAD ratio 0.702.
The 109 PA structures of the scorecard are in the 975-structure md5 gate of q13_bitwise.py (G1: REF + V1a == NEW + V1a + JC).
usage: python3 q13_c6.py BIN > q13_c6.out   (writes runs_c6/ and q13_c6_holdout3.json here, not into the f124 directory)
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
F124 = os.path.join(HERE, '..', 'revgfnff_q2b_evb', 'f124_holdout3_eval.py')
# f124_holdout3_eval.py calls main() unguarded at its end: load its source without that last line (nothing else changed)
import types
src = open(F124).read().rstrip()
assert src.endswith('main()'); src = src[:-len('main()')]
M = types.ModuleType('f124'); M.__file__ = F124; exec(compile(src, F124, 'exec'), M.__dict__)
ref = json.load(open(os.path.join(HERE, '..', 'revgfnff_q2b_evb', 'f124_holdout3_eval.json')))
M.NEW = os.path.abspath(sys.argv[1]); M.BINS.update({'V1a': M.NEW, 'F122': M.NEW})
M.FLAGS['V1a'] = M.FLAGS['V1a'] + ['-gfnff.react_frag_variant_jump_current', 'true']
M.RUNS = f'{HERE}/runs_c6'; M.HERE = HERE
sys.argv = [sys.argv[0], '--workers', '6']
M.main()
os.replace(f'{HERE}/f124_holdout3_eval.json', f'{HERE}/q13_c6_holdout3.json')
new = json.load(open(f'{HERE}/q13_c6_holdout3.json'))
key = 'species'
R = {r['label']: r for r in ref[key] if r.get('err')}
diff = [r['label'] for r in new[key] if r.get('err') and (r['label'] not in R or r['err'] != R[r['label']]['err'])]
print(f'C6: species with errors {sum(1 for r in new[key] if r.get("err"))}, different from F1.24 json: {len(diff)} {diff[:5]}; '
      f'ratio {new["criteria"]["ratio"]:.6f} (F1.24 {ref["criteria"]["ratio"]:.6f})')
