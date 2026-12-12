#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q15 criterion P1, after q14_k3.py; AI-generated, machine-run only, not reviewed).
"""P1 (Q15): hold-out 3 of F1.24 recomputed with the V1k arm (V1a + rev_anion_hyb_bond_keep true) in place of V1a.
test_cases/revgfnff_q2b_evb/f124_holdout3_eval.py is imported unchanged (its unguarded main() call stripped, nothing retyped); only
(i) the V1a arm's flags get '-gfnff.rev_anion_hyb_bond_keep true' and (ii) the element constants of that arm are read from the
scorecard JSON q15_V1k (69 tuning anions, run with the same binary and flags) instead of f123_V1a. The arm keeps the key 'V1a' inside
the f124 code, so 'V1a' in its printout means V1k here. The off arm (frozen binary, constants of the scorecard base) is unchanged.
usage: python3 q15_pa.py BIN > q15_pa.out   (writes runs_pa/ and q15_pa_holdout3.json here)"""
import json, os, sys, types
HERE = os.path.dirname(os.path.abspath(__file__))
F124 = os.path.join(HERE, '..', 'revgfnff_q2b_evb', 'f124_holdout3_eval.py')
src = open(F124).read().rstrip()
assert src.endswith('main()'); src = src[:-len('main()')]
M = types.ModuleType('f124'); M.__file__ = F124; exec(compile(src, F124, 'exec'), M.__dict__)
M.NEW = os.path.abspath(sys.argv[1]); M.BINS.update({'V1a': M.NEW, 'F122': M.NEW})
M.FLAGS['V1a'] = M.FLAGS['V1a'] + ['-gfnff.rev_anion_hyb_bond_keep', 'true']
_tuning = M.P_.tuning
# the f124 check of the V1a constants against prereg table (c) does not apply to V1k (the off check stays)
M.PREREG_C = {k: v for k, v in M.PREREG_C.items() if k != 'V1a'}
M.P_.tuning = lambda label: _tuning('q15_V1k' if label == 'f123_V1a' else label)
print('V1k flags (key V1a in the f124 code):', ' '.join(M.FLAGS['V1a']))
M.RUNS = f'{HERE}/runs_pa'; M.HERE = HERE
sys.argv = [sys.argv[0], '--workers', '6']
M.main()
os.replace(f'{HERE}/f124_holdout3_eval.json', f'{HERE}/q15_pa_holdout3.json')
