#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q16 W1; after q15_pa.py; AI-generated, machine-run only, not reviewed).
"""Hold-out 3 of F1.24 (n = 20 N/P anions) for one Q16 arm. test_cases/revgfnff_q2b_evb/f124_holdout3_eval.py is imported unchanged (its
unguarded main() call stripped); only (i) the 'V1a' arm's flags get EXTRA appended (they already hold the V1a flags) and (ii) its element
constants are read from the scorecard JSON LABEL (69 tuning anions, same binary and flags) instead of f123_V1a. 'V1a' in the printout means
the arm here. The off arm (frozen b2, constants of the scorecard base) is unchanged.
usage: python3 q16_pa.py BIN LABEL 'EXTRA FLAGS' > out   (runs in runs_pa/<LABEL>/, json q16_pa_<LABEL>.json)"""
import json, os, sys, types
HERE = os.path.dirname(os.path.abspath(__file__))
F124 = os.path.join(HERE, '..', 'revgfnff_q2b_evb', 'f124_holdout3_eval.py')
src = open(F124).read().rstrip()
assert src.endswith('main()'); src = src[:-len('main()')]
M = types.ModuleType('f124'); M.__file__ = F124; exec(compile(src, F124, 'exec'), M.__dict__)
binary, label, extra = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3].split()
M.NEW = binary; M.BINS.update({'V1a': binary, 'F122': binary})
M.FLAGS['V1a'] = M.FLAGS['V1a'] + extra
_tuning = M.P_.tuning
M.PREREG_C = {k: v for k, v in M.PREREG_C.items() if k != 'V1a'}   # the prereg (c) check of the V1a constants does not apply to a new arm
M.P_.tuning = lambda lab: _tuning(label if lab == 'f123_V1a' else lab)
print('arm flags (key V1a in the f124 code):', ' '.join(M.FLAGS['V1a']), '| constants from scorecard', label)
M.RUNS = f'{HERE}/runs_pa/{label}'; M.HERE = HERE
sys.argv = [sys.argv[0], '--workers', '6']
M.main()
os.replace(f'{HERE}/f124_holdout3_eval.json', f'{HERE}/q16_pa_{label}.json')
