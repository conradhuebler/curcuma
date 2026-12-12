#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q17 K7; copy of ../revgfnff_q16/q16_pa.py with this directory as HERE; AI-generated, not reviewed).
"""Hold-out 3 of F1.24 (n = 20 N/P anions) for one arm; f124_holdout3_eval.py imported unchanged (unguarded main() stripped); the 'V1a' arm
gets EXTRA appended (it already holds the V1a flags), its element constants come from the scorecard JSON LABEL (69 tuning anions, same binary
and flags). The off arm (frozen b2, constants of the scorecard base) is unchanged.
usage: python3 q17_pa.py BIN LABEL 'EXTRA FLAGS' > out   (runs in runs_pa/<LABEL>/, json q17_pa_<LABEL>.json)"""
import os, sys, types
HERE = os.path.dirname(os.path.abspath(__file__))
F124 = os.path.join(HERE, '..', 'revgfnff_q2b_evb', 'f124_holdout3_eval.py')
src = open(F124).read().rstrip()
assert src.endswith('main()'); src = src[:-len('main()')]
M = types.ModuleType('f124'); M.__file__ = F124; exec(compile(src, F124, 'exec'), M.__dict__)
binary, label, extra = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3].split()
M.NEW = binary; M.BINS.update({'V1a': binary, 'F122': binary})
M.FLAGS['V1a'] = M.FLAGS['V1a'] + extra
_tuning = M.P_.tuning
M.PREREG_C = {k: v for k, v in M.PREREG_C.items() if k != 'V1a'}
M.P_.tuning = lambda lab: _tuning(label if lab == 'f123_V1a' else lab)
print('arm flags (key V1a in the f124 code):', ' '.join(M.FLAGS['V1a']), '| constants from scorecard', label)
M.RUNS = f'{HERE}/runs_pa/{label}'; M.HERE = HERE
sys.argv = [sys.argv[0], '--workers', os.environ.get('Q17_WORKERS', '6')]
M.main()
os.replace(f'{HERE}/f124_holdout3_eval.json', f'{HERE}/q17_pa_{label}.json')
