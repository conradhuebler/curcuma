#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q38 preparation; AI-generated, not reviewed). Per-system PT largest step (scorecard definition) of the
# cached Q16/Q17 arms: b2 (dd006aa9), Q16 X, b2 (939aadfd), Q17 Xh; shows which systems carry the Q16 PT failure. kcal/mol.
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(HERE + '/../..')
sys.path.insert(0, ROOT + '/scripts'); import revgfnff_scorecard as SC
import a2_proton_transfer as A
from g1_carried_scan import build_path
ref = A.load_ref(SC.Q0); C = ROOT + '/test_cases/revgfnff_scorecard/_cache'
arms = {'b2_16': '9234ec8d3899c2af', 'X_16': '82e8e11322c595c5', 'b2_17': '3a187ae7aca5ccc4', 'Xh_17': '68d4608e037564aa'}
D = {a: json.load(open(f'{C}/sp_{h}.json')) for a, h in arms.items()}
for n, r in ref.items():
    for m in ('fwd', 'bwd'):
        _, idx = build_path(r['xyz'], m); row = []
        for a in arms:
            k = [k for k in D[a] if k.startswith(f'pt|{n}|{m}|')][0]
            Ef = np.array(D[a][k]['E']) * A.K; Eo = Ef[idx]; Eo = Eo - Eo.min(); d = Eo - r['E']; d -= d.mean()
            row.append(float(np.abs(np.diff(d)).max()))
        print(f'{n:6s} {m}: ' + '  '.join(f'{a} {v:7.3f}' for a, v in zip(arms, row)) + f'   X-b2 {row[1] - row[0]:+.3f}')
