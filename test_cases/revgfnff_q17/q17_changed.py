#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 2026, RWP-Q Q17; AI-generated, not reviewed). Lists every scorecard single point whose energy differs between two arms
# (cache files of scripts/revgfnff_scorecard.py, key md5(binary md5 | flags)); kcal/mol, sorted by |dE|.
# usage: python3 q17_changed.py BIN 'BASE FLAGS' 'VAR FLAGS' [threshold_kcal]
import hashlib, json, os, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'revgfnff_scorecard', '_cache')
md5 = hashlib.md5(open(sys.argv[1], 'rb').read()).hexdigest()
load = lambda fl: json.load(open(f'{R}/sp_{hashlib.md5((md5 + "|" + " ".join(fl.split())).encode()).hexdigest()[:16]}.json'))
a, b = load(sys.argv[2]), load(sys.argv[3]); thr = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-6
rows = []
for k in a:
    if k == '_meta' or k not in b or a[k].get('E') is None or b[k].get('E') is None: continue
    ea, eb = a[k]['E'], b[k]['E']
    if isinstance(ea, list):   # PT scan: largest frame difference
        rows.append((k, max((y - x for x, y in zip(ea, eb)), key=abs) * 627.5094740631))
    else:
        rows.append((k, (eb - ea) * 627.5094740631))
rows = [r for r in rows if abs(r[1]) > thr]
for k, d in sorted(rows, key=lambda r: -abs(r[1])): print(f'{d:+9.3f} kcal/mol ({d * 4.184:+9.2f} kJ/mol)  {k}')
print(f'{len(rows)} changed of {len(a) - 1}')
