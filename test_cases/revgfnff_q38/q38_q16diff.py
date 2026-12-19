#!/usr/bin/env python3
# Claude Generated (Dec 19, 2026, RWP-Q Q38 preparation; AI-generated, not reviewed). Per single point: the X-H share of the Q16 tail match,
# measured = (Q16 binary dd006aa9: X - b2) - (Q17 binary 939aadfd: Xh - b2), from the scorecard caches (no new run). kcal/mol.
import json, os, collections
C = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'revgfnff_scorecard', '_cache')
L = lambda h: json.load(open(f'{C}/sp_{h}.json'))
b16, x16 = L('9234ec8d3899c2af'), L('82e8e11322c595c5')
b17, xh17 = L('3a187ae7aca5ccc4'), L('68d4608e037564aa')
K = 627.5094740631
out = {}
for k in b16:
    if k == '_meta': continue
    def d(a, b):
        ea, eb = a[k]['E'], b[k]['E']
        if ea is None or eb is None: return None
        if isinstance(ea, list): return [(y - x) * K for x, y in zip(ea, eb)]
        return (eb - ea) * K
    dx, dxh = d(b16, x16), d(b17, xh17)
    if dx is None or dxh is None: continue
    if isinstance(dx, list): xh = [p - q for p, q in zip(dx, dxh)]
    else: xh = dx - dxh
    out[k] = {'dX': dx, 'dXh': dxh, 'dXH': xh}
json.dump(out, open('q38_q16_xh_measured.json', 'w'))
ch = {k: v for k, v in out.items() if (max(map(abs, v['dXH'])) if isinstance(v['dXH'], list) else abs(v['dXH'])) > 1e-6}
cnt = collections.Counter(k.split('|')[1].split('/')[0] for k in ch)
print('X-H share changed:', len(ch), 'of', len(out), dict(cnt))
for k, v in sorted(ch.items(), key=lambda kv: -(max(map(abs, kv[1]['dXH'])) if isinstance(kv[1]['dXH'], list) else abs(kv[1]['dXH']))):
    x = v['dXH']; print(f"{(max(x, key=abs) if isinstance(x, list) else x):+9.3f}  {k}")
