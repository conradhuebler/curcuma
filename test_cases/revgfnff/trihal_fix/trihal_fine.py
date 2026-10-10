#!/usr/bin/env python3
"""Fine (0.01 A) trihalide scans X-Y...Z- (Z leaving) on two binaries, rev_default and recX:
continuity (largest step per 0.01 A), model minimum, and where x*g (SqeHardness) is nonzero.
Usage: trihal_fine.py BIN_OLD BIN_NEW.  Claude Generated (Oct 10, 2026),
_log/TRIHALIDE_MISPERCEPTION_FIX_STATUS.md."""
import json, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import trihal as th

old, new = sys.argv[1:3]
DRS = [round(-0.15 + 0.01 * k, 2) for k in range(516)]  # -0.15 .. 5.00
out = {}
for name in th.MOL:
    S = json.load(open(th.ROOT / f"{name}.scan.json"))
    X, Y, Z = th.MOL[name][:3]
    G = [[(X, -S["rxy"]), (Y, 0.0), (Z, S["ryz"] + d)] for d in DRS]
    row = {}
    for cfg in ("rev_default", "recX"):
        m, fl = th.CFG[cfg]
        for tag, b in (("old", old), ("new", new)):
            E, H = th.model(b, G, m, fl)
            rel = [(e - E[-1]) * th.K for e in E]
            steps = [abs(rel[k + 1] - rel[k]) for k in range(len(rel) - 1)]
            k = max(range(len(steps)), key=lambda q: steps[q])
            nz = [DRS[q] for q in range(len(H)) if H[q] > 1e-9]
            r = dict(E=rel, H=H, maxstep=steps[k], at=DRS[k], xg_range=[min(nz), max(nz)] if nz else None,
                     Emin=min(rel), rmin=DRS[rel.index(min(rel))])
            row[f"{cfg}|{tag}"] = r
            print(f"{name:9s} {cfg:12s}{tag:4s} Emin {r['Emin']:8.2f} @dr {r['rmin']:5.2f}  "
                  f"max step {r['maxstep']:7.2f} @dr {r['at']:5.2f}  x*g>0 over dr {r['xg_range']}", flush=True)
    out[name] = row
json.dump({"dr": DRS, "res": out}, open("/var/tmp/trihal_fix/trihal_fine.json", "w"))
