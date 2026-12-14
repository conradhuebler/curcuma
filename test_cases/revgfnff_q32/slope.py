#!/usr/bin/env python3
"""Q32: slope of Etot(t) exactly as cli_simplemd_18 computes it (one row per 0.05 ps bucket).
usage: slope.py DIR [DIR...]  -> one line per dir. Claude Generated (Dec 2026)."""
import re, sys, math

ROW_RE = re.compile(r"\s+\d+\.\d+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+")
BUCKET = 0.05


def analyse(d):
    txt = open(f"{d}/stdout.log", errors="replace").read()
    rows = [l.split() for l in txt.splitlines() if ROW_RE.match(l)]
    seen, thin = set(), []
    for r in rows:
        try:
            float(r[5])
        except (ValueError, IndexError):
            continue
        b = int(float(r[0]) / BUCKET)
        if b not in seen:
            seen.add(b); thin.append(r)
    t = [float(r[0]) for r in thin]
    E = [float(r[5]) for r in thin]
    n = len(t)
    tm, ym = sum(t) / n, sum(E) / n
    sxx = sum((x - tm) ** 2 for x in t)
    b = sum((x - tm) * (y - ym) for x, y in zip(t, E)) / sxx
    res = sum((y - ym - b * (x - tm)) ** 2 for x, y in zip(t, E))
    se = math.sqrt(res / (n - 2) / sxx)
    tmax = max(float(r[7]) for r in thin)
    return b, se, n, E[-1] - E[0], max(E) - min(E), tmax, len(rows)


for d in sys.argv[1:]:
    b, se, n, dE, span, tmax, nraw = analyse(d)
    print(f"{d}\tslope={b:+.4e}\tse={se:.1e}\tn={n}\tnraw={nraw}\tdE={dE:+.3e}\tspan={span:.3e}\tTmax={tmax:.1f}")
