#!/usr/bin/env python3
"""Q32: compare the MD table columns Time..Etot..T (cols 0-8) of two runs row by row. Claude Generated (Dec 2026)."""
import re, sys
R = re.compile(r"\s+\d+\.\d+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+")
def rows(d):
    return [l.split()[:9] for l in open(f"{d}/stdout.log", errors="replace") if R.match(l)]
a, b = rows(sys.argv[1]), rows(sys.argv[2])
n = min(len(a), len(b)); diff = [i for i in range(n) if a[i] != b[i]]
print(f"rows {len(a)} / {len(b)}; common {n}; differing {len(diff)}; first diff row {diff[0] if diff else None}")
if diff: print(a[diff[0]]); print(b[diff[0]])
