#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
#
# Claude Generated (Dec 8, 2026, RWP-Q Q8; AI-generated, machine-tested only; diagnostic added after the arm results).
"""Per undo event ('REACT bond broken' line): Etot change between the md.log data rows (every 0.25 fs, Etot = 6th
column) printed right before and right after it (log order; the event time in the log is rounded to 0.1 fs), against the
logged dE_jump of the 'REACT rebuild' line that follows it; reference = all other row-to-row changes. Rows that hold
several undo events count once (all their events' logged jumps are summed into that row). Runs with Cl-O formation
are skipped. kcal/mol.
usage: python3 q8_events.py ARM [ARM ...]"""
import glob, os, re, sys, statistics as st
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from q8_analyze import csv_rows, ANSI, EH, KJ  # noqa: E402
BR = re.compile(r'REACT bond broken: \S+ \(t = ([-+\d.]+) fs\)')
RB = re.compile(r'REACT rebuild #\d+: .*?dE_jump = (?:n/a|[-+\d.eE]+ Eh \(([-+\d.]+) kJ/mol\))')
ROWRE = re.compile(r'^\s*\d+\.\d+(\s+-?(?:\d+\.\d+|nan|inf)){12,}\s*$')
for arm in sys.argv[1:]:
    row, logd, other, nev = [], [], [], 0
    for d in sorted(glob.glob(f'{HERE}/runs/{arm}/*')):
        txt = ANSI.sub('', open(f'{d}/md.log', errors='replace').read())
        if re.search(r'REACT bond formed: (Cl\d+-O\d+|O\d+-Cl\d+) ', txt):
            continue
        lines = txt.splitlines()
        prev_e, pend_br, pend_j = None, 0, 0.0
        for l in lines:
            if ROWRE.match(l):
                e = float(l.split()[5]) * EH
                if prev_e is not None:
                    if pend_br:
                        row.append(e - prev_e); logd.append(pend_j); nev += pend_br
                    else:
                        other.append(e - prev_e)
                prev_e, pend_br, pend_j = e, 0, 0.0
            elif BR.search(l):
                pend_br += 1
            else:
                m = RB.search(l)
                if m and m.group(1) is not None and pend_br:
                    pend_j += float(m.group(1)) / KJ
    row, logd, other = np.array(row), np.array(logd), np.array(other)
    print(f"{arm:4s} events {nev} rows {len(row)}: row dEtot median {np.median(row):+.3f} mean {row.mean():+.3f} sum {row.sum():+.1f} frac<0 {np.mean(row < 0):.2f} | "
          f"logged sum {logd.sum():+.1f} | row - logged median {np.median(row - logd):+.3f} sum {(row - logd).sum():+.1f} | "
          f"other rows n {len(other)} sum {other.sum():+.1f} sd {other.std():.3f}")
