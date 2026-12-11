#!/usr/bin/env python3
# Copyright (C) 2026 Conrad Hübler <Conrad.Huebler@gmx.net>
# Claude Generated (Dec 17, 2026, RWP8 Q11): md5 of the physics of a react MD log (energy rows: first 9 columns; REACT_EV
# lines without the Q11 instance tag), to compare runs of two binaries. usage: q11_logcmp.py LOG_A LOG_B
import hashlib, re, sys


def key(fn):
    out = []
    for l in open(fn, errors='replace'):
        l = re.sub(r'\x1b\[[0-9;]*m', '', l).rstrip()
        if l.startswith('REACT_EV'):
            out.append(re.sub(r' (M|V0x[0-9a-f]+)$', '', l))
        elif re.match(r'^\s+\d+\.\d+\s+-?\d', l):
            out.append(' '.join(l.split()[:9]))
    return len(out), hashlib.md5('\n'.join(out).encode()).hexdigest()


a, b = key(sys.argv[1]), key(sys.argv[2])
print(f'{a[0]} {a[1][:10]} | {b[0]} {b[1][:10]} | {"EQUAL" if a == b else "DIFFERENT"}')
