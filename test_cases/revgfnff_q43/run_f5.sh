#!/bin/bash
# Claude Generated (Dec 19, 2026, RWP-Q Q43 F5): B0Xh + react_frag_heavy_split_blend on three Q21 seeds, verbosity 3.
cd "$(dirname "$0")"; for s in 106 102 119; do python3 q43_q21rerun.py B0XhS $s & done; wait
