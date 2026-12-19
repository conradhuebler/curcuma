#!/bin/bash
# Claude Generated (Dec 19, 2026, RWP-Q Q47, late arms decided after part (a): eps 1e-300 is not the pre-merge path under B0):
# PN / PNU = pre-merge binary (revgfnff_q44/curcuma_copy, md5 477e49a0) with the flags of N / NU; part a seeds 100-129 (PNU only,
# PN = Q44 arm A, bitwise = N) and part c seeds 100-109 (PN, PNU). usage: run_q47_late.sh PREMERGE_BIN [JOBS]
cd "$(dirname "$0")"; P=$(realpath "$1"); J=${2:-6}; H=$PWD
{
for s in $(seq 100 129); do echo "python3 $H/q47_run.py PNU $s $P"; done
for s in $(seq 100 109); do for x in amide_w30 mamide_w25; do for a in PN PNU; do
  echo "python3 $H/q47_nve.py $P $a $x $s $H/runs_c"; done; done; done
} | Q47_ENVLOG=1 xargs -P "$J" -I{} bash -c '{} >/dev/null 2>&1'
