#!/bin/bash
# Claude Generated (Dec 2026, RWP-Q Q16): one q16_md.py job per memory scope (16 GB), $2 in parallel (after q13_run_each.sh).
# usage: q16_md_each.sh BIN JOBS ARMS SYSTEMS SEEDS OUT
B=$1; J=$2; ARMS=$3; SYS=$4; SEEDS=$5; OUT=$6
cd "$(dirname "$0")"
for a in ${ARMS//,/ }; do for s in ${SYS//,/ }; do for x in ${SEEDS//,/ }; do echo "$a $s $x"; done; done; done |
  xargs -P "$J" -L 1 bash -c 'systemd-run --user --scope -p MemoryMax=16G -q python3 q16_md.py '"$B"' --arms $0 --systems $1 --seeds $2 --out '"$OUT"
