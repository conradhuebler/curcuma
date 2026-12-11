#!/bin/bash
# Claude Generated (Dec 2026, RWP-Q Q14): one q14_md.py job per memory scope (16 GB), up to $2 in parallel (1 thread each).
# usage: q14_run_each.sh BIN JOBS ARM[,ARM] [SYSTEMS] [SEEDS] [OUT] [EXTRA ...]   (EXTRA e.g. --nvt 800 --v2)
B=$1; J=$2; ARMS=$3; SYS=${4:-amide_w30,mamide_w25}; SEEDS=${5:-42,43,44}; OUT=${6:-runs}; shift 6 2>/dev/null; EXTRA="$*"
cd "$(dirname "$0")"
for a in ${ARMS//,/ }; do for s in ${SYS//,/ }; do for x in ${SEEDS//,/ }; do echo "$a $s $x"; done; done; done |
  xargs -P "$J" -L 1 bash -c 'systemd-run --user --scope -p MemoryMax=16G -q python3 q14_md.py '"$B"' --arms $0 --systems $1 --seeds $2 --out '"$OUT $EXTRA"
