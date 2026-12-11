#!/bin/bash
# Claude Generated (Dec 19, 2026, RWP8 Q12b): run_each.sh for q12b_md.py: one job per memory scope (16 GB), up to $2 in parallel.
# usage: q12b_run_each.sh BIN JOBS ARM[,ARM] [SYSTEMS] [SEEDS] [MAXTIME] [OUT]
B=$1; J=$2; ARMS=$3; SYS=${4:-cl_w30,h3o_w30}; SEEDS=${5:-42,43,44}; MT=${6:-5000}; OUT=${7:-runs_b}
cd "$(dirname "$0")"
for a in ${ARMS//,/ }; do for s in ${SYS//,/ }; do for x in ${SEEDS//,/ }; do echo "$a $s $x"; done; done; done |
  xargs -P "$J" -L 1 bash -c 'systemd-run --user --scope -p MemoryMax=16G -q python3 q12b_md.py --curcuma '"$B"' --jobs 1 --arms $0 --systems $1 --seeds $2 --maxtime '"$MT"' --out '"$OUT"
