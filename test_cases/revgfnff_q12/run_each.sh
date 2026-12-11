#!/bin/bash
# Claude Generated (Dec 18, 2026, RWP8 Q12): one q12_md.py job per memory scope (16 GB each), up to $2 in parallel.
# usage: run_each.sh BIN JOBS ARM[,ARM] [SYSTEMS] [SEEDS] [MAXTIME] [OUT]
B=$1; J=$2; ARMS=$3; SYS=${4:-cl_w30,h3o_w30}; SEEDS=${5:-42,43,44}; MT=${6:-1000}; OUT=${7:-runs}
cd "$(dirname "$0")"
for a in ${ARMS//,/ }; do for s in ${SYS//,/ }; do for x in ${SEEDS//,/ }; do echo "$a $s $x"; done; done; done |
  xargs -P "$J" -L 1 bash -c 'systemd-run --user --scope -p MemoryMax=16G -q python3 q12_md.py --curcuma '"$B"' --jobs 1 --arms $0 --systems $1 --seeds $2 --maxtime '"$MT"' --out '"$OUT"
