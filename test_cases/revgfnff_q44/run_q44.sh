#!/bin/bash
# Claude Generated (Dec 19, 2026, RWP-Q Q44): arms A, B x seeds 100-129, JOBS at once (default 8), 1 thread each. usage: run_q44.sh [JOBS]
cd "$(dirname "$0")"; J=${1:-8}
for s in $(seq 100 129); do for a in A B; do echo "$a $s"; done; done | xargs -P "$J" -L1 bash -c 'python3 q44_run.py $0 $1'
