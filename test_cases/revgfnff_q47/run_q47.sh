#!/bin/bash
# Claude Generated (Dec 19, 2026, RWP-Q Q47): parts a (cl_w30, arms N O NU x seeds 100-129), c (NVE, 2 systems x seeds 100-109),
# f (undo FD), JOBS at once (default 6), 1 thread each. Binary: curcuma_copy (copy of release_dp/curcuma). usage: run_q47.sh [JOBS]
cd "$(dirname "$0")"; J=${1:-6}; H=$PWD
{
for s in $(seq 100 129); do for a in N O NU; do echo "python3 $H/q47_run.py $a $s $H/curcuma_copy"; done; done
for s in $(seq 100 109); do for x in amide_w30 mamide_w25; do for a in N O NU; do
  echo "python3 $H/q47_nve.py $H/curcuma_copy $a $x $s $H/runs_c"; done; done; done
} | xargs -P "$J" -I{} bash -c '{} >/dev/null 2>&1'
python3 q47_fd.py curcuma_copy q47_fd.json "$J" > q47_fd.out 2>&1
