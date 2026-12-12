#!/bin/bash
# Claude Generated (Dec 2026, Q21): Cl-O seed replication, arms B0/B0Xh, seeds 100-129, $1 jobs in parallel (1 thread each).
J=${1:-6}; HERE=$(cd "$(dirname "$0")" && pwd); B=$(realpath "$HERE/../../release_m/curcuma"); S=$(realpath "$HERE/../revgfnff_q7/structs")
cd "$HERE/../revgfnff_q19"
for s in $(seq 100 129); do for a in B0 B0Xh; do
  echo "python3 q19_nvt_clw.py --curcuma $B --structs $S --arms $a --systems cl_w30:-1 --seeds $s --jobs 1 --out $HERE/runs_$a/s$s > $HERE/runs_$a/s$s.out 2>&1"
done; done | xargs -P "$J" -I{} bash -c 'mkdir -p '"$HERE"'/runs_B0 '"$HERE"'/runs_B0Xh; systemd-run --user --scope -p MemoryMax=16G -q bash -c "{}"'
