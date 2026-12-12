#!/bin/bash
# Claude Generated (Dec 2026, Q24): M2-rep and M3-rep jobs, arms A = B0 (skip_h by preset b2), B = V1a (q19_md.py arm names B0, V1a), $1 jobs in parallel, 1 thread each.
J=${1:-8}; HERE=$(cd "$(dirname "$0")" && pwd); B=$(realpath "$HERE/../../release_m/curcuma"); Q=$(realpath "$HERE/../revgfnff_q19")
mkdir -p "$HERE/runs_a" "$HERE/runs_c"
{
for s in $(seq 100 129); do for T in 800 1000; do for a in B0 V1a; do
  echo "python3 $Q/q19_md.py $B --part a --arm $a --sys mamide_w25 --seed $s --temp $T --out $HERE/runs_a"; done; done; done
for s in $(seq 100 109); do for x in amide_w30 mamide_w25; do for a in B0 V1a; do
  echo "python3 $Q/q19_md.py $B --part c --arm $a --sys $x --seed $s --out $HERE/runs_c"; done; done; done
} | xargs -P "$J" -I{} bash -c 'systemd-run --user --scope -p MemoryMax=16G -q bash -c "{}" >/dev/null 2>&1'
