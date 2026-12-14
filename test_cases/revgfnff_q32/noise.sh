#!/bin/bash
# Q32: gfnff-arm noise matrix: binaries x seeds x {guard default, guard off}, plus 3 repeats of seed 42.
# Max 8 concurrent single-thread runs. Claude Generated (Dec 2026)
cd "$(dirname "$0")"
Q=$PWD
jobs=()
for b in f45b8f11 beb0a378 head_af2ddea1 48919c52 48919c52_nofma; do
  for s in 1 2 3 42; do
    jobs+=("$Q/bin/curcuma_$b $Q/runs_noise/${b}_s${s}_guard $s")
    jobs+=("$Q/bin/curcuma_$b $Q/runs_noise/${b}_s${s}_off $s -md.geometry_abort_factor 0")
  done
  for r in 2 3; do
    jobs+=("$Q/bin/curcuma_$b $Q/runs_noise/${b}_s42_guard_rep$r 42")
  done
done
printf '%s\n' "${jobs[@]}" | xargs -P 8 -L 1 bash -c './run_gfnff_arm.sh "$@" >/dev/null' _
