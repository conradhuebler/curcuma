#!/bin/bash
# Probe: which fragment carries the -1 under frag_charge_model ensemble (O2 parity question).
# Usage: run_probe.sh <curcuma binary> <tag> [extra curcuma args...]
# Claude Generated (Oct 2026), see test_cases/revgfnff/_log/O2_PARITY_STATUS.md
BIN="$1"; TAG="$2"; shift 2
cd "$(dirname "$0")"
for f in o2_ch3 ch3_o2 o2_c2h5 c2h5_o2 o2_cl o2_h o2_nh2; do
    "$BIN" -sp "$f.xyz" -method gfnff -gfnff.frag_charge_model ensemble -charge -1 -verbosity 2 -no_bmt "$@" > "$f.$TAG.log" 2>&1
    echo "== $f exit=$?"
    grep -E "frag_charge_model ensemble:|  variant |blended E" "$f.$TAG.log" | sed 's/\x1b\[[0-9;]*m//g'
done
