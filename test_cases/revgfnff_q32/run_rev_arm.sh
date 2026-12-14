#!/bin/bash
# Q32: run the gated rev arm of cli_simplemd_18 (same flags, preset b0) with a given binary.
# usage: run_rev_arm.sh BIN OUTDIR [SEED] [extra flags...]
# Claude Generated (Dec 2026)
BIN="$1"; OUT="$2"; SEED="${3:-42}"; shift 3 2>/dev/null
SRC=/home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/cli/simplemd/18_gfnff_rev_nve_vs_gfnff/input.xyz
rm -rf "$OUT"; mkdir -p "$OUT"; cp "$SRC" "$OUT/input.xyz"
cd "$OUT" && timeout 900 "$BIN" -md input.xyz -method revgfnff -gfnff.topology_mode react \
  -temperature 7000 -maxtime 2500 -md.time_step 0.015625 -md.print_frequency 50 \
  -md.wall_type none -md.thermostat none -md.rattle_12 false -md.seed "$SEED" \
  -md.no_restart -threads 1 -verbosity 1 -no_bmt -gfnff.rev_preset b0 "$@" > stdout.log 2> stderr.log
echo "rc=$?"
