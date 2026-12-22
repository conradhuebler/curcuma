#!/bin/bash
# usage: runmd.sh BIN DIR THREADS GPU(0/1) [extra args]
B=$1; D=$2; T=$3; G=$4; shift 4
mkdir -p $D; cp /home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_m2/md_diag_cpu/m.xyz $D/m.xyz
GA=(); [ "$G" = 1 ] && GA=(-gpu cuda -gpu_strict true)
cd $D && "$B" -md m.xyz -method gfnff -no_bmt -threads $T -verbosity 2 -gfnff.cache_topology false -eeq_solver.solve_method ppcg -eeq_solver.eeq_ppcg_precond diag -md.max_time 5 -md.time_step 0.5 -md.md_diagnostics true -md.print_frequency 1 -md.dump_frequency 1 -md.write_restart_frequency -1 -md.seed 7 "${GA[@]}" "$@" > run.log 2>&1
echo "$D rc=$?"
