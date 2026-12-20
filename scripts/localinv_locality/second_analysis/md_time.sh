#!/bin/bash
# Fable: short MD timing at verbosity 0 (scratch only)
F=/tmp/claude-1000/s/335896775302/scratchpad/fable; B=/home/conrad/src/claude_curcuma/build_localinv/curcuma; S=/home/conrad/src/claude_curcuma/localinv_runs/scen
run() {
  d=$F/md/$1__$3__$4; rm -rf $d; mkdir -p $d; cp $2 $d/s.xyz; cd $d
  if [ "$3" = diag ]; then V="-eeq_solver.eeq_ppcg_precond diag"; else V="-eeq_solver.eeq_ppcg_precond localinv -eeq_solver.eeq_localinv_radius_bohr $6 -eeq_solver.eeq_localinv_ext_bohr $7"; fi
  s=$(date +%s.%N)
  $B -md s.xyz -gfnff.dev_phase 1 -gfnff.dev_ppcg_iters true -method gfnff -no_bmt -threads 8 -max_time $5 -time_step 1 -temperature 300 -seed 1 -verbosity 0 -eeq_solver.solve_method ppcg $V > out.txt 2> err.txt
  e=$(date +%s.%N); echo "$1 $3 rep$4 wall $(echo "$e - $s" | bc) s  ppcg_lines $(grep -c '^PPCG' err.txt) phase_lines $(cat err.txt out.txt | grep -c GFNFFPHASE)"
}
for rep in 1 2; do for v in diag li; do run water8 $S/waterbox_8.xyz $v $rep 300 8 10; done; done
for rep in 1 2; do for v in diag li; do run d13 $S/diamond_13.xyz $v $rep 100 10 12; done; done
for rep in 1 2; do for v in diag li; do run water14 $S/waterbox_14.xyz $v $rep 30 8 10; done; done
