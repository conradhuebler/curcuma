#!/bin/bash
# M2: manual reproduction of the clamp cases of check_eeq_localinv_clamp_gpu.py, output kept. Usage: run_manual.sh CURCUMA OUTTAG
C=$1; T=$2
COMMON=(-method gfnff -gpu cuda -no_bmt -threads 4 -verbosity "${V:-2}" -gfnff.cache_topology false -eeq_solver.solve_method ppcg -gfnff.dev_ppcg_iters true -md.max_time 5 -md.time_step 0.5 -md.md_diagnostics true -md.print_frequency 1 -md.dump_frequency 1 -md.write_restart_frequency -1 -md.seed 7 -eeq_solver.eeq_localinv_radius_bohr 6 -eeq_solver.eeq_localinv_ext_bohr 8)
(cd clamp_big && "$C" -md m.xyz "${COMMON[@]}" > run_$T.log 2>&1; echo "big rc=$?")
(cd host_small && "$C" -md m.xyz "${COMMON[@]}" -gfnff.dev_localinv_host_build 1 > run_$T.log 2>&1; echo "small rc=$?")
