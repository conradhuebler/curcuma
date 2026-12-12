#!/bin/bash
# Claude Generated (Dec 2026, RWP-Q Q19): all Q19 MD jobs, one memory scope (16 GB) per job, $2 in parallel (1 thread each).
# usage: q19_run_all.sh BIN JOBS [PARTS]   (PARTS default "a b c d")
B=$(realpath "$1"); J=$2; PARTS=${3:-"a b c d"}
cd "$(dirname "$0")"
ARMS="B0 B0Xh V1a V1aXh V1aXhS"
{
for p in $PARTS; do
  case $p in
    a) for a in $ARMS; do for T in 800 1000; do for s in 42 43 44; do
         echo "python3 q19_md.py $B --part a --arm $a --sys mamide_w25 --seed $s --temp $T --out runs_a"; done; done; done ;;
    b) for a in $ARMS; do for x in mamine_w25 meoh_w25 urea3_w8; do for T in 1000 2000; do for s in 42 43 44; do
         echo "python3 q19_md.py $B --part b --arm $a --sys $x --seed $s --temp $T --out runs_b"; done; done; done; done
       for a in $ARMS GFN2; do for x in gas_mamine gas_meoh gas_urea3 gas_ethane; do for T in 1000 3000; do for s in 42 43 44; do
         echo "python3 q19_md.py $B --part b --arm $a --sys $x --seed $s --temp $T --out runs_bgas"; done; done; done; done ;;
    c) for a in $ARMS; do for x in amide_w30 mamide_w25; do for s in 42 43 44; do
         echo "python3 q19_md.py $B --part c --arm $a --sys $x --seed $s --out runs_c"; done; done; done ;;
    d) for a in $ARMS; do for x in cl_w30:-1 h3o_w30:1; do for s in 42 43 44; do
         n=${x%%:*}; echo "python3 q19_nvt_clw.py --curcuma $B --structs ../revgfnff_q7/structs --arms $a --systems $x --seeds $s --jobs 1 --out runs_d/${a}_${n}_${s} > runs_d/${a}_${n}_${s}.out 2>&1"; done; done; done ;;
  esac
done
} | xargs -P "$J" -I{} bash -c 'mkdir -p runs_d; systemd-run --user --scope -p MemoryMax=16G -q bash -c "{}"'
