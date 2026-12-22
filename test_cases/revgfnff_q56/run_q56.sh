#!/bin/bash
# Claude Generated (Dec 22, 2026, RWP-Q Q56): all Q56 measurements with one binary (argument 1), results in runs/.
# The Q55 scripts are reused unchanged; Q55_RUNS points them to this directory's runs/.
set -u
B=$(readlink -f "$1"); H=$(cd "$(dirname "$0")" && pwd); Q5=$H/../revgfnff_q55; R=/home/conrad/src/curcuma_branches/revgfnff/curcuma
export Q55_RUNS=$H/runs
cd $Q5
python3 q55_charges.py --bin $B --tag new --arms gfnff_ci,rev_ci --keys hoC_cluster_L8,hoC_cluster_L12,B_ab5_md303_sp_last_cluster,B_ab5_md338_sp_last_cluster --jobs 8 > $H/runs/kb.out 2>&1
python3 $H/q56_ke.py --bin $B > $H/runs/ke.out 2>&1
python3 q55_k3_detail.py --bin $B --root $R > $H/runs/k3_detail.out 2>&1
python3 q55_k3_extra.py --bin $B --root $R --jobs 8 > $H/runs/k3_extra.out 2>&1
python3 q55_k5_fd.py --bin $B --jobs 6 > $H/runs/k5.out 2>&1
python3 q55_k8.py --bin $B > $H/runs/k8.out 2>&1
python3 q55_k7_md.py --bin $B --root $R --jobs 8 > $H/runs/k7.out 2>&1
python3 q55_k2.py --new $B --root $R --jobs 10 > $H/runs/k2b.out 2>&1
python3 $R/test_cases/revgfnff_q46/q46_k1_bitwise.py --ref $R/test_cases/revgfnff_q51/curcuma_release_m --new $B --root $R --jobs 10 --out $H/runs/k2a.json > $H/runs/k2a.out 2>&1
echo done > $H/runs/all.done
