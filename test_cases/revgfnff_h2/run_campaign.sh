#!/bin/bash
# H2 campaign driver (Claude Generated, Dec 2026). 18 parallel single-thread runs.
cd "$(dirname "$0")"
B=$PWD/bin/curcuma
CELLS=$(python3 -c "
import sys; sys.argv=['x']; import pw_md_sweep as p
print(','.join(c['cell'] for c in p.cells() if c['temperature']==2000))")
python3 pw_md_sweep.py sweep --binary $B --dt 0.25 --out out/runs_dt0.25.csv --jobs 18 > out/sweep_dt0.25.out 2>&1
for dt in 0.125 0.0625; do
  python3 pw_md_sweep.py sweep --binary $B --dt $dt --cells $CELLS --out out/runs_2000K_dt$dt.csv --jobs 18 > out/sweep_dt$dt.out 2>&1
done
for s in 1 2 3 4 5 6 7 8 9 10 11 12; do
  python3 pw_md_sweep.py --md_seed $s sweep --binary $B --dt 0.25 --cells nh3_3_T2000,nh3_h2o_T2000 --replicates 1 --out out/runs_nh3_seed$s.csv --jobs 18 > out/sweep_nh3_seed$s.out 2>&1
done
echo ALLDONE > out/DONE
