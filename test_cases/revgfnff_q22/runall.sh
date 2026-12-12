#!/bin/bash
for arm in b2 gfnff B0 B0_V1a gfn2; do for g in G1 G2; do python3 q22_run.py /home/conrad/src/curcuma_branches/revgfnff/curcuma/release_m/curcuma --arm $arm --geom $g --jobs 2 > run_${arm}_${g}.log 2>&1; done; done
echo done > runall.done
