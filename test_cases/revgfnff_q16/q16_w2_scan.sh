#!/bin/bash
# Claude Generated (Dec 2026, RWP-Q Q16 way 2): f_N scan (f_P = 1.00) and f_P scan (f_N = 1.00) on b2 + X + V1a + Y and the
# references b2 + X (off with X) and b2 + X + V1a; per grid point: scorecard axes pa,holdout (tuning data), the curves, hold-out 3.
# usage: q16_w2_scan.sh BIN [noX]   (noX: the same without rev_well_tail_match, reported only)
B=$1; MODE=${2:-X}; cd "$(dirname "$0")"; R=../..
XF="-gfnff.rev_well_tail_match true"; XA="+X"; XL="X"
if [ "$MODE" = noX ]; then XF=""; XA=""; XL="noX"; fi
V="-gfnff.rev_anion_hyb_protonated true -gfnff.rev_anion_hyb_elements N,P"
G="1.00 1.05 1.10 1.15 1.20 1.25 1.2896"
pts=""; for f in $G; do pts="$pts $f,1.00"; done; for f in $G; do [ "$f" != 1.00 ] && pts="$pts 1.00,$f"; done
arms=""
for p in $pts; do
  fn=${p%,*}; fp=${p#*,}; lab=q16_w2_${XL}_N${fn}_P${fp}
  systemd-run --user --scope -p MemoryMax=16G -q python3 $R/scripts/revgfnff_scorecard.py --binary $B --flags "-method revgfnff $XF $V -gfnff.rev_anion_bond_factor N:$fn,P:$fp" --label $lab --jobs 6 --axes pa,holdout,bitwise > runs_w2_logs_$lab.log 2>&1
  python3 q16_pa.py $B $lab "$XF -gfnff.rev_anion_bond_factor N:$fn,P:$fp" > runs_w2_pa_$lab.out 2>&1
  arms="$arms,b2${XA}+V1a+Y${fn}_${fp}"
done
python3 q16_curves.py $B --arms ${arms#,} --jobs 8 --out q16_curves_w2_${XL}.json > runs_w2_curves_${XL}.log 2>&1
echo done
