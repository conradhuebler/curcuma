cd /home/conrad/src/curcuma_branches/revgfnff/curcuma/test_cases/revgfnff_q61
S=$(date +%s)
python3 q61_parity.py /home/conrad/src/curcuma_branches/revgfnff/curcuma/release_m_cuda/curcuma --jobs 1 --out q61_parity.json > small.txt 2>&1; echo small $(($(date +%s)-S)) > small.time
python3 q61_parity.py /home/conrad/src/curcuma_branches/revgfnff/curcuma/release_m_cuda/curcuma --jobs 1 --threads 4 --set large --arms PLAIN,B0,thin_soft,thin_c14 --out q61_large.json > large.txt 2>&1
python3 q61_parity.py /home/conrad/src/curcuma_branches/revgfnff/curcuma/release_m_cuda/curcuma --jobs 1 --threads 4 --set large2 --arms PLAIN,B0,PLAIN_ref,B0_ref --out q61_large2.json > large2.txt 2>&1
python3 q61_farfield.py /home/conrad/src/curcuma_branches/revgfnff/curcuma/release_m_cuda/curcuma > farfield.txt 2>&1
echo done > all.done
