#!/bin/bash
# transit times of the earlier candidates with the old and with the new rule for dips (np5's programs on the stored TESS cutouts)
echo 2 > /proc/self/autogroup; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for b in root belt last2 n17 np np2; do cd /home/claude/retime/$b 2>/dev/null || continue; export PYTHONPATH=/home/claude/retime/$b
 ALLDIPS=1 SFX=_old nice -n 5 python3 ephem2.py $(cat ids.txt) > old.txt 2>&1 & SFX=_sky nice -n 5 python3 ephem2.py $(cat ids.txt) > sky.txt 2>&1 & wait; echo "$b done $(date +%T)"; done; echo ALL $(date +%T)
