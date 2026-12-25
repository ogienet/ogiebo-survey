#!/bin/bash
# earlier 30 stars again with the outlier-protected Gaia depths, so that the 39-star table is uniform; previous version kept in v3
cd /home/claude/skeptic3; export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; L=data_f/chain_p.log; : > $L
for s in e 7 16; do d=data_e; export SKSET=e; [ $s = 16 ] && { d=data16; unset SKSET; }; [ $s = 7 ] && { d=data7; export SKSET=7; }
  mkdir -p $d/v3; cp $d/{joint,second_hidden,second_small,small,base,twin3,cover,pairs,fine}.csv $d/v3/ 2>/dev/null
  for x in pairs_t joint second small fine; do echo "$s $x $(date +%T)" >> $L; nice -n 5 python3 code16/$x.py > $d/$x.out 2>&1 || echo "FAIL $s $x" >> $L; done
done; echo "done $(date +%T)" >> $L
