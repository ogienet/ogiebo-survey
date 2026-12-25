#!/bin/bash
# final uniform run of all 39 stars with the corrected Gaia summary
cd /home/claude/skeptic3; export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; L=data_f/chain_q.log; : > $L
SKSET=f nice -n 5 python3 code16/pairs_t.py > data_f/pairs_t.out 2>&1 || echo "FAIL f pairs_t" >> $L; code16/chain_k.sh; echo "f hidden $(date +%T)" >> $L; code16/chain_o.sh; echo "f allev $(date +%T)" >> $L
for s in e 7 16; do d=data_e; export SKSET=e; [ $s = 16 ] && { d=data16; unset SKSET; }; [ $s = 7 ] && { d=data7; export SKSET=7; }
  for x in pairs_t joint second small fine; do echo "$s $x $(date +%T)" >> $L; nice -n 5 python3 code16/$x.py > $d/$x.out 2>&1 || echo "FAIL $s $x" >> $L; done
done
SKSET=e nice -n 5 python3 code16/allev.py 116246863 274928255 157365014 29289821 > data_e/allev.out 2>&1; RVSDIR=/home/claude/belt/work/ SKSET=7 nice -n 5 python3 code16/allev.py 155011790 > data7/allev.out 2>&1; env -u SKSET nice -n 5 python3 code16/allev.py 103654754 459766716 > data16/allev.out 2>&1
echo "done $(date +%T)" >> $L
