#!/bin/sh
# one process at a time, nice 5
cd /home/claude/skeptic3; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SKSET=e PYTHONDONTWRITEBYTECODE=1; O=data_e
for s in single2 aper diffim color rv joint second small cover twin3 rotn2; do echo "$s $(date +%T)" >> $O/chain.log; nice -n 5 python3 code16/$s.py > $O/$s.out 2>&1 || echo "FAILED $s" >> $O/chain.log; done
echo "done $(date +%T)" >> $O/chain.log
