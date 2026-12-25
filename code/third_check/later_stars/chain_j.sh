#!/bin/bash
# batch 3 (nine stars): everything, one process at a time
cd /home/claude/skeptic3; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SKSET=f PYTHONDONTWRITEBYTECODE=1; O=data_f; L=$O/chain_j.log; : > $L
for s in single2 aper diffim color pairs timing pairs_t rv joint second small cover twin3 rotn2 fine; do echo "$s $(date +%T)" >> $L; nice -n 5 python3 code16/$s.py > $O/$s.out 2>&1 || echo "FAIL $s" >> $L; done
echo "done $(date +%T)" >> $L
