#!/bin/bash
# hidden-star part for the nine, main dust value; then the same with Gaia's own reddening into data_f/dustgaia
cd /home/claude/skeptic3; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 SKSET=f PYTHONDONTWRITEBYTECODE=1; O=data_f; L=$O/chain_k.log; : > $L
for s in joint second small cover twin3 fine; do echo "$s $(date +%T)" >> $L; nice -n 5 python3 code16/$s.py > $O/$s.out 2>&1 || echo "FAIL $s" >> $L; done
mkdir -p $O/main $O/dustgaia; cp $O/{joint,second_hidden,second_small,small,base,cover,twin3,fine}.csv $O/main/; export DUST=gaia
for s in joint second fine; do echo "gaia-dust $s $(date +%T)" >> $L; nice -n 5 python3 code16/$s.py > $O/dustgaia/$s.out 2>&1 || echo "FAIL gaia $s" >> $L; done
cp $O/{joint,second_hidden,base,fine}.csv $O/dustgaia/; cp $O/main/*.csv $O/; echo "done $(date +%T)" >> $L
