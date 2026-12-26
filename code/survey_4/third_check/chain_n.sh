#!/bin/bash
# third check for the 17 stars; two tracks: spectra and rotation, and everything else
cd /home/claude/skeptic9; export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/home/claude/skeptic9/code SKSET=n DUST=${DUST:-min} OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; L=data/chain.log; : > $L
run(){ echo "$1 $(date +%T)" >> $L; python3 code/$1.py > data/$1.out 2>&1 || echo "FAIL $1" >> $L; }
run secqa
( run rv; run rotn2 ) & T=$!
run single2; run aper; run diffim; run color; wait $T
for x in pairs timing pairs_t joint second small cover twin3 fine lumb; do run $x; done; echo "done $(date +%T)" >> $L; cat $L
