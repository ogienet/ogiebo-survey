#!/bin/sh
cd /home/claude/skeptic3; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
nice -n 10 python3 code16/joint.py > data16/joint.log 2>&1
nice -n 10 python3 code16/second.py > data16/second.log 2>&1
echo done > data16/chain.done
