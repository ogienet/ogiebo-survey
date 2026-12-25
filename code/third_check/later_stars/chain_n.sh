#!/bin/bash
cd /home/claude/skeptic3; export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1; N="nice -n 5 python3 code16/tide_own.py"
SKSET=f $N > data_f/tide_own.out 2>&1; SKSET=e $N 116246863 274928255 157365014 29289821 > data_e/tide_own.out 2>&1; SKSET=7 $N 155011790 > data7/tide_own.out 2>&1; env -u SKSET $N 103654754 459766716 > data16/tide_own.out 2>&1; echo done > data_f/chain_n.log
