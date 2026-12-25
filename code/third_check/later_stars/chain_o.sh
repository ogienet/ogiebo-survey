#!/bin/bash
cd /home/claude/skeptic3; export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1; N="nice -n 5 python3 code16/allev.py"
SKSET=f $N 388135363 5672515 201041230 440825607 76039948 > data_f/allev.out 2>&1
SKSET=f DUST=gaia $N 5672515 201041230 440825607 > data_f/allev_gaia.out 2>&1
SKSET=e $N 116246863 274928255 157365014 29289821 > data_e/allev.out 2>&1
SKSET=7 $N 155011790 > data7/allev.out 2>&1
env -u SKSET $N 103654754 459766716 > data16/allev.out 2>&1
echo done > data_f/chain_o.log
