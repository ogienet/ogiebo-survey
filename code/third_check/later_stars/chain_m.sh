#!/bin/bash
# hidden moving star in the Gaia spectra: four undecided stars, best hidden star of each, with and without locked spin
cd /home/claude/skeptic3; export SKSET=f PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1; N="nice -n 5 python3 code16/twolines7.py"
$N 5672515 0.42 24 5240 4776 8 28; $N 5672515 0.42 24 5240 4776 8 0
$N 201041230 0.43 22 5861 5240 8 30; $N 201041230 0.43 22 5861 5240 8 0; $N 201041230 0.43 22 5240 5240 8 30
$N 388135363 0.43 23 5861 5861 8 38; $N 388135363 0.43 23 5861 5861 8 0
$N 440825607 0.50 21 5861 5240 8 35; $N 440825607 0.50 21 5861 5240 8 0
nice -n 5 python3 code16/twin_sp.py 5672515 73487492 201041230 388135363 440825607 186384634
echo done
