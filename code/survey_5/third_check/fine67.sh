#!/bin/bash
# hidden-pair test again with a hidden star that may give up to two thirds of the light: fine67.sh skeptic13 [skeptic15 ...]
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 SKSET=n DUST=min
for s in "$@"; do cd /home/claude/$s
 sed -e "s/J.fT<.62/J.fT<.80/; s/if fT>=.5 or/if fT>=.6667 or/; s/G=j\[j.fT<.5\]/G=j[j.fT<.6667]/; s/fine.csv/fine67.csv/" code/fine.py > code/fine67.py; grep -c "6667" code/fine67.py
 PYTHONPATH=/home/claude/$s/code nice -n 6 python3 code/fine67.py > data/fine67.out 2>&1; tail -1 data/fine67.out | cut -c1-200; done; echo "fine67 done $(date +%T)"
