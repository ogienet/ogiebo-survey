#!/bin/bash
# second check, part that needs only the TESS images: own photometry, difference images, own periods, shapes
cd /home/claude/skeptic8; export PYTHONPATH=/home/claude/skeptic8/code OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
IDS=$(python3 -c "import pandas as pd;print(*pd.read_csv('targets_all.csv').tic)"); A=$(echo $IDS | tr ' ' '\n' | awk 'NR%2==1' | tr '\n' ' '); B=$(echo $IDS | tr ' ' '\n' | awk 'NR%2==0' | tr '\n' ' ')
t(){ python3 code/tess.py $A > out/tess_a.txt 2>&1 & python3 code/tess.py $B > out/tess_b.txt 2>&1 & wait; }
t; echo "tess 1 $(date +%T)"; python3 code/refine.py $IDS | cut -c1-330; t; echo "tess 2 $(date +%T)"; cat out/tess_a.txt out/tess_b.txt | cut -c1-210
python3 code/phys.py $IDS | cut -c1-420; echo "STEP2A_DONE $(date +%T)"
