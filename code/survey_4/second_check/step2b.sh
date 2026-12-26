#!/bin/bash
# second check, part that needs Gaia and ZTF curves
cd /home/claude/skeptic8; export PYTHONPATH=/home/claude/skeptic8/code OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
IDS=$(python3 -c "import pandas as pd;print(*pd.read_csv('targets_all.csv').tic)")
python3 code/ztfgaia.py $IDS | cut -c1-260; python3 code/lum.py | cut -c1-300; python3 code/summ.py $IDS | cut -c1-420; echo "STEP2B_DONE $(date +%T)"
