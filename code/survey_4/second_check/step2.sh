#!/bin/bash
# second half of add.sh for the 17 stars: 13x13 cutouts, own photometry, difference images, own periods, shapes, ground and Gaia depths
cd /home/claude/skeptic8; export PYTHONPATH=/home/claude/skeptic8/code OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
IDS=$(python3 -c "import pandas as pd;print(*pd.read_csv('targets_all.csv').tic)"); A=$(echo $IDS | tr ' ' '\n' | awk 'NR%2==1' | tr '\n' ' '); B=$(echo $IDS | tr ' ' '\n' | awk 'NR%2==0' | tr '\n' ' ')
python3 - $IDS <<'P'
import json,subprocess,sys
S=json.load(open('out/sectors.json')); a=[f"{t}:{','.join(str(int(x['sector'])) for x in S[t] if int(x['sector'])<1000)}" for t in sys.argv[1:]]; subprocess.run(['python3','code/dl.py','6']+a)
P
echo "images $(date +%T)"
t(){ python3 code/tess.py $A > out/tess_a.txt 2>&1 & python3 code/tess.py $B > out/tess_b.txt 2>&1 & wait; }
t; echo "tess 1 $(date +%T)"; python3 code/refine.py $IDS | cut -c1-330; t; echo "tess 2 $(date +%T)"; cat out/tess_a.txt out/tess_b.txt | cut -c1-210
python3 code/phys.py $IDS | cut -c1-420; echo "phys $(date +%T)"; python3 code/ztfgaia.py $IDS | cut -c1-260; python3 code/lum.py | cut -c1-300
python3 code/summ.py $IDS | cut -c1-420; echo "STEP2_DONE $(date +%T)"
