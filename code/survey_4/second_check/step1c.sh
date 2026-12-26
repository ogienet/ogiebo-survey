#!/bin/bash
# 13x13 TESS images of the stars in targets_all.csv and the matching TESS sharpness files
cd /home/claude/skeptic8; export PYTHONPATH=/home/claude/skeptic8/code; IDS=$(python3 -c "import pandas as pd;print(*pd.read_csv('targets_all.csv').tic)")
python3 - $IDS <<'P'
import json,subprocess,sys
S=json.load(open('out/sectors.json')); a=[f"{t}:{','.join(str(int(x['sector'])) for x in S[t] if int(x['sector'])<1000)}" for t in sys.argv[1:]]; subprocess.run(['python3','code/dl.py','6']+a)
P
python3 code/prf_dl.py | tail -1; echo STEP1C_DONE $(date +%T)
